"""Build anonymised structures and base interface cards for a table of single mutations.

Inputs (all label-free):
  samples TSV  columns sample_id, complex_id, pdb_id, group1_chains, group2_chains,
               chain, resnum, numbering, wt_aa, mut_aa (the ppi_iface schema)
  pdb dir      <pdb_id>.pdb, the cleaned SKEMPI files
  alias TSV    optional, columns S_id, sample_id: the opaque key used for each sample

Outputs under ``out_dir``:
  structures/CX-<hash>.pdb  masked complex, one per (pdb, group 1, group 2)
  cards_base.json           {key: card text}
  private/maps.json         complex_id -> file name + residue map (never show to a blind agent)
  private/base_fields.json  {key: structured fields behind each card}
  failures.tsv              items that could not be built
  build_info.json           salt, counts, library versions
"""

from __future__ import annotations

import csv
import json
import logging
import platform
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import scipy

from ppi_iface.cards import build_interface_card
from ppi_iface.config import FeatureConfig
from ppi_iface.query import QuerySpec
from ppi_iface.structure.interface import extract_complex_features
from ppi_iface.structure.pdb_io import read_pdb

from .masking import hid, make_resmap, masked_pdb_lines
from .render import render_card, site_label

__all__ = ["BuildConfig", "BuildResult", "build_cards", "load_alias", "load_samples"]

logger = logging.getLogger(__name__)

PROGRESS_EVERY = 25
REQUIRED_COLUMNS = (
    "sample_id", "complex_id", "pdb_id", "group1_chains", "group2_chains",
    "chain", "resnum", "numbering", "wt_aa", "mut_aa",
)  # fmt: skip


@dataclass(frozen=True)
class BuildConfig:
    """Paths and options of one build."""

    samples_path: Path
    pdb_dir: Path
    out_dir: Path
    alias_path: Path | None = None
    salt: str = "blind1"
    complexes: tuple[str, ...] = ()


@dataclass(frozen=True)
class BuildResult:
    """Counts of one build."""

    n_complexes: int
    n_cards: int
    failures: tuple[tuple[str, str], ...]
    seconds: float


@dataclass
class _ComplexOutput:
    """Everything produced for one complex."""

    cards: dict[str, str]
    fields: dict[str, dict[str, Any]]
    map_entry: dict[str, Any] | None
    failures: list[tuple[str, str]]


def load_alias(path: Path) -> dict[str, str]:
    """Read ``S_id<TAB>sample_id`` rows and return ``{sample_id: S_id}``."""
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"S_id", "sample_id"} <= set(reader.fieldnames or ()):
            raise ValueError(f"{path}: alias table needs columns S_id and sample_id")
        return {row["sample_id"]: row["S_id"] for row in reader}


def load_samples(path: Path, alias: dict[str, str]) -> list[dict[str, str]]:
    """Read the samples table; with an alias table keep only the aliased samples.

    Raises:
        ValueError: if a required column is missing.
    """
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in REQUIRED_COLUMNS if c not in (reader.fieldnames or ())]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        rows = list(reader)
    if alias:
        rows = [row for row in rows if row["sample_id"] in alias]
    return rows


def _group_by_complex(rows: list[dict[str, str]], only: tuple[str, ...]) -> dict[str, list[dict[str, str]]]:
    """Group rows by ``complex_id``; ``only`` restricts to the listed complexes."""
    wanted = set(only)
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        if wanted and row["complex_id"] not in wanted:
            continue
        grouped.setdefault(row["complex_id"], []).append(row)
    return grouped


def _check_masked_file(path: Path, feats: Any, resmap: dict[str, list[Any]], complex_id: str) -> None:
    """Re-read the masked file with the project's reader and compare residue by residue.

    Raises:
        RuntimeError: if the masked file differs from the model the cards are computed on.
    """
    reread = read_pdb(path)
    if len(reread.residues) != len(feats.model.residues):
        raise RuntimeError(f"{complex_id}: masked file has a different number of residues")
    for before, after in zip(feats.model.residues, reread.residues):
        same = (
            before.resname == after.resname
            and np.allclose(before.coords, after.coords, atol=1e-3)
            and [after.chain, int(after.resnum)] == resmap[f"{before.chain}|{before.resnum}"]
        )
        if not same:
            raise RuntimeError(f"{complex_id}: masked file differs from the model at {before.chain}{before.resnum}")


def _fields_of(card: dict[str, Any], query: QuerySpec, complex_id: str, name: str, resmap: dict[str, list[Any]]) -> dict[str, Any]:
    """Structured fields behind one card (kept private, for checks only)."""
    site, overview = card["query_site"], card["overview"]
    return {
        "complex_id": complex_id,
        "cx": name,
        "role": site["region"],
        "n_across": site["n_contacts_across_interface"],
        "n_total": site["n_contacts_total"],
        "iarea": overview["interface_area_a2"],
        "n_ires": overview["n_interface_residues"],
        "rasa_unb": site["percent_exposed_unbound"],
        "rasa_cpx": site["percent_exposed_in_complex"],
        "contacts": [
            (c["interaction"], c["distance_a"], c["n_atom_contacts"], c["across_interface"])
            for c in card["contacts"]
            if c["status"] != "perturbed_neighbor"
        ],
        "site": [query.chain, query.resnum],
        "wt": query.substitution.wt_aa,
        "mut": query.substitution.mut_aa,
        "site_masked": site_label(resmap, site["site"])[1],
    }


def _build_complex(
    complex_id: str,
    rows: list[dict[str, str]],
    cfg: BuildConfig,
    feature_cfg: FeatureConfig,
    alias: dict[str, str],
) -> _ComplexOutput:
    """Mask one complex and render the card of every mutation in it."""
    first = rows[0]
    group1, group2 = first["group1_chains"], first["group2_chains"]
    pdb_path = cfg.pdb_dir / f"{first['pdb_id']}.pdb"
    try:
        feats = extract_complex_features(pdb_path, complex_id, group1, group2, feature_cfg)
    except (FileNotFoundError, ValueError) as err:
        return _ComplexOutput({}, {}, None, [(complex_id, str(err))])
    resmap = make_resmap(feats.model.residues, group1, cfg.salt, complex_id)
    name = "CX-" + hid(cfg.salt, complex_id, 8)
    structure_path = cfg.out_dir / "structures" / f"{name}.pdb"
    with open(structure_path, "w", encoding="utf-8", newline="") as handle:
        handle.write("".join(masked_pdb_lines(pdb_path, group1, group2, resmap)))
    _check_masked_file(structure_path, feats, resmap, complex_id)
    out = _ComplexOutput({}, {}, {"file": name, "g1": group1, "g2": group2, "res": resmap}, [])
    for row in rows:
        key = alias.get(row["sample_id"], row["sample_id"])
        try:
            query = QuerySpec.from_row(row)
            card = build_interface_card(query, feats, feature_cfg)
            out.cards[key] = render_card(card, query, resmap, "CPX-" + hid(cfg.salt, key, 6))
            out.fields[key] = _fields_of(card, query, complex_id, name, resmap)
        except (ValueError, KeyError) as err:
            out.failures.append((key, str(err)))
    return out


def _write_outputs(
    cfg: BuildConfig,
    cards: dict[str, str],
    fields: dict[str, dict[str, Any]],
    maps: dict[str, dict[str, Any]],
    failures: list[tuple[str, str]],
    seconds: float,
) -> None:
    """Write the JSON/TSV result files next to the structures."""
    for path, payload in (
        (cfg.out_dir / "cards_base.json", cards),
        (cfg.out_dir / "private" / "base_fields.json", fields),
        (cfg.out_dir / "private" / "maps.json", maps),
    ):
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
    with open(cfg.out_dir / "failures.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["item", "reason"])
        writer.writerows(failures)
    info = {
        "salt": cfg.salt,
        "n_complexes": len(maps),
        "n_cards": len(cards),
        "n_failures": len(failures),
        "seconds": round(seconds, 1),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
    with open(cfg.out_dir / "build_info.json", "w", encoding="utf-8") as handle:
        json.dump(info, handle, indent=2)


def build_cards(cfg: BuildConfig) -> BuildResult:
    """Run one build: masked structures, cards, private maps and a failure list."""
    started = time.time()
    alias = load_alias(cfg.alias_path) if cfg.alias_path else {}
    by_complex = _group_by_complex(load_samples(cfg.samples_path, alias), cfg.complexes)
    for sub in ("structures", "private"):
        (cfg.out_dir / sub).mkdir(parents=True, exist_ok=True)
    feature_cfg = FeatureConfig()
    cards: dict[str, str] = {}
    fields: dict[str, dict[str, Any]] = {}
    maps: dict[str, dict[str, Any]] = {}
    failures: list[tuple[str, str]] = []
    for index, (complex_id, rows) in enumerate(sorted(by_complex.items()), start=1):
        part = _build_complex(complex_id, rows, cfg, feature_cfg, alias)
        cards.update(part.cards)
        fields.update(part.fields)
        failures.extend(part.failures)
        if part.map_entry is not None:
            maps[complex_id] = part.map_entry
        if index % PROGRESS_EVERY == 0:
            logger.info("%d/%d complexes, %d cards, %.0fs", index, len(by_complex), len(cards), time.time() - started)
    seconds = time.time() - started
    _write_outputs(cfg, cards, fields, maps, failures, seconds)
    return BuildResult(len(maps), len(cards), tuple(failures), seconds)
