"""SKEMPI 2.0 parsing, single-point filtering and ddG computation.

Layer: task-specific.

The database CSV is untrusted input: it is read with the ``csv`` module only,
never evaluated, and every row that fails a declared rule is recorded in a drop
ledger rather than silently skipped.
"""

from __future__ import annotations

import csv
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path

from ..config import GAS_CONSTANT_KCAL, FilterConfig
from ..logging_utils import get_logger

__all__ = [
    "DropLedger",
    "SkempiEntry",
    "load_skempi",
    "parse_mutation",
    "read_all_complex_ids",
]

logger = get_logger(__name__)

_MUTATION_RE = re.compile(
    r"^(?P<wt>[A-Z])(?P<chain>[A-Za-z0-9])(?P<resnum>-?\d+[A-Za-z]?)(?P<mut>[A-Z])$"
)
_TEMP_RE = re.compile(r"(\d+(?:\.\d+)?)")


@dataclass(frozen=True)
class Mutation:
    """One single-point substitution in SKEMPI's cleaned residue numbering."""

    wt_aa: str
    chain: str
    resnum: str
    mut_aa: str

    @property
    def label(self) -> str:
        return f"{self.wt_aa}{self.chain}{self.resnum}{self.mut_aa}"


@dataclass(frozen=True)
class SkempiEntry:
    """A filtered single-point measurement with its derived ddG."""

    sample_id: str
    complex_id: str
    pdb_id: str
    group1_chains: str
    group2_chains: str
    mutation: Mutation
    ddg_kcal_mol: float
    temperature_k: float
    affinity_wt_m: float
    affinity_mut_m: float
    location: str
    method: str
    n_measurements: int

    def as_row(self) -> dict[str, str | float | int]:
        return {
            "sample_id": self.sample_id,
            "complex_id": self.complex_id,
            "pdb_id": self.pdb_id,
            "group1_chains": self.group1_chains,
            "group2_chains": self.group2_chains,
            "mutation": self.mutation.label,
            "wt_aa": self.mutation.wt_aa,
            "chain": self.mutation.chain,
            "resnum": self.mutation.resnum,
            "mut_aa": self.mutation.mut_aa,
            "ddg_kcal_mol": round(self.ddg_kcal_mol, 4),
            "temperature_k": self.temperature_k,
            "affinity_wt_m": self.affinity_wt_m,
            "affinity_mut_m": self.affinity_mut_m,
            "skempi_location": self.location,
            "method": self.method,
            "n_measurements": self.n_measurements,
        }


@dataclass
class DropLedger:
    """Counts of rows removed, by reason, for the README accounting table."""

    total_rows: int = 0
    reasons: Counter[str] = field(default_factory=Counter)

    def drop(self, reason: str, n: int = 1) -> None:
        self.reasons[reason] += n

    @property
    def total_dropped(self) -> int:
        return sum(self.reasons.values())

    def as_rows(self) -> list[dict[str, str | int]]:
        rows: list[dict[str, str | int]] = [
            {"stage": reason, "rows_dropped": n}
            for reason, n in sorted(self.reasons.items(), key=lambda kv: -kv[1])
        ]
        rows.append({"stage": "TOTAL_dropped", "rows_dropped": self.total_dropped})
        rows.append({"stage": "TOTAL_input_rows", "rows_dropped": self.total_rows})
        return rows


def read_all_complex_ids(csv_path: Path) -> set[str]:
    """Every ``#Pdb`` value in the database, before any filtering.

    The cluster calibration compares our cluster curve against a published one
    computed over the whole database, so it needs the unfiltered complex set:
    scoring it against a task-filtered subset silently reports a wrong number.

    Raises:
        FileNotFoundError: if ``csv_path`` is absent.
    """
    if not csv_path.is_file():
        raise FileNotFoundError(f"SKEMPI CSV not found: {csv_path}")
    with csv_path.open(encoding="utf-8", errors="replace", newline="") as handle:
        return {row["#Pdb"].strip() for row in csv.DictReader(handle, delimiter=";")}


def parse_mutation(text: str) -> Mutation:
    """Parse a SKEMPI cleaned-numbering mutation code such as ``LI38G``.

    Raises:
        ValueError: when the code does not match the single-point grammar.
    """
    match = _MUTATION_RE.match(text.strip())
    if match is None:
        raise ValueError(f"unparsable mutation code: {text!r}")
    return Mutation(
        wt_aa=match.group("wt"),
        chain=match.group("chain"),
        resnum=match.group("resnum"),
        mut_aa=match.group("mut"),
    )


def _parse_temperature(raw: str, cfg: FilterConfig) -> float | None:
    """SKEMPI temperatures appear as ``298`` or ``298(assumed)``."""
    match = _TEMP_RE.search(raw)
    if match is None:
        return None
    value = float(match.group(1))
    if not cfg.min_temperature_k <= value <= cfg.max_temperature_k:
        return None
    return value


def _parse_affinity(raw: str) -> float | None:
    text = raw.strip()
    if not text:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    if not math.isfinite(value) or value <= 0.0:
        return None
    return value


def _geometric_mean(values: list[float]) -> float:
    """Geometric mean, the aggregation consistent with averaging ddG."""
    return math.exp(sum(math.log(v) for v in values) / len(values))


def _ddg(kd_wt: float, kd_mut: float, temperature_k: float) -> float:
    """ddG = dG_mut - dG_wt = RT ln(Kd_mut / Kd_wt); positive = destabilizing."""
    return GAS_CONSTANT_KCAL * temperature_k * math.log(kd_mut / kd_wt)


def load_skempi(csv_path: Path, cfg: FilterConfig) -> tuple[list[SkempiEntry], DropLedger]:
    """Read the SKEMPI 2.0 CSV and return filtered single-point entries.

    Duplicate measurements of the same (complex, mutation) pair are averaged in
    ddG space and counted, so one structural sample maps to exactly one target.

    Raises:
        FileNotFoundError: if ``csv_path`` is absent.
    """
    if not csv_path.is_file():
        raise FileNotFoundError(f"SKEMPI CSV not found: {csv_path}")

    ledger = DropLedger()
    staged: dict[tuple[str, str], list[SkempiEntry]] = defaultdict(list)

    with csv_path.open(encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=";")
        for row in reader:
            ledger.total_rows += 1
            complex_id = row["#Pdb"].strip()
            mutations_raw = row["Mutation(s)_cleaned"].strip()

            if cfg.require_single_point and len(mutations_raw.split(",")) != 1:
                ledger.drop("multi_point_mutation")
                continue
            try:
                mutation = parse_mutation(mutations_raw)
            except ValueError:
                ledger.drop("unparsable_mutation_code")
                continue

            parts = complex_id.split("_")
            if len(parts) != 3 or not all(parts):
                ledger.drop("malformed_complex_id")
                continue
            pdb_id, group1, group2 = parts
            if mutation.chain not in group1 + group2:
                ledger.drop("mutated_chain_outside_complex_definition")
                continue

            kd_wt = _parse_affinity(row["Affinity_wt_parsed"])
            kd_mut = _parse_affinity(row["Affinity_mut_parsed"])
            if kd_wt is None or kd_mut is None:
                # ddG cannot be derived without both affinities, whatever the
                # filter says, so the row is dropped either way; the filter only
                # decides which reason it is recorded under.
                reason = (
                    "missing_or_unparsable_affinity"
                    if cfg.require_both_affinities
                    else "affinity_absent_so_ddg_underivable"
                )
                ledger.drop(reason)
                continue

            temperature = _parse_temperature(row["Temperature"], cfg)
            if temperature is None:
                if cfg.require_temperature:
                    ledger.drop("missing_or_out_of_range_temperature")
                    continue
                temperature = cfg.default_temperature_k

            entry = SkempiEntry(
                sample_id=f"{complex_id}_{mutation.label}",
                complex_id=complex_id,
                pdb_id=pdb_id.upper(),
                group1_chains=group1,
                group2_chains=group2,
                mutation=mutation,
                ddg_kcal_mol=_ddg(kd_wt, kd_mut, temperature),
                temperature_k=temperature,
                affinity_wt_m=kd_wt,
                affinity_mut_m=kd_mut,
                location=row["iMutation_Location(s)"].strip(),
                method=row["Method"].strip(),
                n_measurements=1,
            )
            staged[(complex_id, mutation.label)].append(entry)

    entries: list[SkempiEntry] = []
    for key in sorted(staged):
        group = staged[key]
        if len(group) == 1:
            entries.extend(group)
            continue
        if not cfg.drop_duplicate_measurements:
            # Every downstream consumer keys on sample_id, so replicates sharing
            # one id would be silently collapsed to the last of them.  Keeping
            # them means making them distinguishable.
            entries.extend(
                replace(item, sample_id=f"{item.sample_id}_rep{i + 1}")
                for i, item in enumerate(group)
            )
            continue
        ledger.drop("duplicate_measurement_averaged", len(group) - 1)
        mean_ddg = sum(item.ddg_kcal_mol for item in group) / len(group)
        first = group[0]
        # The affinities must be aggregated the same way as the ddG, not copied
        # from the first replicate: otherwise recomputing ddG from the stored
        # Kd values -- the obvious sanity check -- gives a different number.
        # ddG is linear in log Kd, so the consistent summary is the geometric
        # mean of the dissociation constants.
        entries.append(
            SkempiEntry(
                sample_id=first.sample_id,
                complex_id=first.complex_id,
                pdb_id=first.pdb_id,
                group1_chains=first.group1_chains,
                group2_chains=first.group2_chains,
                mutation=first.mutation,
                ddg_kcal_mol=mean_ddg,
                temperature_k=sum(item.temperature_k for item in group) / len(group),
                affinity_wt_m=_geometric_mean([item.affinity_wt_m for item in group]),
                affinity_mut_m=_geometric_mean([item.affinity_mut_m for item in group]),
                location=first.location,
                method=first.method,
                n_measurements=len(group),
            )
        )

    logger.info(
        "SKEMPI: %d input rows -> %d unique single-point samples (%d rows dropped)",
        ledger.total_rows,
        len(entries),
        ledger.total_dropped,
    )
    return entries, ledger
