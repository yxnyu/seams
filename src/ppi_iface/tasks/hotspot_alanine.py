"""Hotspot identification from alanine substitutions in SKEMPI 2.0.

Layer: task-specific.

The fallback task if the (MD, ddG) intersection turns out too small for
regression.  It needs no MD pairing and has far more usable labels, because the
label is a threshold on an alanine substitution's ddG rather than a paired
measurement.

Target is binary: a position is a hotspot when substituting it for alanine
costs at least ``hotspot_threshold_kcal`` kcal/mol.  1.0 kcal/mol is the usual
operational definition in the alanine-scanning literature; 2.0 is also common
and is available through the option.

The query carries the alanine substitution it was derived from, so the
interface description is identical in form to the regression task's.  Set
``position_only=True`` to drop it and ask about the position instead -- the
three substitution scalars then render as null and everything else is unchanged.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ..acquire.skempi import DropLedger, load_skempi, read_all_complex_ids
from ..config import FilterConfig
from ..logging_utils import get_logger
from ..query import QuerySpec, Substitution
from .base import TaskSample, register_task
from .ddg_regression import SKEMPI_NUMBERING

__all__ = ["DEFAULT_HOTSPOT_THRESHOLD", "HotspotAlanineTask"]

logger = get_logger(__name__)

DEFAULT_HOTSPOT_THRESHOLD = 1.0


class HotspotAlanineTask:
    """Classify a position as a binding hotspot or not."""

    name = "hotspot_alanine"
    target_kind = "binary"
    target_column = "is_hotspot"
    question = "Is this position a binding hotspot?"

    def load(
        self, source: Path, cfg: FilterConfig, **options: Any
    ) -> tuple[list[TaskSample], DropLedger]:
        """Keep alanine substitutions and threshold their ddG.

        Raises:
            ValueError: for a non-positive threshold.
        """
        threshold = float(options.get("hotspot_threshold_kcal", DEFAULT_HOTSPOT_THRESHOLD))
        position_only = bool(options.get("position_only", False))
        if threshold <= 0.0:
            raise ValueError(f"hotspot threshold must be positive, got {threshold}")

        entries, ledger = load_skempi(source, cfg)
        samples: list[TaskSample] = []
        n_positive = 0
        for entry in entries:
            if entry.mutation.mut_aa != "A":
                ledger.drop("not_an_alanine_substitution")
                continue
            if entry.mutation.wt_aa in {"A", "G", "P"}:
                # Alanine itself is not a substitution; glycine and proline
                # change the backbone, so their ddG is not a side-chain
                # contribution and does not define a hotspot.
                ledger.drop("alanine_scan_uninformative_wild_type")
                continue
            label = 1.0 if entry.ddg_kcal_mol >= threshold else 0.0
            n_positive += int(label)
            samples.append(
                TaskSample(
                    query=QuerySpec(
                        sample_id=entry.sample_id,
                        complex_id=entry.complex_id,
                        pdb_id=entry.pdb_id,
                        group1_chains=entry.group1_chains,
                        group2_chains=entry.group2_chains,
                        chain=entry.mutation.chain,
                        resnum=entry.mutation.resnum,
                        numbering=SKEMPI_NUMBERING,
                        substitution=None
                        if position_only
                        else Substitution(entry.mutation.wt_aa, entry.mutation.mut_aa),
                    ),
                    target=label,
                    extra={
                        "ddg_kcal_mol": round(entry.ddg_kcal_mol, 4),
                        "hotspot_threshold_kcal": threshold,
                        "n_measurements": entry.n_measurements,
                        "skempi_location": entry.location,
                    },
                )
            )
        logger.info(
            "%s: %d samples, %d hotspots (%.1f%%) at threshold %.1f kcal/mol",
            self.name,
            len(samples),
            n_positive,
            100.0 * n_positive / max(len(samples), 1),
            threshold,
        )
        return samples, ledger

    def all_complex_ids(self, source: Path) -> set[str]:
        """Every complex SKEMPI defines, regardless of this task's filters."""
        return read_all_complex_ids(source)


register_task(HotspotAlanineTask())
