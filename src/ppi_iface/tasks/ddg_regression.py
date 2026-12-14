"""Binding-affinity change regression on SKEMPI 2.0 single-point mutations.

Layer: task-specific.

The task the pilot runs first.  Target is ddG = RT ln(Kd_mut / Kd_wt) in
kcal/mol, positive for destabilizing.

Reference levels on cluster-corrected splits, for interpreting any score:
ProSST + ProtBFF 0.514, ProMIM 0.486, RDE-Network 0.480, FoldX 0.320,
ESM2 0.194, ESM3 0.159 (Pearson).  The 0.64-0.71 range quoted on standard
splits is leakage and is not a comparison target.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ..acquire.skempi import DropLedger, load_skempi, read_all_complex_ids
from ..config import FilterConfig
from ..logging_utils import get_logger
from ..query import QuerySpec, Substitution
from .base import TaskSample, register_task

__all__ = ["DdgRegressionTask", "SKEMPI_NUMBERING"]

logger = get_logger(__name__)

# The bundled SKEMPI structures use the database's cleaned sequential
# numbering, which is what Mutation(s)_cleaned indexes into.
SKEMPI_NUMBERING = "skempi_cleaned_sequential"


class DdgRegressionTask:
    """Regress ddG from an interface description."""

    name = "ddg_regression"
    target_kind = "regression"
    target_column = "ddg_kcal_mol"
    question = "How much does this substitution change the binding free energy?"

    def load(
        self, source: Path, cfg: FilterConfig, **options: Any
    ) -> tuple[list[TaskSample], DropLedger]:
        """Read SKEMPI 2.0 and emit one sample per unique single-point measurement."""
        entries, ledger = load_skempi(source, cfg)
        samples = [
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
                    substitution=Substitution(entry.mutation.wt_aa, entry.mutation.mut_aa),
                ),
                target=round(entry.ddg_kcal_mol, 4),
                extra={
                    "affinity_wt_m": entry.affinity_wt_m,
                    "affinity_mut_m": entry.affinity_mut_m,
                    "temperature_k": entry.temperature_k,
                    "n_measurements": entry.n_measurements,
                    "method": entry.method,
                    "skempi_location": entry.location,
                },
            )
            for entry in entries
        ]
        logger.info("%s: %d samples", self.name, len(samples))
        return samples, ledger

    def all_complex_ids(self, source: Path) -> set[str]:
        """Every complex SKEMPI defines, regardless of this task's filters."""
        return read_all_complex_ids(source)


register_task(DdgRegressionTask())
