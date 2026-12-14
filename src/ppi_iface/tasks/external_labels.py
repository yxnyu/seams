"""Any task whose labels come from a file rather than from SKEMPI.

Layer: task-specific.

This is the drop-in point for ASEdb, BID, or any other label source, and for a
PROTEAN-style design-decision gate: convert the export to the TSV below and the
rest of the harness runs unchanged.

Required columns:

===============  ======================================================
``complex_id``   ``<PDB>_<group1 chains>_<group2 chains>``, e.g. ``1CSE_E_I``
``chain``        chain of the labelled position
``resnum``       residue number, in the numbering the structures use
``label``        the target; ``1``/``0``, ``true``/``false``, or a float
===============  ======================================================

Optional columns: ``wt_aa`` and ``mut_aa`` to attach a substitution,
``sample_id`` to override the generated identifier, and any further columns,
which are carried through to ``targets.tsv`` untouched.

Residue numbering is declared by the caller through the ``numbering`` option
and is not guessed, because a label file keyed to author numbering joined
against cleanly renumbered structures is exactly the error that silently
corrupts most of a dataset.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from ..acquire.skempi import DropLedger
from ..config import FilterConfig
from ..logging_utils import get_logger
from ..query import QuerySpec, Substitution
from .base import TaskSample, register_task

__all__ = ["REQUIRED_COLUMNS", "ExternalLabelTask"]

logger = get_logger(__name__)

REQUIRED_COLUMNS = ("complex_id", "chain", "resnum", "label")
_RESERVED = frozenset({*REQUIRED_COLUMNS, "sample_id", "wt_aa", "mut_aa"})
_TRUE = frozenset({"1", "true", "yes", "hotspot", "y"})
_FALSE = frozenset({"0", "false", "no", "non-hotspot", "n"})


class ExternalLabelTask:
    """Load positions and targets from a label TSV."""

    name = "external_labels"
    target_kind = "binary"
    target_column = "label"
    question = "Whatever the supplied label file encodes."

    def load(
        self, source: Path, cfg: FilterConfig, **options: Any
    ) -> tuple[list[TaskSample], DropLedger]:
        """Read the label file into samples.

        Raises:
            FileNotFoundError: if ``source`` is absent.
            ValueError: if a required column is missing, or ``numbering`` was
                not supplied.
        """
        numbering = options.get("numbering")
        if not numbering:
            raise ValueError(
                "external_labels requires an explicit 'numbering' option naming the "
                "residue-numbering convention the label file uses, so it cannot be "
                "silently joined against structures numbered differently"
            )
        if not source.is_file():
            raise FileNotFoundError(f"label file not found: {source}")

        delimiter = "," if source.suffix.lower() == ".csv" else "\t"
        ledger = DropLedger()
        samples: list[TaskSample] = []

        with source.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            missing = [c for c in REQUIRED_COLUMNS if c not in (reader.fieldnames or ())]
            if missing:
                raise ValueError(f"label file {source} is missing columns: {missing}")

            for row in reader:
                ledger.total_rows += 1
                complex_id = row["complex_id"].strip()
                parts = complex_id.split("_")
                if len(parts) != 3 or not all(parts):
                    ledger.drop("malformed_complex_id")
                    continue
                target = _parse_label(row["label"])
                if target is None:
                    ledger.drop("unparsable_label")
                    continue
                chain = row["chain"].strip()
                resnum = row["resnum"].strip()
                if not chain or not resnum:
                    ledger.drop("missing_position")
                    continue

                wt, mut = row.get("wt_aa", "").strip(), row.get("mut_aa", "").strip()
                try:
                    substitution = Substitution(wt, mut) if wt and mut else None
                except ValueError:
                    ledger.drop("unparsable_substitution")
                    continue

                pdb_id, group1, group2 = parts
                samples.append(
                    TaskSample(
                        query=QuerySpec(
                            sample_id=row.get("sample_id", "").strip()
                            or f"{complex_id}_{chain}{resnum}{mut or ''}",
                            complex_id=complex_id,
                            pdb_id=pdb_id.upper(),
                            group1_chains=group1,
                            group2_chains=group2,
                            chain=chain,
                            resnum=resnum,
                            numbering=str(numbering),
                            substitution=substitution,
                        ),
                        target=target,
                        extra={k: v for k, v in row.items() if k not in _RESERVED},
                    )
                )

        logger.info(
            "%s: %d samples from %s (%d rows dropped)",
            self.name,
            len(samples),
            source.name,
            ledger.total_dropped,
        )
        return samples, ledger

    def all_complex_ids(self, source: Path) -> set[str]:
        """Every complex the label file mentions; the label file is the database.

        Raises:
            FileNotFoundError: if ``source`` is absent.
        """
        if not source.is_file():
            raise FileNotFoundError(f"label file not found: {source}")
        return _read_complex_column(source)


def _read_complex_column(source: Path) -> set[str]:
    delimiter = "," if source.suffix.lower() == ".csv" else "\t"
    with source.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if "complex_id" not in (reader.fieldnames or ()):
            return set()
        return {row["complex_id"].strip() for row in reader if row["complex_id"].strip()}


def _parse_label(raw: str) -> float | None:
    text = raw.strip().lower()
    if text in _TRUE:
        return 1.0
    if text in _FALSE:
        return 0.0
    try:
        return float(text)
    except ValueError:
        return None


register_task(ExternalLabelTask())
