"""Concatenated chain sequences, the unit of clustering.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Splitting SKEMPI by complex name is the practice Maechler et al. (MLSB 2025)
criticise: two complex names can be the same pair of proteins, so a name-level
split leaves near-duplicates on both sides and inflates every correlation.  The
unit here is instead the amino-acid sequence of the whole complex -- the two
declared chain groups concatenated in the order the complex identifier gives --
so that homology between complexes is visible to the clusterer.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from ..logging_utils import get_logger
from ..structure.pdb_io import read_pdb

__all__ = ["ComplexSequence", "build_complex_sequences", "write_fasta"]

logger = get_logger(__name__)


@dataclass(frozen=True)
class ComplexSequence:
    """One complex's concatenated chain sequence."""

    complex_id: str
    pdb_id: str
    group1_chains: str
    group2_chains: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


def build_complex_sequences(
    complex_ids: Iterable[str], pdb_dir: Path
) -> tuple[list[ComplexSequence], dict[str, str]]:
    """Read each complex's chains and concatenate them.

    Returns:
        The successfully built sequences, and a mapping complex_id -> reason for
        every complex that could not be built.
    """
    built: list[ComplexSequence] = []
    failed: dict[str, str] = {}
    for complex_id in sorted(set(complex_ids)):
        parts = complex_id.split("_")
        if len(parts) != 3:
            failed[complex_id] = "malformed_complex_id"
            continue
        pdb_id, group1, group2 = parts
        path = pdb_dir / f"{pdb_id}.pdb"
        if not path.is_file():
            failed[complex_id] = "structure_file_absent"
            continue
        try:
            model = read_pdb(path)
        except (OSError, ValueError) as exc:
            failed[complex_id] = f"unparsable_structure: {exc}"
            continue
        missing = [c for c in group1 + group2 if c not in model.chain_sequences]
        if missing:
            failed[complex_id] = f"chains_absent_from_structure: {''.join(missing)}"
            continue
        built.append(
            ComplexSequence(
                complex_id=complex_id,
                pdb_id=model.pdb_id,
                group1_chains=group1,
                group2_chains=group2,
                sequence="".join(model.chain_sequences[c] for c in group1 + group2),
            )
        )
    logger.info("built %d concatenated complex sequences (%d failed)", len(built), len(failed))
    return built, failed


def write_fasta(sequences: Iterable[ComplexSequence], path: Path) -> Path:
    """Write the sequences as FASTA, one record per complex."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for item in sequences:
            handle.write(f">{item.complex_id}\n{item.sequence}\n")
    return path
