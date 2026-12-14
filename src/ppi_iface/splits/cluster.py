"""Sequence-identity clustering of complexes.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

MMseqs2 is the intended backend.  The k-mer fallback exists so the pipeline
still runs without it, but it only approximates identity and is reported as
approximate in the split manifest: results produced with it must not be
compared against published cluster counts.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

from ..logging_utils import get_logger
from .sequences import ComplexSequence, write_fasta

__all__ = ["ClusterResult", "cluster_sequences", "find_mmseqs"]

logger = get_logger(__name__)

_KMER = 5


@dataclass(frozen=True)
class ClusterResult:
    """Cluster assignment at one identity threshold."""

    threshold: float
    backend: str
    assignment: dict[str, str]  # complex_id -> representative complex_id
    # None when the backend does not implement them, so the split manifest
    # cannot report parameters that were never applied.
    coverage: float | None
    cov_mode: int | None

    @property
    def n_clusters(self) -> int:
        return len(set(self.assignment.values()))

    @property
    def n_members(self) -> int:
        return len(self.assignment)


def find_mmseqs(explicit: Path | None = None) -> Path | None:
    """Locate the MMseqs2 binary: explicit path, repo-local tools dir, or PATH."""
    if explicit is not None:
        return explicit if explicit.is_file() else None
    local = Path(__file__).resolve().parents[3] / "tools" / "mmseqs" / "bin" / "mmseqs"
    if local.is_file():
        return local
    from shutil import which

    found = which("mmseqs")
    return Path(found) if found else None


def cluster_sequences(
    sequences: list[ComplexSequence],
    threshold: float,
    work_dir: Path,
    coverage: float,
    cov_mode: int,
    mmseqs_bin: Path | None,
) -> ClusterResult:
    """Cluster complexes at ``threshold`` sequence identity.

    Raises:
        RuntimeError: if MMseqs2 is present but exits non-zero.
    """
    if mmseqs_bin is not None:
        return _cluster_mmseqs(sequences, threshold, work_dir, coverage, cov_mode, mmseqs_bin)
    logger.warning(
        "MMseqs2 not found: falling back to approximate %d-mer clustering at threshold %.2f; "
        "cluster counts from this backend are not comparable to published numbers",
        _KMER,
        threshold,
    )
    return _cluster_kmer(sequences, threshold)


def _cluster_mmseqs(
    sequences: list[ComplexSequence],
    threshold: float,
    work_dir: Path,
    coverage: float,
    cov_mode: int,
    binary: Path,
) -> ClusterResult:
    run_dir = work_dir / f"mmseqs_{int(round(threshold * 100))}"
    run_dir.mkdir(parents=True, exist_ok=True)
    fasta = write_fasta(sequences, run_dir / "complexes.fasta")
    prefix = run_dir / "clu"
    command = [
        str(binary),
        "easy-cluster",
        str(fasta),
        str(prefix),
        str(run_dir / "tmp"),
        "--min-seq-id",
        f"{threshold:g}",
        "-c",
        f"{coverage:g}",
        "--cov-mode",
        str(cov_mode),
        "-v",
        "1",
    ]
    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    if completed.returncode != 0:
        raise RuntimeError(
            f"mmseqs easy-cluster failed (exit {completed.returncode}): {completed.stderr[-2000:]}"
        )

    tsv = prefix.with_name(prefix.name + "_cluster.tsv")
    assignment: dict[str, str] = {}
    with tsv.open(encoding="utf-8") as handle:
        for line in handle:
            representative, member = line.rstrip("\n").split("\t")
            assignment[member] = representative
    for item in sequences:  # singletons MMseqs2 may omit
        assignment.setdefault(item.complex_id, item.complex_id)
    return ClusterResult(threshold, "mmseqs2", assignment, coverage, cov_mode)


def _kmers(sequence: str) -> frozenset[str]:
    return frozenset(sequence[i : i + _KMER] for i in range(max(0, len(sequence) - _KMER + 1)))


def _cluster_kmer(sequences: list[ComplexSequence], threshold: float) -> ClusterResult:
    """Greedy clustering against cluster representatives, on shared k-mer fraction.

    Longest sequence first, as CD-HIT does, so representatives are the longer
    members, and each sequence joins the first representative it is similar
    enough to.  The similarity used is the shared-k-mer fraction of the shorter
    sequence, which overestimates identity for repetitive sequences.

    Coverage and coverage mode are not implemented here and are recorded as
    None rather than echoed back.
    """
    ordered = sorted(sequences, key=lambda s: (-s.length, s.complex_id))
    profiles = {item.complex_id: _kmers(item.sequence) for item in ordered}
    assignment: dict[str, str] = {}
    representatives: list[str] = []
    for item in ordered:
        mine = profiles[item.complex_id]
        chosen = None
        for representative in representatives:
            theirs = profiles[representative]
            smaller = min(len(mine), len(theirs)) or 1
            if len(mine & theirs) / smaller >= threshold:
                chosen = representative
                break
        if chosen is None:
            representatives.append(item.complex_id)
            chosen = item.complex_id
        assignment[item.complex_id] = chosen
    return ClusterResult(threshold, f"kmer{_KMER}_approx", assignment, None, None)
