"""Leakage-corrected split construction.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Clustering runs on concatenated chain sequences and folds are assigned to whole
clusters at several identity thresholds, which is the credibility threshold set
out in the pilot specification.
"""

from __future__ import annotations

from .cluster import ClusterResult, cluster_sequences, find_mmseqs
from .kfold import FoldAssignment, assign_folds
from .sequences import ComplexSequence, build_complex_sequences, write_fasta

__all__ = [
    "ClusterResult",
    "ComplexSequence",
    "FoldAssignment",
    "assign_folds",
    "build_complex_sequences",
    "cluster_sequences",
    "find_mmseqs",
    "write_fasta",
]
