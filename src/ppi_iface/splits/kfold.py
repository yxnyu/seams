"""Cluster-level k-fold assignment.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Folds are assigned to whole clusters, never to samples, so no two complexes
above the identity threshold can fall on opposite sides of a fold boundary.
Clusters are placed largest-first into whichever fold currently holds the
fewest samples, which keeps fold sizes close without splitting a cluster.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from ..logging_utils import get_logger
from .cluster import ClusterResult

__all__ = ["FoldAssignment", "assign_folds"]

logger = get_logger(__name__)


@dataclass(frozen=True)
class FoldAssignment:
    """Fold index per sample at one identity threshold."""

    threshold: float
    backend: str
    n_folds: int
    sample_fold: dict[str, int]
    sample_cluster: dict[str, str]
    cluster_fold: dict[str, int]

    @property
    def n_clusters(self) -> int:
        return len(self.cluster_fold)

    def fold_sizes(self) -> list[int]:
        sizes = [0] * self.n_folds
        for fold in self.sample_fold.values():
            sizes[fold] += 1
        return sizes

    def clusters_per_fold(self) -> list[int]:
        counts = [0] * self.n_folds
        for fold in self.cluster_fold.values():
            counts[fold] += 1
        return counts


def assign_folds(
    result: ClusterResult,
    sample_to_complex: dict[str, str],
    n_folds: int,
) -> FoldAssignment:
    """Assign every sample to a fold through its complex's cluster.

    Raises:
        ValueError: for a non-positive fold count, or a sample whose complex
            was not clustered.
    """
    if n_folds < 2:
        raise ValueError(f"n_folds must be at least 2, got {n_folds}")

    members: dict[str, list[str]] = defaultdict(list)
    sample_cluster: dict[str, str] = {}
    for sample_id, complex_id in sorted(sample_to_complex.items()):
        cluster = result.assignment.get(complex_id)
        if cluster is None:
            raise ValueError(
                f"complex {complex_id!r} has no cluster at threshold {result.threshold}"
            )
        members[cluster].append(sample_id)
        sample_cluster[sample_id] = cluster

    load = [0] * n_folds
    cluster_fold: dict[str, int] = {}
    for cluster in sorted(members, key=lambda c: (-len(members[c]), c)):
        fold = min(range(n_folds), key=lambda f: (load[f], f))
        cluster_fold[cluster] = fold
        load[fold] += len(members[cluster])

    sample_fold = {
        sample_id: cluster_fold[cluster] for sample_id, cluster in sample_cluster.items()
    }
    assignment = FoldAssignment(
        threshold=result.threshold,
        backend=result.backend,
        n_folds=n_folds,
        sample_fold=sample_fold,
        sample_cluster=sample_cluster,
        cluster_fold=cluster_fold,
    )
    logger.info(
        "threshold %.2f: %d clusters -> %d folds, sample sizes %s",
        result.threshold,
        assignment.n_clusters,
        n_folds,
        assignment.fold_sizes(),
    )
    return assignment
