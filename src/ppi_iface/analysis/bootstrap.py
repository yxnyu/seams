"""Cluster-level bootstrap, and the paired comparison it is for.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Two design decisions here, and both change conclusions rather than tidying
them up.

**Resample clusters, not samples.** SKEMPI carries many mutations per complex
and many complexes per homology cluster, so samples are not independent.
Resampling samples treats near-duplicates as fresh evidence and reports
intervals that are too narrow: on a probe of 200 samples, the Pearson
correlation of one card field had a sample-level interval of
[+0.117, +0.606] -- comfortably non-zero -- and a cluster-level interval of
[-0.117, +0.688], which does not exclude zero at all.  Everything here
resamples whole clusters.

**Compare arms paired, not marginally.** Both arms score the same samples, so
the comparison that matters is the per-sample difference, not the gap between
two independently-estimated correlations.  How much that buys depends entirely
on how correlated the two arms' errors are, and for two renderings of
identical information the errors should be very highly correlated.  The
realized correlation is reported alongside the interval, because it is what
determines the resolution actually achieved -- see
:mod:`ppi_iface.analysis.power`.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from ..logging_utils import get_logger
from .metrics import MetricFn, pearson_r

__all__ = [
    "ClusterStructure",
    "ErrorDecomposition",
    "PairedComparison",
    "bootstrap_statistic",
    "decompose_error",
    "paired_delta",
]

logger = get_logger(__name__)

DEFAULT_RESAMPLES = 2000


@dataclass(frozen=True)
class ClusterStructure:
    """Row indices grouped by homology cluster, with its own diagnostics."""

    groups: tuple[np.ndarray, ...]
    labels: tuple[str, ...]

    @property
    def n_clusters(self) -> int:
        return len(self.groups)

    @property
    def n_samples(self) -> int:
        return int(sum(g.size for g in self.groups))

    @property
    def max_cluster_share(self) -> float:
        """Largest cluster's share of samples: how lopsided the resampling is."""
        if self.n_samples == 0:
            return 0.0
        return max(g.size for g in self.groups) / self.n_samples

    @classmethod
    def from_labels(cls, labels: Sequence[str]) -> ClusterStructure:
        """Group row positions by cluster label, in first-appearance order.

        Raises:
            ValueError: on an empty label sequence.
        """
        if not len(labels):
            raise ValueError("cannot build a cluster structure from no labels")
        order: list[str] = []
        buckets: dict[str, list[int]] = {}
        for position, label in enumerate(labels):
            if label not in buckets:
                buckets[label] = []
                order.append(label)
            buckets[label].append(position)
        return cls(
            groups=tuple(np.asarray(buckets[k], dtype=np.int64) for k in order),
            labels=tuple(order),
        )


def _resample_rows(structure: ClusterStructure, rng: np.random.Generator) -> np.ndarray:
    picked = rng.integers(0, structure.n_clusters, size=structure.n_clusters)
    return np.concatenate([structure.groups[k] for k in picked])


def bootstrap_statistic(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    structure: ClusterStructure,
    metric: MetricFn,
    n_resamples: int = DEFAULT_RESAMPLES,
    seed: int = 0,
    confidence: float = 0.95,
) -> tuple[float, float, float]:
    """Return (point estimate, CI low, CI high), resampling whole clusters.

    Resamples that make the metric undefined -- a constant column, or one class
    only -- are dropped rather than counted as zero.

    Raises:
        ValueError: if fewer than a tenth of the resamples were usable, which
            means the metric is not estimable on this structure.
    """
    rng = np.random.default_rng(seed)
    draws = np.empty(n_resamples, dtype=np.float64)
    for b in range(n_resamples):
        rows = _resample_rows(structure, rng)
        draws[b] = metric(y_true[rows], y_pred[rows])
    usable = draws[np.isfinite(draws)]
    if usable.size < n_resamples // 10:
        raise ValueError(
            f"only {usable.size} of {n_resamples} resamples gave a defined statistic; "
            "the metric is not estimable on this cluster structure"
        )
    tail = (1.0 - confidence) / 2.0
    low, high = np.percentile(usable, [100.0 * tail, 100.0 * (1.0 - tail)])
    return float(metric(y_true, y_pred)), float(low), float(high)


@dataclass(frozen=True)
class PairedComparison:
    """One arm against another on the same samples."""

    arm_a: str
    arm_b: str
    metric: str
    score_a: float
    score_b: float
    delta: float
    ci_low: float
    ci_high: float
    error_correlation: float
    n_clusters: int
    n_samples: int
    n_resamples: int

    @property
    def excludes_zero(self) -> bool:
        return self.ci_low > 0.0 or self.ci_high < 0.0

    @property
    def ci_half_width(self) -> float:
        return (self.ci_high - self.ci_low) / 2.0

    def as_row(self) -> dict[str, float | int | str | bool]:
        return {
            "arm_a": self.arm_a,
            "arm_b": self.arm_b,
            "metric": self.metric,
            "score_a": round(self.score_a, 4),
            "score_b": round(self.score_b, 4),
            "delta": round(self.delta, 4),
            "ci_low": round(self.ci_low, 4),
            "ci_high": round(self.ci_high, 4),
            "ci_half_width": round(self.ci_half_width, 4),
            "excludes_zero": self.excludes_zero,
            "error_correlation": round(self.error_correlation, 4),
            "n_clusters": self.n_clusters,
            "n_samples": self.n_samples,
            "n_resamples": self.n_resamples,
        }


def paired_delta(
    y_true: np.ndarray,
    pred_a: np.ndarray,
    pred_b: np.ndarray,
    structure: ClusterStructure,
    metric: MetricFn,
    metric_name: str,
    arm_a: str,
    arm_b: str,
    n_resamples: int = DEFAULT_RESAMPLES,
    seed: int = 0,
    confidence: float = 0.95,
) -> PairedComparison:
    """Compare two arms on the same samples, resampling whole clusters.

    Both arms are recomputed on *the same* resampled rows each draw, which is
    what makes the comparison paired: the shared part of the sampling noise
    cancels instead of being counted twice.

    Raises:
        ValueError: on mismatched array lengths, or if too few resamples were
            usable.
    """
    if not (y_true.shape == pred_a.shape == pred_b.shape):
        raise ValueError(
            f"arrays must match: y={y_true.shape}, a={pred_a.shape}, b={pred_b.shape}"
        )
    rng = np.random.default_rng(seed)
    draws = np.empty(n_resamples, dtype=np.float64)
    for b in range(n_resamples):
        rows = _resample_rows(structure, rng)
        draws[b] = metric(y_true[rows], pred_a[rows]) - metric(y_true[rows], pred_b[rows])
    usable = draws[np.isfinite(draws)]
    if usable.size < n_resamples // 10:
        raise ValueError(
            f"only {usable.size} of {n_resamples} paired resamples were usable; "
            "the metric is not estimable on this cluster structure"
        )
    tail = (1.0 - confidence) / 2.0
    low, high = np.percentile(usable, [100.0 * tail, 100.0 * (1.0 - tail)])

    error_a = pred_a - y_true
    error_b = pred_b - y_true
    comparison = PairedComparison(
        arm_a=arm_a,
        arm_b=arm_b,
        metric=metric_name,
        score_a=float(metric(y_true, pred_a)),
        score_b=float(metric(y_true, pred_b)),
        delta=float(metric(y_true, pred_a) - metric(y_true, pred_b)),
        ci_low=float(low),
        ci_high=float(high),
        error_correlation=pearson_r(error_a, error_b),
        n_clusters=structure.n_clusters,
        n_samples=structure.n_samples,
        n_resamples=n_resamples,
    )
    logger.debug(
        "%s vs %s (%s): delta %+.3f [%+.3f, %+.3f], arm-error r = %.2f",
        arm_a,
        arm_b,
        metric_name,
        comparison.delta,
        comparison.ci_low,
        comparison.ci_high,
        comparison.error_correlation,
    )
    return comparison


@dataclass(frozen=True)
class ErrorDecomposition:
    """How much of an arm's error is shared by a whole homology cluster.

    This decides whether rendering more samples buys resolution.  The cluster
    count caps the number of independent units, but each unit's contribution is
    estimated from its members, so more members per cluster can still tighten
    the interval -- unless the error is itself a cluster-level property, in
    which case extra members re-measure the same thing.

    Simulated on this project's real cluster structure, going from 370 to 4,191
    samples over the same 129 clusters moves the minimum detectable difference
    from 0.034 to 0.010 when the error is sample-level, and not at all when it
    is 90 % cluster-level.  Which regime holds is an empirical question, and
    this is how it is answered.
    """

    cluster_share: float
    between_cluster_variance: float
    within_cluster_variance: float
    n_clusters: int
    n_samples: int

    @property
    def more_samples_would_help(self) -> bool:
        """True when most error is sample-level, so extra members add information."""
        return self.cluster_share < 0.5

    def as_row(self) -> dict[str, float | int | bool]:
        return {
            "cluster_error_share": round(self.cluster_share, 4),
            "between_cluster_variance": round(self.between_cluster_variance, 6),
            "within_cluster_variance": round(self.within_cluster_variance, 6),
            "n_clusters": self.n_clusters,
            "n_samples": self.n_samples,
            "more_samples_would_help": self.more_samples_would_help,
        }


def decompose_error(
    y_true: np.ndarray, y_pred: np.ndarray, structure: ClusterStructure
) -> ErrorDecomposition:
    """Split prediction error into between-cluster and within-cluster variance.

    A one-way random-effects decomposition: the returned share is the
    intraclass correlation of the residuals.

    Raises:
        ValueError: if no cluster holds more than one sample, which leaves the
            within-cluster variance unidentifiable.
    """
    residual = y_pred - y_true
    sizes = np.array([g.size for g in structure.groups], dtype=np.float64)
    if not (sizes > 1).any():
        raise ValueError(
            "every cluster holds one sample, so within-cluster variance cannot be "
            "estimated; render more samples per cluster to measure this"
        )
    grand = float(residual.mean())
    means = np.array([float(residual[g].mean()) for g in structure.groups])
    n_clusters = structure.n_clusters
    n_samples = structure.n_samples

    ss_between = float((sizes * (means - grand) ** 2).sum())
    ss_within = float(
        sum(float(((residual[g] - means[k]) ** 2).sum()) for k, g in enumerate(structure.groups))
    )
    df_between = max(n_clusters - 1, 1)
    df_within = max(n_samples - n_clusters, 1)
    ms_between = ss_between / df_between
    ms_within = ss_within / df_within

    # Expected cluster size for the unbalanced case.
    n_bar = (n_samples - (sizes**2).sum() / n_samples) / df_between
    between = max(0.0, (ms_between - ms_within) / max(n_bar, 1e-12))
    total = between + ms_within
    return ErrorDecomposition(
        cluster_share=float(between / total) if total > 0 else 0.0,
        between_cluster_variance=between,
        within_cluster_variance=ms_within,
        n_clusters=n_clusters,
        n_samples=n_samples,
    )
