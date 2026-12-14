"""Token accounting for the rendered prompts.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Two things are measured.  The first is the token cost of each format on
identical information, which is the price of a format choice.  The second is
the number of records per prompt: Lost in the Middle (Liu et al., TACL 2024)
reports retrieval degradation from roughly 75 key-value pairs, and an interface
serialization reaches several hundred, so the record-count distribution is a
result of this pilot in its own right rather than a diagnostic.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from functools import lru_cache
from statistics import mean, median

import tiktoken

from ..logging_utils import get_logger

__all__ = [
    "LOST_IN_MIDDLE_HIGH",
    "LOST_IN_MIDDLE_LOW",
    "CellStats",
    "TokenCounter",
    "summarize",
]

logger = get_logger(__name__)

# Regime boundaries from Liu et al. (TACL 2024); used only to label the
# record-count distribution, never to filter anything.
LOST_IN_MIDDLE_LOW = 75
LOST_IN_MIDDLE_HIGH = 300


@lru_cache(maxsize=8)
def _encoder(name: str) -> tiktoken.Encoding:
    return tiktoken.get_encoding(name)


@dataclass(frozen=True)
class TokenCounter:
    """Token counts under one or more tiktoken encodings."""

    encodings: tuple[str, ...]

    def count(self, text: str) -> dict[str, int]:
        return {name: len(_encoder(name).encode(text)) for name in self.encodings}


@dataclass
class CellStats:
    """Accumulated statistics for one (arm, format, field order) cell."""

    arm: str
    fmt: str
    field_order: str
    detail_rank: int = -1
    n_samples: int = 0
    chars: list[int] = field(default_factory=list)
    tokens: dict[str, list[int]] = field(default_factory=dict)
    records: list[int] = field(default_factory=list)

    def add(self, text: str, counts: dict[str, int], n_records: int) -> None:
        self.n_samples += 1
        self.chars.append(len(text))
        self.records.append(n_records)
        for name, value in counts.items():
            self.tokens.setdefault(name, []).append(value)

    def as_rows(self, baseline: dict[str, float] | None = None) -> dict[str, float | int | str]:
        row: dict[str, float | int | str] = {
            "detail_rank": self.detail_rank,
            "arm": self.arm,
            "format": self.fmt,
            "field_order": self.field_order,
            "n_samples": self.n_samples,
            "mean_chars": round(mean(self.chars), 1),
            "mean_records": round(mean(self.records), 1),
            "median_records": int(median(self.records)),
            "max_records": max(self.records),
        }
        for name, values in sorted(self.tokens.items()):
            row[f"mean_tokens_{name}"] = round(mean(values), 1)
            row[f"median_tokens_{name}"] = int(median(values))
            row[f"p95_tokens_{name}"] = int(sorted(values)[int(0.95 * (len(values) - 1))])
            row[f"max_tokens_{name}"] = max(values)
            if baseline and name in baseline and baseline[name] > 0:
                row[f"tokens_vs_cheapest_{name}"] = round(mean(values) / baseline[name], 2)
        return row


def summarize(record_counts: Iterable[int]) -> dict[str, int | float]:
    """Bucket per-sample record counts against the Lost-in-the-Middle regime."""
    counts = list(record_counts)
    if not counts:
        return {}
    return {
        "n_samples": len(counts),
        "mean_records": round(mean(counts), 1),
        "median_records": int(median(counts)),
        "min_records": min(counts),
        "max_records": max(counts),
        f"n_below_{LOST_IN_MIDDLE_LOW}": sum(1 for c in counts if c < LOST_IN_MIDDLE_LOW),
        f"n_in_{LOST_IN_MIDDLE_LOW}_{LOST_IN_MIDDLE_HIGH}": sum(
            1 for c in counts if LOST_IN_MIDDLE_LOW <= c <= LOST_IN_MIDDLE_HIGH
        ),
        f"n_above_{LOST_IN_MIDDLE_HIGH}": sum(1 for c in counts if c > LOST_IN_MIDDLE_HIGH),
    }
