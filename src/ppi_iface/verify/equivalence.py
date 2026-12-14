"""Proof that the four formats carry the same information.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The claim the pilot rests on is that the only difference between the four
renderings of a sample is syntax.  This module checks it the only way that
counts: every rendering is parsed back and compared against the canonical
record field by field.  A single mismatch anywhere invalidates the comparison
and fails the run.

Two further checks run alongside, because an equivalence proof that misses them
would still leave the experiment broken:

* no measured quantity appears in any prompt (the target must not leak into the
  input it is predicted from);
* the formats agree pairwise, not only against the canonical record, so a
  shared bug in one direction cannot pass unnoticed.
"""

from __future__ import annotations

import json
import math
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any

import yaml

from ..logging_utils import get_logger
from ..record_schema import RecordSchema
from ..serialize import SerializerFactory, build_field_order
from .leakage import find_leaks

__all__ = ["EquivalenceReport", "canonical_key", "find_non_finite", "verify_record"]

logger = get_logger(__name__)


def canonical_key(record: dict[str, Any]) -> str:
    """Order-independent canonical form used for every comparison."""
    return json.dumps(record, sort_keys=True, ensure_ascii=False, separators=(",", ":"))


def find_non_finite(value: Any, path: str = "") -> list[str]:
    """Return the paths of any NaN or infinity in a canonical record.

    Round-trip comparison cannot catch these on its own.  ``canonical_key``
    compares serialized strings, and a NaN survives that comparison -- it is
    written as ``NaN`` and read back as a NaN, so the two keys match even
    though ``nan != nan``.  Meanwhile the four formats spell a NaN three
    different ways ("nan", ".nan", "NaN") and the JSON one is not valid JSON,
    so a single non-finite value breaks the equivalence the pilot rests on
    while every round-trip still passes.  Hence a structural check.
    """
    if isinstance(value, bool) or value is None:
        return []
    if isinstance(value, float):
        return [] if math.isfinite(value) else [f"{path or '<root>'} = {value!r}"]
    if isinstance(value, dict):
        return [p for k, v in value.items() for p in find_non_finite(v, f"{path}.{k}")]
    if isinstance(value, list):
        return [p for i, v in enumerate(value) for p in find_non_finite(v, f"{path}[{i}]")]
    return []


@dataclass
class EquivalenceReport:
    """Outcome over every checked (sample, format, field order) cell."""

    n_cells: int = 0
    n_round_trip_ok: int = 0
    n_cross_format_ok: int = 0
    n_leak_checks: int = 0
    failures: list[dict[str, str]] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.failures

    def merge(self, other: EquivalenceReport) -> None:
        self.n_cells += other.n_cells
        self.n_round_trip_ok += other.n_round_trip_ok
        self.n_cross_format_ok += other.n_cross_format_ok
        self.n_leak_checks += other.n_leak_checks
        self.failures.extend(other.failures)

    def as_dict(self) -> dict[str, Any]:
        return {
            "cells_checked": self.n_cells,
            "round_trip_exact": self.n_round_trip_ok,
            "cross_format_identical": self.n_cross_format_ok,
            "label_leak_checks": self.n_leak_checks,
            "n_failures": len(self.failures),
            "failures": self.failures[:50],
            "verdict": "PASS" if self.ok else "FAIL",
        }


def verify_record(
    canonical: dict[str, Any],
    formats: Iterable[str],
    field_order_variants: Iterable[str],
    shuffle_seed: int,
    schema: RecordSchema,
    forbidden_strings: Iterable[str] = (),
) -> EquivalenceReport:
    """Check one record of ``schema`` across every format and field ordering."""
    report = EquivalenceReport()
    non_finite = find_non_finite(canonical)
    if non_finite:
        report.failures.append(
            {
                "sample_id": canonical.get("sample", {}).get("sample_id", "<unknown>"),
                "format": "<canonical>",
                "field_order": "-",
                "check": "non_finite_value",
                "detail": f"NaN or infinity in the record: {non_finite[:3]}",
            }
        )
    expected = canonical_key(canonical)
    forbidden = list(forbidden_strings)
    sample_id = canonical.get("sample", {}).get("sample_id", "<unknown>")

    for variant in field_order_variants:
        order = build_field_order(variant, schema, shuffle_seed)
        parsed_keys: dict[str, str] = {}
        for name in formats:
            report.n_cells += 1
            serializer = SerializerFactory(name)
            try:
                text = serializer.render(canonical, order, schema)
                recovered = serializer.parse(text, schema)
            except (ValueError, KeyError, TypeError, yaml.YAMLError) as exc:
                report.failures.append(
                    {
                        "sample_id": sample_id,
                        "format": name,
                        "field_order": variant,
                        "check": "render_or_parse",
                        "detail": f"{type(exc).__name__}: {exc}",
                    }
                )
                continue

            actual = canonical_key(recovered)
            parsed_keys[name] = actual
            if actual == expected:
                report.n_round_trip_ok += 1
            else:
                report.failures.append(
                    {
                        "sample_id": sample_id,
                        "format": name,
                        "field_order": variant,
                        "check": "round_trip",
                        "detail": _first_difference(canonical, recovered),
                    }
                )

            report.n_leak_checks += 1
            leaked = find_leaks(text, forbidden)
            if leaked:
                report.failures.append(
                    {
                        "sample_id": sample_id,
                        "format": name,
                        "field_order": variant,
                        "check": "label_leak",
                        "detail": f"measured value present in prompt: {leaked[:3]}",
                    }
                )

        distinct = set(parsed_keys.values())
        if len(distinct) <= 1:
            report.n_cross_format_ok += 1
        else:
            report.failures.append(
                {
                    "sample_id": sample_id,
                    "format": "+".join(sorted(parsed_keys)),
                    "field_order": variant,
                    "check": "cross_format",
                    "detail": f"{len(distinct)} distinct parses across formats",
                }
            )
    return report


def _first_difference(expected: dict[str, Any], actual: dict[str, Any], path: str = "") -> str:
    """Describe the first field where two records diverge, for a usable failure message."""
    if type(expected) is not type(actual):
        return f"{path or '<root>'}: type {type(expected).__name__} vs {type(actual).__name__}"
    if isinstance(expected, dict):
        for key in sorted(set(expected) | set(actual)):
            if key not in expected:
                return f"{path}.{key}: unexpected field in parse"
            if key not in actual:
                return f"{path}.{key}: field lost in parse"
            found = _first_difference(expected[key], actual[key], f"{path}.{key}")
            if found:
                return found
        return ""
    if isinstance(expected, list):
        if len(expected) != len(actual):
            return f"{path}: length {len(expected)} vs {len(actual)}"
        for i, (left, right) in enumerate(zip(expected, actual, strict=True)):
            found = _first_difference(left, right, f"{path}[{i}]")
            if found:
                return found
        return ""
    return "" if expected == actual else f"{path}: {expected!r} vs {actual!r}"
