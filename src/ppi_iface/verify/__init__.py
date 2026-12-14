"""Verification that the format comparison is sound.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.
"""

from __future__ import annotations

from .equivalence import EquivalenceReport, canonical_key, find_non_finite, verify_record
from .leakage import distinctive_tokens, find_leaks

__all__ = [
    "EquivalenceReport",
    "canonical_key",
    "distinctive_tokens",
    "find_leaks",
    "find_non_finite",
    "verify_record",
]
