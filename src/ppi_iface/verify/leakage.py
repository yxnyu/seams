"""Scan a rendered prompt for the measurement it is supposed to predict.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The structural guarantee comes first: the canonical schema declares no
measured field, so a target cannot reach a prompt through a declared field.
This scan is the second line of defence against an accidental one, for
instance a measured value smuggled in through an identifier.

The scan has to be precise to be worth running.  A target rounded to two
decimals, such as ``0.07``, occurs by chance as a relative-SASA value in almost
every prompt, so scanning for it reports a leak on every sample and teaches the
reader to ignore the check.  Only distinctive renderings of a measurement are
scanned -- at least three decimal places, or scientific notation -- and each is
matched at numeric token boundaries rather than as a bare substring.
"""

from __future__ import annotations

import re
from collections.abc import Iterable

__all__ = ["distinctive_tokens", "find_leaks"]

_MIN_DECIMALS = 3
_BOUNDARY = r"(?<![0-9eE.+\-])%s(?![0-9eE.+\-])"
_SCIENTIFIC = re.compile(r"^[0-9.]+[eE][+\-]?\d+$")


def distinctive_tokens(values: Iterable[str]) -> list[str]:
    """Keep the measured values that are specific enough to scan for.

    A value is kept when it is in scientific notation, or has at least three
    decimal places.  Anything coarser collides with ordinary feature values and
    is covered by the schema guarantee instead.
    """
    kept: list[str] = []
    for raw in values:
        text = raw.strip()
        if not text:
            continue
        if _SCIENTIFIC.match(text):
            kept.append(text)
            continue
        _, _, decimals = text.partition(".")
        if len(decimals) >= _MIN_DECIMALS and decimals.rstrip("0"):
            kept.append(text)
    return sorted(set(kept))


def find_leaks(text: str, tokens: Iterable[str]) -> list[str]:
    """Return the tokens that occur in ``text`` as whole numeric tokens."""
    return [token for token in tokens if re.search(_BOUNDARY % re.escape(token), text) is not None]
