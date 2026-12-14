"""Sequence-only control arm: the contamination floor.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

SKEMPI 2.0 is public and widely redistributed, so a frozen model may simply
recall a measurement from its training data.  This arm gives the identifiers,
the chain sequences and the substitution -- and no geometry at all.  Whatever
it scores is the floor that any geometry-bearing arm has to beat before the
geometry can be said to have contributed anything.

The arm carries no per-residue records, so there is nothing for a record format
to vary; it is rendered in one format only, and that is stated in the README
rather than hidden.
"""

from __future__ import annotations

from typing import Any

from ..schema import SEQUENCE_ONLY_FIELDS, coerce, field_type, render_scalar

__all__ = ["SEQUENCE_ONLY_QUESTION", "parse_sequence_only", "render_sequence_only"]

SEQUENCE_ONLY_QUESTION = (
    "How much of any score is recall of a public dataset rather than reasoning?"
)


def render_sequence_only(record: dict[str, Any]) -> str:
    """Render the one-block sequence-only record as markdown key-value text."""
    lines = ["# sequence_only_record", "## sequence_only"]
    lines.extend(
        f"{field}: {render_scalar(record['sequence_only'][field])}"
        for field in SEQUENCE_ONLY_FIELDS
    )
    return "\n".join(lines) + "\n"


def parse_sequence_only(text: str) -> dict[str, Any]:
    """Recover the sequence-only record.

    Raises:
        ValueError: on a line that is neither a heading nor a ``key: value`` pair.
    """
    parsed: dict[str, Any] = {}
    for raw_line in text.splitlines():
        line = raw_line.rstrip()
        if not line or line.startswith("#"):
            continue
        key, separator, value = line.partition(":")
        if not separator:
            raise ValueError(f"not a key-value line: {line!r}")
        name = key.strip()
        parsed[name] = coerce(value.strip(), field_type("sequence_only", name))
    return {"sequence_only": parsed}
