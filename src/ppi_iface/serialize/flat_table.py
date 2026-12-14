"""Flat delimited-table serializer.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The record is normalized into one table per block, each a header row plus data
rows.  Nesting is carried by the parent's ordering field as a foreign key and
restored on parse, so the block layout loses nothing.

Every field name and value is checked for the delimiter, the block-heading
marker and newlines on render: any of those would make the table ambiguous and
silently break equivalence.
"""

from __future__ import annotations

from typing import Any

from ..record_schema import RecordSchema
from ..schema import render_scalar
from .base import coerce_block, register_serializer, walk_rows
from .field_order import FieldOrder

__all__ = ["DELIMITER", "FlatTableSerializer"]

DELIMITER = "|"
_HEADING_PREFIX = "# "


def _row(values: list[str]) -> str:
    """Join one row, rejecting any value that would make the table ambiguous.

    Three things are unsafe, not just the delimiter: a value in the first
    column beginning with the block-heading marker would start a new block and
    silently discard the rows after it, and an embedded newline would split one
    row into two.  Whether the first column can hold such a value depends on
    the field-order permutation, so the check is structural rather than left to
    the seed.
    """
    for value in values:
        if DELIMITER in value:
            raise ValueError(f"value contains the table delimiter {DELIMITER!r}: {value!r}")
        if "\n" in value or "\r" in value:
            raise ValueError(f"value contains a newline, which would split the row: {value!r}")
        if value.startswith(_HEADING_PREFIX):
            raise ValueError(
                f"value starts with the block-heading marker {_HEADING_PREFIX!r}: {value!r}"
            )
    return DELIMITER.join(values)


class FlatTableSerializer:
    """One delimited table per block."""

    name = "flat_table"
    file_suffix = "txt"

    def render(self, record: dict[str, Any], order: FieldOrder, schema: RecordSchema) -> str:
        lines: list[str] = []
        for spec in schema.blocks:
            fields = list(order.of(spec.name))
            if lines:
                lines.append("")
            lines.append(f"{_HEADING_PREFIX}{spec.name}")
            lines.append(_row(fields))
            for row in walk_rows(schema, record, spec.name):
                lines.append(_row([render_scalar(row[f]) for f in fields]))
        return "\n".join(lines) + "\n"

    def parse(self, text: str, schema: RecordSchema) -> dict[str, Any]:
        """Read the tables and rejoin nested blocks onto their parents.

        Raises:
            ValueError: on a missing block, a ragged row, a single-row block
                that does not hold exactly one row, or a nested row whose
                foreign key matches no parent.
        """
        tables = _split_blocks(text)
        missing = [b.name for b in schema.blocks if b.name not in tables]
        if missing:
            raise ValueError(f"flat table for schema {schema.name!r} missing blocks: {missing}")

        out: dict[str, Any] = {}
        parents: dict[str, dict[Any, dict[str, Any]]] = {}
        for spec in schema.top_level():
            rows = tables[spec.name]
            if not spec.repeated:
                if len(rows) != 1:
                    raise ValueError(
                        f"block {spec.name!r} must hold exactly one row, found {len(rows)}"
                    )
                out[spec.name] = coerce_block(schema, spec.name, rows[0])
                continue
            built = [coerce_block(schema, spec.name, row) for row in rows]
            for child in schema.children_of(spec.name):
                for item in built:
                    item[child.name] = []
            if spec.order_field is not None:
                parents[spec.name] = {item[spec.order_field]: item for item in built}
            out[spec.name] = built

        for spec in schema.blocks:
            if spec.parent is None:
                continue
            parent_spec = schema.block(spec.parent)
            key_field = parent_spec.order_field
            lookup = parents.get(spec.parent, {})
            for raw in tables[spec.name]:
                nested = coerce_block(schema, spec.name, raw)
                if key_field is None:
                    raise ValueError(f"block {spec.parent!r} has no order field to rejoin on")
                parent = lookup.get(nested[key_field])
                if parent is None:
                    raise ValueError(
                        f"{spec.name} row references unknown {key_field} {nested[key_field]!r}"
                    )
                parent[spec.name].append(nested)
            if spec.order_field is not None:
                for parent in lookup.values():
                    parent[spec.name].sort(key=lambda n: n[spec.order_field])
        return out


def _split_blocks(text: str) -> dict[str, list[dict[str, str]]]:
    tables: dict[str, list[dict[str, str]]] = {}
    name = ""
    header: list[str] = []
    for raw_line in text.splitlines():
        line = raw_line.rstrip()
        if not line:
            continue
        if line.startswith(_HEADING_PREFIX):
            name = line[len(_HEADING_PREFIX) :].strip()
            tables[name] = []
            header = []
            continue
        if not name:
            raise ValueError(f"table row before any block heading: {line!r}")
        cells = line.split(DELIMITER)
        if not header:
            header = cells
            continue
        if len(cells) != len(header):
            raise ValueError(
                f"block {name!r}: row has {len(cells)} cells, header has {len(header)}"
            )
        tables[name].append(dict(zip(header, cells, strict=True)))
    return tables


register_serializer(FlatTableSerializer())
