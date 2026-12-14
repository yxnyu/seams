"""Nested JSON serializer.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The format three recent agent systems reach for by default.  Included as the
incumbent baseline, not as the presumed best choice: on records with fixed
fields it repeats every key once per record.
"""

from __future__ import annotations

import json
from typing import Any

from ..record_schema import RecordSchema
from .base import coerce_block, register_serializer
from .field_order import FieldOrder

__all__ = ["NestedJsonSerializer"]


def _build(
    schema: RecordSchema, record: dict[str, Any], order: FieldOrder
) -> dict[str, Any]:
    payload: dict[str, Any] = {}
    for spec in schema.top_level():
        fields = order.of(spec.name)
        if not spec.repeated:
            payload[spec.name] = {f: record[spec.name][f] for f in fields}
            continue
        rows = []
        for row in record[spec.name]:
            item: dict[str, Any] = {f: row[f] for f in fields}
            for child in schema.children_of(spec.name):
                child_fields = order.of(child.name)
                item[child.name] = [
                    {f: nested[f] for f in child_fields} for nested in row.get(child.name, [])
                ]
            rows.append(item)
        payload[spec.name] = rows
    return payload


def _recover(schema: RecordSchema, loaded: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for spec in schema.top_level():
        if not spec.repeated:
            out[spec.name] = coerce_block(schema, spec.name, loaded[spec.name])
            continue
        rows = []
        for row in loaded[spec.name]:
            children = schema.children_of(spec.name)
            child_names = {c.name for c in children}
            item = coerce_block(
                schema, spec.name, {k: v for k, v in row.items() if k not in child_names}
            )
            for child in children:
                item[child.name] = [
                    coerce_block(schema, child.name, nested) for nested in row.get(child.name, [])
                ]
            rows.append(item)
        out[spec.name] = rows
    return out


class NestedJsonSerializer:
    """Indented JSON object, nested as the schema declares."""

    name = "nested_json"
    file_suffix = "json"

    def render(self, record: dict[str, Any], order: FieldOrder, schema: RecordSchema) -> str:
        # allow_nan=False: a non-finite float would otherwise be written as the
        # bare literal NaN or Infinity, which is not valid JSON and which the
        # other three formats spell differently.  Better to fail loudly.
        return (
            json.dumps(_build(schema, record, order), indent=2, ensure_ascii=False, allow_nan=False)
            + "\n"
        )

    def parse(self, text: str, schema: RecordSchema) -> dict[str, Any]:
        """Load the document and re-apply the declared types.

        Raises:
            ValueError: if the top-level blocks are not the schema's.
        """
        loaded = json.loads(text)
        expected = {b.name for b in schema.top_level()}
        if not isinstance(loaded, dict) or set(loaded) != expected:
            raise ValueError(
                f"unexpected JSON top level for schema {schema.name!r}: "
                f"expected {sorted(expected)}"
            )
        return _recover(schema, loaded)


register_serializer(NestedJsonSerializer())
