"""Markdown key-value serializer.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

One ``key: value`` line per field under Markdown headings.  This is the format
the only published record-format benchmark ranks first (improvingagents.com,
not peer reviewed, single model), which is why it is tested here rather than
assumed.
"""

from __future__ import annotations

from typing import Any

from ..record_schema import RecordSchema
from ..schema import render_scalar
from .base import coerce_block, register_serializer
from .field_order import FieldOrder

__all__ = ["MarkdownKeyValueSerializer"]

_ROOT = "# record"


class MarkdownKeyValueSerializer:
    """Headed key-value blocks, one heading level per nesting level."""

    name = "markdown_kv"
    file_suffix = "md"

    def render(self, record: dict[str, Any], order: FieldOrder, schema: RecordSchema) -> str:
        lines: list[str] = [_ROOT]
        for spec in schema.top_level():
            fields = order.of(spec.name)
            if not spec.repeated:
                lines.append(f"## {spec.name}")
                lines.extend(f"{f}: {render_scalar(record[spec.name][f])}" for f in fields)
                continue
            for index, row in enumerate(record[spec.name], start=1):
                marker = row[spec.order_field] if spec.order_field else index
                lines.append(f"## {spec.name} {marker}")
                lines.extend(f"{f}: {render_scalar(row[f])}" for f in fields)
                for child in schema.children_of(spec.name):
                    child_fields = order.of(child.name)
                    for child_index, nested in enumerate(row.get(child.name, []), start=1):
                        child_marker = (
                            nested[child.order_field] if child.order_field else child_index
                        )
                        lines.append(f"### {child.name} {child_marker}")
                        lines.extend(f"{f}: {render_scalar(nested[f])}" for f in child_fields)
        return "\n".join(lines) + "\n"

    def parse(self, text: str, schema: RecordSchema) -> dict[str, Any]:
        """Recover the record with a heading state machine.

        Raises:
            ValueError: on an unexpected heading, a key-value line outside any
                block, or a line that is neither.
        """
        singles: dict[str, dict[str, Any]] = {}
        repeated: dict[str, list[dict[str, Any]]] = {}
        by_name = {b.name: b for b in schema.blocks}
        current: dict[str, Any] | None = None
        last_parent: dict[str, Any] | None = None

        for raw_line in text.splitlines():
            line = raw_line.rstrip()
            if not line or line == _ROOT:
                continue
            if line.startswith("### "):
                name = line[4:].strip().rsplit(" ", 1)[0]
                spec = by_name.get(name)
                if spec is None or spec.parent is None:
                    raise ValueError(f"unexpected nested heading: {line!r}")
                if last_parent is None:
                    raise ValueError(f"nested heading before its parent: {line!r}")
                current = {}
                last_parent.setdefault(name, []).append(current)
                continue
            if line.startswith("## "):
                head = line[3:].strip()
                name = head if head in by_name else head.rsplit(" ", 1)[0]
                spec = by_name.get(name)
                if spec is None or spec.parent is not None:
                    raise ValueError(f"unexpected block heading: {line!r}")
                if spec.repeated:
                    current = {}
                    repeated.setdefault(name, []).append(current)
                    last_parent = current
                else:
                    current = singles.setdefault(name, {})
                    last_parent = None
                continue
            if current is None:
                raise ValueError(f"key-value line outside a block: {line!r}")
            key, separator, value = line.partition(":")
            if not separator:
                raise ValueError(f"not a key-value line: {line!r}")
            current[key.strip()] = value.strip()

        out: dict[str, Any] = {}
        for spec in schema.top_level():
            if not spec.repeated:
                out[spec.name] = coerce_block(schema, spec.name, singles.get(spec.name, {}))
                continue
            children = schema.children_of(spec.name)
            child_names = {c.name for c in children}
            rows = []
            for row in repeated.get(spec.name, []):
                item = coerce_block(
                    schema, spec.name, {k: v for k, v in row.items() if k not in child_names}
                )
                for child in children:
                    item[child.name] = [
                        coerce_block(schema, child.name, nested)
                        for nested in row.get(child.name, [])
                    ]
                rows.append(item)
            out[spec.name] = rows
        return out


register_serializer(MarkdownKeyValueSerializer())
