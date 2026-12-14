"""YAML serializer.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Block style, insertion-ordered, no flow collections, so the rendered text has
one field per line exactly like the other three formats.
"""

from __future__ import annotations

from typing import Any

import yaml

from ..record_schema import RecordSchema
from .base import register_serializer
from .field_order import FieldOrder
from .nested_json import _build, _recover

__all__ = ["YamlSerializer"]


class YamlSerializer:
    """YAML mapping with the same nesting as the record."""

    name = "yaml"
    file_suffix = "yaml"

    def render(self, record: dict[str, Any], order: FieldOrder, schema: RecordSchema) -> str:
        return yaml.safe_dump(
            _build(schema, record, order), sort_keys=False, default_flow_style=False, width=4096
        )

    def parse(self, text: str, schema: RecordSchema) -> dict[str, Any]:
        """Load with ``yaml.safe_load`` and re-apply the declared types.

        Raises:
            ValueError: if the top-level blocks are not the schema's.
        """
        loaded = yaml.safe_load(text)
        expected = {b.name for b in schema.top_level()}
        if not isinstance(loaded, dict) or set(loaded) != expected:
            raise ValueError(
                f"unexpected YAML top level for schema {schema.name!r}: "
                f"expected {sorted(expected)}"
            )
        return _recover(schema, loaded)


register_serializer(YamlSerializer())
