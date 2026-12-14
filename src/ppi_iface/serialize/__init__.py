"""Serializers for the canonical interface record.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Importing this package registers all four formats.  They are deliberately
treated as peers: the published evidence on record formats is weak and points
away from nested JSON, so no format is privileged as the default.
"""

from __future__ import annotations

from .base import (
    SERIALIZER_REGISTRY,
    Serializer,
    SerializerFactory,
    available_formats,
    register_serializer,
    walk_rows,
)
from .field_order import FieldOrder, build_field_order
from .flat_table import FlatTableSerializer
from .markdown_kv import MarkdownKeyValueSerializer
from .nested_json import NestedJsonSerializer
from .yaml_fmt import YamlSerializer

__all__ = [
    "SERIALIZER_REGISTRY",
    "FieldOrder",
    "FlatTableSerializer",
    "MarkdownKeyValueSerializer",
    "NestedJsonSerializer",
    "Serializer",
    "SerializerFactory",
    "YamlSerializer",
    "available_formats",
    "build_field_order",
    "register_serializer",
    "walk_rows",
]
