"""Serializer protocol, registry, and the shared block-walking helpers.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

A serializer is a bijection between a record and text, for *any* record schema.
Registering one means promising both directions:
``parse(render(record)) == record``, which ``ppi_iface.verify.equivalence``
checks for every sample in a run.

Serializers take the schema as an argument rather than knowing the block names,
because granularity and format are separate axes of the experiment: each of the
four formats must be able to render each granularity.
"""

from __future__ import annotations

from typing import Any, Protocol, runtime_checkable

from ..record_schema import RecordSchema
from ..schema import coerce, render_scalar
from .field_order import FieldOrder

__all__ = [
    "SERIALIZER_REGISTRY",
    "Serializer",
    "SerializerFactory",
    "available_formats",
    "coerce_block",
    "register_serializer",
    "walk_rows",
]


@runtime_checkable
class Serializer(Protocol):
    """Text codec for a record of any registered schema."""

    name: str
    file_suffix: str

    def render(self, record: dict[str, Any], order: FieldOrder, schema: RecordSchema) -> str:
        """Render the record as text."""

    def parse(self, text: str, schema: RecordSchema) -> dict[str, Any]:
        """Recover the record from text produced by :meth:`render`."""


SERIALIZER_REGISTRY: dict[str, Serializer] = {}


def register_serializer(serializer: Serializer) -> Serializer:
    """Add a serializer to the registry, rejecting duplicate names."""
    if serializer.name in SERIALIZER_REGISTRY:
        raise ValueError(f"serializer already registered: {serializer.name}")
    SERIALIZER_REGISTRY[serializer.name] = serializer
    return serializer


def SerializerFactory(name: str) -> Serializer:  # noqa: N802 - project factory convention
    """Look up a serializer by name.

    Raises:
        KeyError: for an unregistered name, listing what is available.
    """
    try:
        return SERIALIZER_REGISTRY[name]
    except KeyError as exc:
        raise KeyError(
            f"unknown format {name!r}; available: {sorted(SERIALIZER_REGISTRY)}"
        ) from exc


def available_formats() -> tuple[str, ...]:
    return tuple(sorted(SERIALIZER_REGISTRY))


def coerce_block(schema: RecordSchema, block: str, raw: dict[str, Any]) -> dict[str, Any]:
    """Coerce a parsed block to its declared types.

    Applied by every parser so that type normalization is shared rather than
    reimplemented per format.

    Raises:
        KeyError: for a field the schema does not declare.
    """
    return {
        name: coerce(render_scalar(value), schema.field_type(block, name))
        for name, value in sorted(raw.items(), key=lambda kv: kv[0])
    }


def walk_rows(schema: RecordSchema, record: dict[str, Any], block: str) -> list[dict[str, Any]]:
    """Return a block's rows, whether it is single-row, repeated, or nested.

    A nested block's rows are gathered across all of its parent's rows, in
    parent order, which is the order the flat table writes them in.
    """
    spec = schema.block(block)
    if spec.parent is None:
        value = record[block]
        return list(value) if spec.repeated else [value]
    return [child for parent in record[spec.parent] for child in parent.get(block, [])]
