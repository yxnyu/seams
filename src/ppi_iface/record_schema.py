"""Record schemas: what blocks a record has, so serializers need not know.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The pilot varies two things independently and must not confound them:

* **granularity** -- how much of the interface is described: sequence only,
  eight aggregate scalars, an interface card, or the full geometry dump;
* **format** -- how that content is written down: Markdown key-value, YAML,
  flat table, nested JSON.

Those are separate axes, so a granularity is a *record schema* and a format is
a *serializer*, and every schema renders in every format.  Before this module
existed the four serializers hardcoded the full-geometry block names, which
made a new granularity look like a fifth format -- the one thing it must not
be, since then granularity and format could not be crossed.

A schema is a sequence of blocks.  A block is either single-row or repeated,
and a repeated block may nest one level inside another repeated block.  One
level is enough for every granularity here and keeps the serializers simple;
a deeper schema is rejected at construction rather than mis-rendered.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Final

from .schema import (
    ANCHOR_FIELDS,
    CARD_CONTACT_FIELDS,
    CARD_MUTATION_FIELDS,
    CARD_OVERVIEW_FIELDS,
    CARD_PROVENANCE_FIELDS,
    CARD_QUERY_SITE_FIELDS,
    NEIGHBOR_FIELDS,
    SAMPLE_FIELDS,
    SEQUENCE_ONLY_FIELDS,
    SUMMARY_FIELDS,
)

__all__ = [
    "BlockSpec",
    "RecordSchema",
    "SCHEMA_REGISTRY",
    "SchemaFactory",
    "available_schemas",
    "register_schema",
]


@dataclass(frozen=True)
class BlockSpec:
    """One block of a record.

    Attributes:
        name: the block's key in the record dict.
        fields: declared field name -> type string, in canonical order.
        repeated: True when the block holds a list of rows.
        parent: the repeated block this one nests inside, if any.
        order_field: the field that fixes row order on parse, for a repeated
            block whose order carries meaning.
    """

    name: str
    fields: dict[str, str]
    repeated: bool = False
    parent: str | None = None
    order_field: str | None = None


@dataclass(frozen=True)
class RecordSchema:
    """A granularity: the blocks its records have, and their nesting."""

    name: str
    blocks: tuple[BlockSpec, ...]
    description: str = ""

    def __post_init__(self) -> None:
        names = [b.name for b in self.blocks]
        if len(names) != len(set(names)):
            raise ValueError(f"schema {self.name!r} has duplicate block names: {names}")
        for block in self.blocks:
            if block.parent is None:
                continue
            if block.parent not in names:
                raise ValueError(f"block {block.name!r} names an unknown parent {block.parent!r}")
            parent = self.block(block.parent)
            if not parent.repeated or not block.repeated:
                raise ValueError(
                    f"only a repeated block may nest in a repeated block: {block.name!r}"
                )
            if parent.parent is not None:
                raise ValueError(
                    f"schema {self.name!r} nests more than one level deep at {block.name!r}; "
                    "the serializers support one"
                )
            # The flat-table format carries nesting as a foreign key, so a
            # nested block must declare its parent's ordering field.
            if parent.order_field is not None and parent.order_field not in block.fields:
                raise ValueError(
                    f"nested block {block.name!r} must declare its parent's order field "
                    f"{parent.order_field!r} so the flat table can rejoin it"
                )

    def block(self, name: str) -> BlockSpec:
        """Return a block by name.

        Raises:
            KeyError: if the schema has no such block.
        """
        for block in self.blocks:
            if block.name == name:
                return block
        raise KeyError(
            f"schema {self.name!r} has no block {name!r}; has {[b.name for b in self.blocks]}"
        )

    def field_type(self, block: str, field: str) -> str:
        """Return the declared type of ``block.field``.

        Raises:
            KeyError: if the field is not declared, which is the intended
                failure mode: an undeclared field must never be serialized.
        """
        return self.block(block).fields[field]

    def top_level(self) -> tuple[BlockSpec, ...]:
        return tuple(b for b in self.blocks if b.parent is None)

    def children_of(self, name: str) -> tuple[BlockSpec, ...]:
        return tuple(b for b in self.blocks if b.parent == name)

    def fields_of(self, name: str) -> tuple[str, ...]:
        return tuple(self.block(name).fields)


SCHEMA_REGISTRY: dict[str, RecordSchema] = {}


def register_schema(schema: RecordSchema) -> RecordSchema:
    """Add a schema to the registry, rejecting duplicate names."""
    if schema.name in SCHEMA_REGISTRY:
        raise ValueError(f"schema already registered: {schema.name}")
    SCHEMA_REGISTRY[schema.name] = schema
    return schema


def SchemaFactory(name: str) -> RecordSchema:  # noqa: N802 - project factory convention
    """Look up a schema by name.

    Raises:
        KeyError: for an unregistered name, listing what is available.
    """
    try:
        return SCHEMA_REGISTRY[name]
    except KeyError as exc:
        raise KeyError(
            f"unknown record schema {name!r}; available: {sorted(SCHEMA_REGISTRY)}"
        ) from exc


def available_schemas() -> tuple[str, ...]:
    return tuple(sorted(SCHEMA_REGISTRY))


# --------------------------------------------------------------------------
# The granularities that use the geometry-dump block set.
# --------------------------------------------------------------------------

FULL_GEOMETRY_SCHEMA: Final[RecordSchema] = register_schema(
    RecordSchema(
        name="full_geometry",
        description=(
            "every selected anchor with its K nearest neighbours and their invariant geometry"
        ),
        blocks=(
            BlockSpec("sample", dict(SAMPLE_FIELDS)),
            BlockSpec("interface_summary", dict(SUMMARY_FIELDS)),
            BlockSpec("anchors", dict(ANCHOR_FIELDS), repeated=True, order_field="anchor_id"),
            BlockSpec(
                "neighbors",
                dict(NEIGHBOR_FIELDS),
                repeated=True,
                parent="anchors",
                order_field="rank",
            ),
        ),
    )
)

AGGREGATE_SCALARS_SCHEMA: Final[RecordSchema] = register_schema(
    RecordSchema(
        name="aggregate_scalars",
        description=(
            "identifiers and the eight interface scalars, reproducing Agent Rosetta's choice"
        ),
        blocks=(
            BlockSpec("sample", dict(SAMPLE_FIELDS)),
            BlockSpec("interface_summary", dict(SUMMARY_FIELDS)),
            BlockSpec("anchors", dict(ANCHOR_FIELDS), repeated=True, order_field="anchor_id"),
            BlockSpec(
                "neighbors",
                dict(NEIGHBOR_FIELDS),
                repeated=True,
                parent="anchors",
                order_field="rank",
            ),
        ),
    )
)

INTERFACE_CARD_SCHEMA: Final[RecordSchema] = register_schema(
    RecordSchema(
        name="interface_card",
        description=(
            "per-residue but pre-interpreted: named roles, classified contacts, "
            "a precomputed mutation diff, and provenance"
        ),
        blocks=(
            BlockSpec("overview", dict(CARD_OVERVIEW_FIELDS)),
            BlockSpec("query_site", dict(CARD_QUERY_SITE_FIELDS)),
            BlockSpec("mutation_effect", dict(CARD_MUTATION_FIELDS)),
            BlockSpec("contacts", dict(CARD_CONTACT_FIELDS), repeated=True, order_field="rank"),
            BlockSpec("provenance", dict(CARD_PROVENANCE_FIELDS)),
        ),
    )
)

SEQUENCE_ONLY_SCHEMA: Final[RecordSchema] = register_schema(
    RecordSchema(
        name="sequence_only",
        description="identifiers, chain sequences and the substitution; no geometry at all",
        blocks=(BlockSpec("sequence_only", dict(SEQUENCE_ONLY_FIELDS)),),
    )
)


def record_blocks(schema: RecordSchema, record: dict[str, Any]) -> dict[str, Any]:
    """Return the record's blocks, checked against the schema.

    Raises:
        ValueError: if the record's blocks do not match the schema's.
    """
    expected = {b.name for b in schema.top_level()}
    actual = set(record)
    if expected != actual:
        raise ValueError(
            f"record does not match schema {schema.name!r}: "
            f"missing {sorted(expected - actual)}, unexpected {sorted(actual - expected)}"
        )
    return record
