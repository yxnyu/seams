"""Field orderings used by every serializer.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Two orderings exist.  ``canonical`` is the schema declaration order, shared by
all four formats so that the only difference between them is syntax.
``shuffled`` is a seeded permutation applied identically to all four, which
turns field order into a separate, measurable factor instead of a confound.

An ordering is built for a given record schema, so a new granularity gets
orderings without touching this module.
"""

from __future__ import annotations

import random
from dataclasses import dataclass

from ..record_schema import RecordSchema

__all__ = ["FieldOrder", "build_field_order"]


@dataclass(frozen=True)
class FieldOrder:
    """Per-block field sequence for one record schema."""

    name: str
    schema_name: str
    orders: dict[str, tuple[str, ...]]

    def of(self, block: str) -> tuple[str, ...]:
        """Return the field sequence for a block.

        Raises:
            KeyError: if the block is not in this ordering's schema.
        """
        try:
            return self.orders[block]
        except KeyError as exc:
            raise KeyError(
                f"ordering {self.name!r} for schema {self.schema_name!r} has no block {block!r}"
            ) from exc


def build_field_order(variant: str, schema: RecordSchema, seed: int = 1234) -> FieldOrder:
    """Return the named field ordering for ``schema``.

    Raises:
        ValueError: for an unknown variant name.
    """
    if variant == "canonical":
        return FieldOrder(
            name="canonical",
            schema_name=schema.name,
            orders={block.name: tuple(block.fields) for block in schema.blocks},
        )
    if variant == "shuffled":
        rng = random.Random(seed)
        orders: dict[str, tuple[str, ...]] = {}
        for block in schema.blocks:
            names = list(block.fields)
            rng.shuffle(names)
            orders[block.name] = tuple(names)
        return FieldOrder(name="shuffled", schema_name=schema.name, orders=orders)
    raise ValueError(f"unknown field-order variant: {variant!r}")
