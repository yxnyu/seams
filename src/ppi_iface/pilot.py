"""The experiment matrix: which granularity, format and field ordering to render.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Three axes, crossed, and kept apart on purpose:

* **granularity** -- how much of the interface the prompt describes;
* **format** -- how that content is written down;
* **field order** -- canonical or a seeded permutation.

Granularity is the axis the pilot exists to measure, and it needs a rung
between "eight numbers" and "two thousand key-value pairs".  Without
``interface_card`` the ladder was 12 lines, 26 lines, 2314 lines -- which is
not a gradient but a gap, and no experiment over it can answer how much detail
helps.  The predictions are written down before the run, in
``docs/interface-card-spec.md`` section 7.

Each granularity is a record schema, so every granularity renders in every
format.  Controls are record transforms that keep a granularity's schema.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Final

from .config import SerializationConfig
from .logging_utils import get_logger

__all__ = [
    "ARMS",
    "Arm",
    "Cell",
    "CONTROL_ARMS",
    "FULL_ARM",
    "GRANULARITY_LADDER",
    "SEQUENCE_ONLY_ARM",
    "arm_named",
    "enumerate_cells",
    "select_samples",
]

logger = get_logger(__name__)

FULL_ARM = "full_geometry"
SEQUENCE_ONLY_ARM = "sequence_only"
CARD_ARM = "interface_card"


@dataclass(frozen=True)
class Arm:
    """One condition on the granularity axis, or a control over one.

    Attributes:
        name: the arm's identifier, used in file names and reports.
        schema: the record schema its records conform to.
        kind: ``"granularity"`` for a rung on the ladder, ``"control"`` for a
            transform that answers an alternative explanation.
        detail_rank: position on the granularity ladder, 0 = least detail.
            Controls share their source granularity's rank.
        question: what this arm is in the experiment to answer.
    """

    name: str
    schema: str
    kind: str
    detail_rank: int
    question: str


# The ladder, least detail first.  Ranks are the axis the pilot measures.
GRANULARITY_LADDER: Final[tuple[Arm, ...]] = (
    Arm(
        name=SEQUENCE_ONLY_ARM,
        schema="sequence_only",
        kind="granularity",
        detail_rank=0,
        question="how much of any score is recall of a public dataset rather than reasoning",
    ),
    Arm(
        name="aggregate_scalars",
        schema="aggregate_scalars",
        kind="granularity",
        detail_rank=1,
        question=(
            "do eight aggregate scalars already carry everything usable "
            "(Agent Rosetta's choice)"
        ),
    ),
    Arm(
        name=CARD_ARM,
        schema="interface_card",
        kind="granularity",
        detail_rank=2,
        question=(
            "does per-residue detail help once the geometry has been interpreted "
            "into named roles"
        ),
    ),
    Arm(
        name=FULL_ARM,
        schema="full_geometry",
        kind="granularity",
        detail_rank=3,
        question="does raw per-residue geometry help, or does its length hurt",
    ),
)

CONTROL_ARMS: Final[tuple[Arm, ...]] = (
    Arm(
        name="distance_shuffled",
        schema="full_geometry",
        kind="control",
        detail_rank=3,
        question="is the agent reading the geometry, or only the residue identities",
    ),
)

ARMS: Final[tuple[Arm, ...]] = GRANULARITY_LADDER + CONTROL_ARMS


def arm_named(name: str) -> Arm:
    """Look up an arm by name.

    Raises:
        KeyError: for an unknown arm, listing what is available.
    """
    for arm in ARMS:
        if arm.name == name:
            return arm
    raise KeyError(f"unknown arm {name!r}; available: {[a.name for a in ARMS]}")


@dataclass(frozen=True)
class Cell:
    """One rendering condition: an arm, a format, and a field ordering."""

    arm: str
    fmt: str
    field_order: str

    @property
    def key(self) -> str:
        return f"{self.arm}__{self.fmt}__{self.field_order}"

    @property
    def filename(self) -> str:
        return f"{self.key}.jsonl"


def enumerate_cells(cfg: SerializationConfig) -> tuple[Cell, ...]:
    """Build the matrix: every granularity in every format, plus the controls.

    Granularity and format are crossed completely, because a granularity that
    only existed in one format would be a fifth format rather than a rung on
    the ladder, and the two axes could then not be separated.  Field order is
    crossed too: the three cheap granularities together cost under 2 % of the
    full-geometry arm, so there is nothing to save by thinning the matrix
    anywhere except in the full-geometry cells, which were always the budget.

    Controls are rendered in every format under the canonical ordering only: a
    second ordering there would multiply cost without answering a further
    question.
    """
    cells: list[Cell] = []
    for arm in GRANULARITY_LADDER:
        for fmt in cfg.formats:
            for variant in cfg.field_order_variants:
                cells.append(Cell(arm.name, fmt, variant))
    for arm in CONTROL_ARMS:
        if arm.name not in cfg.control_arms:
            continue
        for fmt in cfg.formats:
            cells.append(Cell(arm.name, fmt, "canonical"))
    return tuple(cells)


def select_samples(
    sample_ids: list[str],
    sample_cluster: dict[str, str],
    max_samples: int,
) -> list[str]:
    """Pick a homology-diverse subset by round-robin over clusters.

    One sample is taken from each cluster before any cluster contributes a
    second, so a small pilot subset spans as many independent complexes as its
    size allows instead of over-representing the few complexes that carry
    hundreds of measurements.  ``max_samples == 0`` keeps everything.
    """
    ordered = sorted(sample_ids)
    if max_samples <= 0 or max_samples >= len(ordered):
        return ordered

    by_cluster: dict[str, list[str]] = defaultdict(list)
    for sample_id in ordered:
        by_cluster[sample_cluster.get(sample_id, sample_id)].append(sample_id)

    clusters = sorted(by_cluster, key=lambda c: (-len(by_cluster[c]), c))
    chosen: list[str] = []
    depth = 0
    while len(chosen) < max_samples:
        added = False
        for cluster in clusters:
            members = by_cluster[cluster]
            if depth < len(members):
                chosen.append(members[depth])
                added = True
                if len(chosen) == max_samples:
                    break
        if not added:
            break
        depth += 1
    logger.info(
        "selected %d of %d samples across %d clusters (round-robin depth %d)",
        len(chosen),
        len(ordered),
        len({sample_cluster.get(s, s) for s in chosen}),
        depth,
    )
    return sorted(chosen)
