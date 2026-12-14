"""On-demand detail, so the card can stay a summary.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The interface card is a summary.  Rather than pre-loading every detail into the
context and hoping the model finds the relevant part, detail is served when
asked for.  Three consequences, from ``docs/interface-card-spec.md``:

1. the context holds only what was asked for, so Lost in the Middle becomes a
   constraint that is handled rather than a defect;
2. *what* an agent asks for is itself behavioural data.  BioDesignBench finds
   the Spearman correlation between evaluation breadth and score is 0.68, and
   that across 836 observations no model ever discarded a candidate -- so how
   often an agent drills down, and into which dimensions, is directly
   measurable.  :attr:`DrillDown.call_log` records it;
3. it matches DrugPilot's parameterized memory pool, where the model sees short
   keys and the tool resolves the full structured value.

Every response reuses a declared block schema, so a drill-down response renders
through the same four serializers as everything else.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from .config import FeatureConfig
from .logging_utils import get_logger
from .records import _anchor_record  # noqa: PLC2701 - same package, one definition of the block
from .schema import CARD_CONTACT_FIELDS
from .structure.interface import ComplexFeatures

__all__ = ["DrillDown", "ZOOM_LEVELS", "DrillDownCall"]

logger = get_logger(__name__)

ZOOM_LEVELS: tuple[str, ...] = ("geometry", "dynamics")


@dataclass(frozen=True)
class DrillDownCall:
    """One request an agent made, for later analysis of its behaviour."""

    tool: str
    argument: str
    n_rows: int


@dataclass
class DrillDown:
    """Detail server for one complex.

    Attributes:
        features: the extracted interface, already computed.
        cfg: the feature configuration the card was built with.
        call_log: every request served, in order.
    """

    features: ComplexFeatures
    cfg: FeatureConfig
    call_log: list[DrillDownCall] = field(default_factory=list)

    def _resolve(self, residue: str) -> int:
        """Turn ``"A:171"`` into a residue index.

        Raises:
            ValueError: on a malformed reference or an unknown position.
        """
        if ":" not in residue:
            raise ValueError(f"residue reference must look like 'A:171', got {residue!r}")
        chain, _, resnum = residue.partition(":")
        # Accept "A:CYS171" as well as "A:171".
        digits = "".join(c for c in resnum if c.isdigit() or c == "-")
        for candidate in (resnum, digits):
            index = self.features.model.index.get((chain, candidate))
            if index is not None:
                return index
        raise ValueError(f"{residue!r} is not a position in {self.features.complex_id}")

    def zoom(self, residue: str, level: str = "geometry") -> dict[str, Any]:
        """Return the full detail for one residue at the requested level.

        Args:
            residue: ``"A:171"`` or ``"A:CYS171"``.
            level: one of :data:`ZOOM_LEVELS`.

        Returns:
            A record with ``anchors`` holding exactly one anchor and its
            neighbours, in the ``full_geometry`` block schema.

        Raises:
            ValueError: for an unknown residue or level.
            NotImplementedError: for ``level="dynamics"``, which needs
                trajectories this harness deliberately does not use.
        """
        if level not in ZOOM_LEVELS:
            raise ValueError(f"unknown zoom level {level!r}; expected one of {ZOOM_LEVELS}")
        if level == "dynamics":
            raise NotImplementedError(
                "dynamics zoom needs MD trajectories, which this harness does not use; "
                "the occupancy and interaction-persistence dimensions are out of scope here"
            )
        index = self._resolve(residue)
        anchor = _anchor_record(
            residue_index=index,
            anchor_id=1,
            selection_rank=0,
            is_query=True,
            features=self.features,
            cfg=self.cfg,
        )
        self.call_log.append(
            DrillDownCall(
                tool="zoom", argument=f"{residue}:{level}", n_rows=len(anchor["neighbors"])
            )
        )
        return {"anchors": [anchor]}

    def list_contacts(
        self, across_interface: bool | None = None, interaction: str | None = None
    ) -> dict[str, Any]:
        """Return the interface's contacts as a table.

        Args:
            across_interface: True for cross-interface contacts only, False for
                within-chain only, None for both.
            interaction: keep only this contact type, if given.

        Returns:
            A record with a ``contacts`` block in the interface-card schema.
        """
        rows: list[dict[str, Any]] = []
        for anchor_index in self.features.interface_order:
            own_side = self.features.side_of(anchor_index)
            anchor = self.features.model.residues[anchor_index]
            for neighbor in self.features.contact_index.neighbors_of(anchor_index, self.cfg):
                if neighbor.contact_type == "no_contact":
                    continue
                crosses = self.features.side_of(neighbor.residue_index) != own_side
                if across_interface is not None and crosses != across_interface:
                    continue
                if interaction is not None and neighbor.contact_type != interaction:
                    continue
                other = self.features.model.residues[neighbor.residue_index]
                rows.append(
                    {
                        "rank": 0,
                        "partner_site": f"{anchor.chain}:{anchor.resname}{anchor.resnum}"
                        f" - {other.chain}:{other.resname}{other.resnum}",
                        "interaction": neighbor.contact_type,
                        "interaction_after_mutation": None,
                        "distance_a": round(float(neighbor.min_heavy_distance), 2),
                        "n_atom_contacts": int(neighbor.n_atom_contacts),
                        "across_interface": crosses,
                        "status": "present",
                        "note": None,
                    }
                )
        # Each pair is reached from both of its residues when both are anchors.
        seen: set[tuple[str, str]] = set()
        unique: list[dict[str, Any]] = []
        for row in sorted(rows, key=lambda r: (r["distance_a"], r["partner_site"])):
            key = tuple(sorted(row["partner_site"].split(" - ")))
            if key in seen:
                continue
            seen.add(key)
            row["rank"] = len(unique) + 1
            unique.append(row)
        for row in unique:
            if set(row) != set(CARD_CONTACT_FIELDS):
                raise KeyError(
                    f"contact row drifted from schema: {set(row) ^ set(CARD_CONTACT_FIELDS)}"
                )
        self.call_log.append(
            DrillDownCall(
                tool="list_contacts",
                argument=f"across={across_interface},interaction={interaction}",
                n_rows=len(unique),
            )
        )
        logger.debug("list_contacts returned %d unique contacts", len(unique))
        return {"contacts": unique}
