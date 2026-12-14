"""The task-agnostic description of what a sample asks about.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

This type is the seam between the two halves of the harness.  Everything that
describes an interface -- ``structure/``, ``records``, ``serialize/``,
``controls/`` -- consumes a :class:`QuerySpec` and knows nothing about what is
being predicted.  Everything that defines a prediction target lives in
``tasks/`` and produces one.

A query names a complex, a residue position in it, and optionally a
substitution at that position.  ``substitution`` is ``None`` for tasks that ask
about a position rather than about a mutation -- hotspot identification on
unmutated structures, or a design-decision gate -- and the fields that depend
on a substitution become null in the serialized record rather than being
fabricated.
"""

from __future__ import annotations

from dataclasses import dataclass

from .constants import AA3_TO_AA1

__all__ = ["QuerySpec", "Substitution"]


@dataclass(frozen=True)
class Substitution:
    """A single-residue substitution at the query position."""

    wt_aa: str
    mut_aa: str

    def __post_init__(self) -> None:
        for value in (self.wt_aa, self.mut_aa):
            if value not in set(AA3_TO_AA1.values()):
                raise ValueError(f"not a standard one-letter residue code: {value!r}")

    @property
    def label(self) -> str:
        return f"{self.wt_aa}{self.mut_aa}"


@dataclass(frozen=True)
class QuerySpec:
    """What one sample asks about, with no reference to any target.

    Attributes:
        sample_id: stable identifier, used to join prompts to targets.
        complex_id: the dataset's complex identifier, e.g. ``1CSE_E_I``.
        pdb_id: structure file stem.
        group1_chains: chain ids of the first binding partner.
        group2_chains: chain ids of the second binding partner.
        chain: chain of the query position.
        resnum: residue number of the query position, in ``numbering``.
        numbering: which residue-numbering convention ``resnum`` uses.
        substitution: the substitution asked about, or None for a
            position-level question.
    """

    sample_id: str
    complex_id: str
    pdb_id: str
    group1_chains: str
    group2_chains: str
    chain: str
    resnum: str
    numbering: str
    substitution: Substitution | None = None

    @property
    def wt_aa(self) -> str | None:
        return None if self.substitution is None else self.substitution.wt_aa

    @property
    def mut_aa(self) -> str | None:
        return None if self.substitution is None else self.substitution.mut_aa

    def as_row(self) -> dict[str, str]:
        """Flat form for ``samples.tsv``; carries no target."""
        return {
            "sample_id": self.sample_id,
            "complex_id": self.complex_id,
            "pdb_id": self.pdb_id,
            "group1_chains": self.group1_chains,
            "group2_chains": self.group2_chains,
            "chain": self.chain,
            "resnum": self.resnum,
            "numbering": self.numbering,
            "wt_aa": self.wt_aa or "",
            "mut_aa": self.mut_aa or "",
        }

    @classmethod
    def from_row(cls, row: dict[str, str]) -> QuerySpec:
        """Rebuild from a ``samples.tsv`` row.

        Raises:
            KeyError: if a required column is absent.
        """
        wt, mut = row.get("wt_aa", "").strip(), row.get("mut_aa", "").strip()
        return cls(
            sample_id=row["sample_id"],
            complex_id=row["complex_id"],
            pdb_id=row["pdb_id"],
            group1_chains=row["group1_chains"],
            group2_chains=row["group2_chains"],
            chain=row["chain"],
            resnum=row["resnum"],
            numbering=row["numbering"],
            substitution=Substitution(wt, mut) if wt and mut else None,
        )
