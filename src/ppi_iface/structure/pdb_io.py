"""Minimal fixed-column PDB reader for the bundled SKEMPI structures.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Only ``ATOM`` records for the twenty standard amino acids are retained.  The
reader is deliberately narrow: the files are untrusted input, so nothing is
evaluated and every malformed line is counted rather than interpreted.

The bundled structures use SKEMPI's *cleaned* sequential residue numbering,
which is the numbering ``Mutation(s)_cleaned`` refers to.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..constants import AA3_TO_AA1, METAL_RESNAMES, STANDARD_AA3
from ..logging_utils import get_logger

__all__ = ["MetalSite", "Residue", "StructureModel", "read_pdb"]

logger = get_logger(__name__)

_ACCEPTED_ALTLOC = frozenset({" ", "A", "1"})


@dataclass(frozen=True)
class Residue:
    """One amino-acid residue with its heavy atoms."""

    chain: str
    resnum: str
    resname: str
    atom_names: tuple[str, ...]
    coords: np.ndarray  # shape (n_atoms, 3), float64
    radii: np.ndarray  # shape (n_atoms,), float64

    @property
    def aa1(self) -> str:
        return AA3_TO_AA1[self.resname]

    @property
    def key(self) -> tuple[str, str]:
        return (self.chain, self.resnum)

    def atom(self, name: str) -> np.ndarray | None:
        """Return the coordinate of a named atom, or None when absent."""
        try:
            return self.coords[self.atom_names.index(name)]
        except ValueError:
            return None


@dataclass(frozen=True)
class MetalSite:
    """A monatomic metal ion read from a HETATM record.

    Metal ions are cofactors, not residues: they are excluded from SASA and
    never appear as neighbours.  They are read only so that two residues
    completing the same coordination shell can be recognised as interacting,
    which a mutation at either position disrupts.
    """

    element: str
    chain: str
    resnum: str
    coord: np.ndarray


@dataclass(frozen=True)
class StructureModel:
    """All standard-amino-acid residues of one structure file."""

    pdb_id: str
    residues: tuple[Residue, ...]
    index: dict[tuple[str, str], int]
    chain_sequences: dict[str, str]
    chain_positions: tuple[int, ...]
    n_skipped_lines: int
    metals: tuple[MetalSite, ...] = ()
    # Disulfide pairs declared by SSBOND records, as ((chain, resnum), ...).
    # Empty for the SKEMPI bundle, whose cleaning stripped them, so every
    # disulfide there is inferred from distance and reported as such.
    ssbonds: frozenset[tuple[tuple[str, str], tuple[str, str]]] = frozenset()

    def get(self, chain: str, resnum: str) -> Residue | None:
        position = self.index.get((chain, resnum))
        return None if position is None else self.residues[position]

    def subset(self, chains: str) -> StructureModel:
        """Return a reindexed model holding only ``chains``.

        The pilot analyses exactly the two chain groups SKEMPI's complex
        identifier names, so chains present in the file but outside that
        definition must not occlude surface or appear as neighbours.
        """
        kept = [res for res in self.residues if res.chain in set(chains)]
        if not kept:
            raise ValueError(f"{self.pdb_id}: no residues for chains {chains!r}")
        positions: dict[str, int] = {}
        chain_positions: list[int] = []
        sequences: dict[str, list[str]] = {}
        for res in kept:
            chain_positions.append(positions.get(res.chain, 0))
            positions[res.chain] = chain_positions[-1] + 1
            sequences.setdefault(res.chain, []).append(res.aa1)
        wanted = set(chains)
        return StructureModel(
            pdb_id=self.pdb_id,
            residues=tuple(kept),
            index={res.key: i for i, res in enumerate(kept)},
            chain_sequences={c: "".join(s) for c, s in sequences.items()},
            chain_positions=tuple(chain_positions),
            n_skipped_lines=self.n_skipped_lines,
            metals=tuple(m for m in self.metals if m.chain in wanted or not m.chain.strip()),
            ssbonds=frozenset(
                pair for pair in self.ssbonds if all(key[0] in wanted for key in pair)
            ),
        )

    def sequence_offset(self, i: int, j: int) -> int | None:
        """Residue separation along the chain, or None for a different chain.

        Uses parse order within a chain rather than residue numbers, so the
        value is well defined even where numbering has gaps or insertion codes.
        """
        if self.residues[i].chain != self.residues[j].chain:
            return None
        return self.chain_positions[j] - self.chain_positions[i]


# Bondi / Tsai heavy-atom van der Waals radii, matching Biopython's table.
_RADII: dict[str, float] = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "SE": 1.90, "P": 1.80}
_DEFAULT_RADIUS: float = 1.80


def _element_of(line: str, atom_name: str) -> str:
    element = line[76:78].strip().upper()
    if element:
        return element
    return atom_name.lstrip("0123456789")[:1].upper()


def read_pdb(path: Path) -> StructureModel:
    """Parse one PDB file into a :class:`StructureModel`.

    Raises:
        FileNotFoundError: if the file does not exist.
        ValueError: if the file contains no standard amino-acid residue.
    """
    if not path.is_file():
        raise FileNotFoundError(f"structure file not found: {path}")

    order: list[tuple[str, str]] = []
    buckets: dict[tuple[str, str], tuple[str, list[str], list[list[float]], list[float]]] = {}
    metals: list[MetalSite] = []
    ssbonds: set[tuple[tuple[str, str], tuple[str, str]]] = set()
    skipped = 0

    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("SSBOND"):
                pair = _parse_ssbond(line)
                if pair is not None:
                    ssbonds.add(pair)
                continue
            if line.startswith("HETATM"):
                site = _parse_metal(line)
                if site is not None:
                    metals.append(site)
                continue
            if not line.startswith("ATOM"):
                continue
            resname = line[17:20].strip().upper()
            if resname not in STANDARD_AA3:
                skipped += 1
                continue
            if line[16] not in _ACCEPTED_ALTLOC:
                continue
            atom_name = line[12:16].strip()
            element = _element_of(line, atom_name)
            if element in {"H", "D"}:
                continue
            try:
                xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            except ValueError:
                skipped += 1
                continue
            key = (line[21], line[22:27].strip())
            if key not in buckets:
                buckets[key] = (resname, [], [], [])
                order.append(key)
            stored_resname, names, coords, radii = buckets[key]
            if stored_resname != resname or atom_name in names:
                continue  # microheterogeneity or duplicate altloc: keep the first
            names.append(atom_name)
            coords.append(xyz)
            radii.append(_RADII.get(element, _DEFAULT_RADIUS))

    if not order:
        raise ValueError(f"no standard amino-acid residues parsed from {path}")

    residues: list[Residue] = []
    index: dict[tuple[str, str], int] = {}
    sequences: dict[str, list[str]] = {}
    chain_positions: list[int] = []
    for key in order:
        resname, names, coords, radii = buckets[key]
        index[key] = len(residues)
        chain_positions.append(len(sequences.get(key[0], ())))
        residues.append(
            Residue(
                chain=key[0],
                resnum=key[1],
                resname=resname,
                atom_names=tuple(names),
                coords=np.asarray(coords, dtype=np.float64),
                radii=np.asarray(radii, dtype=np.float64),
            )
        )
        sequences.setdefault(key[0], []).append(AA3_TO_AA1[resname])

    if skipped:
        logger.debug("%s: skipped %d non-standard/malformed ATOM lines", path.name, skipped)

    return StructureModel(
        pdb_id=path.stem.upper(),
        residues=tuple(residues),
        index=index,
        chain_sequences={chain: "".join(seq) for chain, seq in sequences.items()},
        chain_positions=tuple(chain_positions),
        n_skipped_lines=skipped,
        metals=tuple(metals),
        ssbonds=frozenset(ssbonds),
    )


def _parse_metal(line: str) -> MetalSite | None:
    """Read a monatomic metal ion from a HETATM record, else None."""
    resname = line[17:20].strip().upper()
    if resname not in METAL_RESNAMES:
        return None
    try:
        coord = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64
        )
    except ValueError:
        return None
    return MetalSite(
        element=resname, chain=line[21], resnum=line[22:27].strip(), coord=coord
    )


def _parse_ssbond(line: str) -> tuple[tuple[str, str], tuple[str, str]] | None:
    """Read a disulfide declared by an SSBOND record, else None.

    Columns follow the PDB specification.  The SKEMPI bundle contains no
    SSBOND records at all, so this path is unexercised by that data; it exists
    so that a declared bond is preferred over an inferred one wherever the
    source provides it.
    """
    try:
        first = (line[15], line[17:22].strip())
        second = (line[29], line[31:36].strip())
    except IndexError:
        return None
    if not first[1] or not second[1]:
        return None
    return tuple(sorted([first, second]))  # type: ignore[return-value]
