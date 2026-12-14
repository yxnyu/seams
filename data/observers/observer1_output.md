Below are the ranked additions, the module, and the rejected ideas. The module ran on all 8 examples at their real substitution (0.02 s or less per call, 7 to 10 lines). I also ran a sweep of all 20 mutant types at every site: 160 calls, no errors, 1.4 s in total. Card lines average about 300 tokens. The worst case in the sweep was about 400 tokens, so slightly over your 350 limit.

Nothing here has been checked against measured ddG, since there were none to use. The ranking and cut-offs are physics-based guesses.

**What the structures showed that drove two of the additions**
- **Some side chains are probably modelled, not observed.** A few side chains have every atom at one round B-factor that differs from their backbone: the e04 site Ser and its cross-interface H-bond partner Asp U1605 are both at B=20.00. e07 has 10 residues with occupancy 0. The e04 site's main bond to the partner may therefore be a modelling artefact.
- **One structure (e08) has B-factors refined per residue group,** so per-atom B tells you nothing there. The code detects this and says so instead of reporting a false flexibility ratio.

## 1. Ranked additions

**1. Deleted atoms and the void they leave** (only shown when the mutant is shorter)
- **Definition:** Wild-type side-chain atoms further from the backbone than the mutant's longest side-chain position (Greek letter of the atom name, B=1 … H=6). It counts partner heavy atoms within 4.5 Å of those atoms, and the "orphan" partner atoms that end up more than 4.5 Å from every remaining atom of the site.
- **Why it matters:** Lost buried contacts and the cavity they leave are what an alanine-scan ddG mostly measures. Buried area alone cannot tell e03 (11 of 14 partner atoms orphaned) apart from e02 (10 of 38).
- **Example (e05 R→A):** `atoms deleted by ARG->ALA: CG,CD,NE,CZ,NH1,NH2; partner heavy atoms <4.5A of them: 17 (of 17 touching wt residue); 17 partner atoms lose ALL contact with the site (void at interface)`

**2. Specific bonds of the wild-type residue, each marked [LOST] or kept**
- **Definition:** H-bonds (donor/acceptor N/O ≤ 3.5 Å), salt bridges (Lys NZ / Arg NE, NH1, NH2 to Asp/Glu carboxylate O, ≤ 4.0 Å), cation-π (ring centre ≤ 6 Å) and ring stacking (centres ≤ 6.5 Å).
- **Split:** One line for bonds across the interface (up to 4 polar plus 2 aromatic), one for bonds to the site's own chain (up to 2).
- **Atom labels:** Each bond names the backbone (bb) or side-chain (sc) atom.
- **[LOST] rule:** The atom is deleted, the mutant has no donor/acceptor at that position, or the mutant is Pro and the bond uses the backbone NH. Backbone bonds otherwise survive.
- **Modelled-partner warning:** A partner side chain that looks modelled is flagged.
- **Why it matters:** Buried charged and polar bonds that are lost dominate large ddG values. Bonds through the backbone survive most substitutions, and the current card's "hydrogen_bond" label does not say which is which.
- **Example (e02):** `wt bonds ACROSS interface (...): H-bond O(bb)-GLY M1963 N 2.6A; H-bond N(bb)-SER M1965 OG 2.8A; H-bond O(bb)-SER M1965 N 3.0A; H-bond NH2(sc)-GLY M1984 O 3.1A [LOST]`

**3. Does the mutant side chain fit? (rotamer scan, 2 lines)**
- **Definition:** The mutant side chain is built with ideal geometry onto the wild-type backbone and CB, over a grid of side-chain angles (81 to 2187 rotamers). Everything else is held fixed.
- **Overlap:** max(0, 3.05 Å − d), or 2.6 Å when both atoms are N/O.
- **Line 1:** Number of clash-free rotamers (largest single overlap < 0.4 Å), plus the best rotamer's total overlap and its tightest atom pair.
- **Line 2:** Partner heavy atoms within 4.5 Å of the mutant side chain beyond CB, against the wild-type count, plus possible H-bonds of the mutant's N/O atoms (≤ 3.3 Å).
- **Why it matters:** This is the only feature covering substitutions that make the side chain bigger or different. It shows clashes (e07 A→K buried in a helix: 0 of 2187 rotamers fit) and contacts or H-bonds gained (e01 F→R: 19 partner atoms against 12, with new H-bonds to a partner backbone O).
- **Example (e07):** `mutant LYS modelled on fixed wt structure (2187 rotamers): 0 clash-free (max heavy-atom overlap <0.4A); best rotamer total overlap 1.1A; tightest CD..LEU M1095 CB 2.3A (own chain)`

**4. Charged groups nearby**
- **Definition:** Asp/Glu/Lys/Arg charged groups within 10 Å of a reference point. The point is the wild-type charged group, or the modelled mutant charged group, or else the side-chain centre.
- **Output:** Partner net charge with the nearest 4 groups listed, and own-chain net charge.
- **Why it matters:** It sets the sign and size of the electrostatic part of ddG when charge is added or removed.
- **Example (e05):** `charged D/E/K/R groups <10A of wt charged group: partner net -5 [GLU M2584(-1) 4.4A, GLU M2581(-1) 6.3A, ...]; own chain net -1 (1 groups)`

**5. Backbone context, with Pro and Gly checks**
- **Definition:** phi and psi with a region label, and a helix / strand / loop call from backbone H-bonds. "Helix interior" means the site's own NH is bonded to the O of residue i−3 or i−4.
- **Extra checks when the mutant is Pro:**
  - whether phi is in −100..−40
  - whether a backbone NH H-bond is lost
  - atoms within 3.0 Å of where the Pro ring CD would sit
  - flanking Pro residues
  - whether the site is inside a helix
- **Gly / wild-type Pro notes:** Gly at phi > 0, flexibility added by Gly, rigidity lost when wild-type Pro is removed.
- **Why it matters:** Pro and Gly substitutions mostly act through the backbone, which the current card does not show.
- **Example (e04):** `backbone: phi -96 psi 168 (beta region); loop; Pro needs phi -100..-40: ok; NH H-bond lost: none present; atoms <3.0A of Pro ring CD position: 0; flanking Pro already at i-1/i+1: 2`

**6. Polarity of the surroundings**
- **Definition:** Heavy atoms within 4.5 Å of the wild-type side chain (excluding residues i±1), counted as C/S against N/O, separately for partner and own chain.
- **Why it matters:** It indicates the cost of burying a charge or polar group in a non-polar pocket, or the reverse. For example, the e08 F→Y hydroxyl lands in a 13%-polar pocket with no H-bond partner.
- **Example (e08):** `heavy atoms <4.5A of wt side chain: partner 0 C/S + 0 N/O; own chain 13 C/S + 2 N/O (polar 13%)`

**7. Neighbours that hold up the interface (second shell)**
- **Definition:** Own-chain residues (excluding i±1) within 4.5 Å of the site's side chain that themselves touch the partner, with their partner-atom counts.
- **Why it matters:** It explains how a site with no direct contact (the "support" sites e07 and e08) can still affect binding.
- **Example (e07):** `own-chain neighbours of the site that also touch the partner (partner atoms <4.5A): PHE M1099 (7), GLY M780 (4), LEU M1095 (1), GLU M781 (1)`

**8. Position in the interface and how reliable the site is**
- **Position:** The site's side-chain centre is projected onto the plane of the interface atoms (heavy atoms within 5 Å across). The distance from the centre is given as a fraction of the interface radius (90th percentile).
- **Reliability:** Side-chain B-factor against the interface median, a "B-factors refined per residue group" notice where that applies, and a warning when the site side chain looks modelled (occupancy 0, or one shared B unlike its backbone).
- **Why it matters:** Central, rigid sites tend to be hot spots, while flexible rim sites matter less. Contacts made by modelled side chains are uncertain.
- **Example (e04):** `distance from interface centre: 0.14 of interface radius (0=centre, 1=edge; radius 15A) | site side-chain B-factor 20 vs interface median 15 (x1.3); WARNING site side chain looks modelled, not observed (all side-chain B=20)`

## 2. Module

```python
"""Extra interface-card lines for ddG_bind prediction (numpy + scipy only).
extra_lines(pdb_path, chain, resnum, wt3, mut1) -> list[str]"""
import numpy as np
from scipy.spatial import cKDTree

THREE = dict(A='ALA', R='ARG', N='ASN', D='ASP', C='CYS', Q='GLN', E='GLU', G='GLY', H='HIS', I='ILE',
             L='LEU', K='LYS', M='MET', F='PHE', P='PRO', S='SER', T='THR', W='TRP', Y='TYR', V='VAL')
GREEK = {'B': 1, 'G': 2, 'D': 3, 'E': 4, 'Z': 5, 'H': 6}
BB = ('N', 'CA', 'C', 'O', 'OXT')
# side-chain build topology: (atom, ref1, ref2, ref3, bond A, angle deg, chi index or None, torsion offset)
TOPO = {
 'SER': [('OG', 'N', 'CA', 'CB', 1.42, 111.0, 0, 0)],
 'CYS': [('SG', 'N', 'CA', 'CB', 1.81, 114.0, 0, 0)],
 'THR': [('OG1', 'N', 'CA', 'CB', 1.43, 109.5, 0, 0), ('CG2', 'N', 'CA', 'CB', 1.53, 111.0, 0, -120)],
 'VAL': [('CG1', 'N', 'CA', 'CB', 1.53, 110.5, 0, 0), ('CG2', 'N', 'CA', 'CB', 1.53, 110.5, 0, 120)],
 'ILE': [('CG1', 'N', 'CA', 'CB', 1.53, 110.4, 0, 0), ('CG2', 'N', 'CA', 'CB', 1.53, 110.5, 0, -120),
         ('CD1', 'CA', 'CB', 'CG1', 1.53, 113.8, 1, 0)],
 'LEU': [('CG', 'N', 'CA', 'CB', 1.53, 116.3, 0, 0), ('CD1', 'CA', 'CB', 'CG', 1.53, 110.5, 1, 0),
         ('CD2', 'CA', 'CB', 'CG', 1.53, 110.5, 1, 120)],
 'MET': [('CG', 'N', 'CA', 'CB', 1.52, 114.0, 0, 0), ('SD', 'CA', 'CB', 'CG', 1.81, 112.7, 1, 0),
         ('CE', 'CB', 'CG', 'SD', 1.79, 100.5, 2, 0)],
 'PHE': [('CG', 'N', 'CA', 'CB', 1.50, 113.8, 0, 0), ('CD1', 'CA', 'CB', 'CG', 1.39, 120.7, 1, 0),
         ('CD2', 'CA', 'CB', 'CG', 1.39, 120.7, 1, 180), ('CE1', 'CB', 'CG', 'CD1', 1.39, 120.0, None, 180),
         ('CE2', 'CB', 'CG', 'CD2', 1.39, 120.0, None, 180), ('CZ', 'CG', 'CD1', 'CE1', 1.39, 120.0, None, 0)],
 'TYR': [('CG', 'N', 'CA', 'CB', 1.51, 113.8, 0, 0), ('CD1', 'CA', 'CB', 'CG', 1.39, 120.8, 1, 0),
         ('CD2', 'CA', 'CB', 'CG', 1.39, 120.8, 1, 180), ('CE1', 'CB', 'CG', 'CD1', 1.39, 121.2, None, 180),
         ('CE2', 'CB', 'CG', 'CD2', 1.39, 121.2, None, 180), ('CZ', 'CG', 'CD1', 'CE1', 1.38, 119.6, None, 0),
         ('OH', 'CD1', 'CE1', 'CZ', 1.38, 119.9, None, 180)],
 'TRP': [('CG', 'N', 'CA', 'CB', 1.50, 114.1, 0, 0), ('CD1', 'CA', 'CB', 'CG', 1.37, 127.1, 1, 0),
         ('CD2', 'CA', 'CB', 'CG', 1.43, 126.6, 1, 180), ('NE1', 'CB', 'CG', 'CD1', 1.38, 110.1, None, 180),
         ('CE2', 'CB', 'CG', 'CD2', 1.41, 107.3, None, 180), ('CE3', 'CB', 'CG', 'CD2', 1.40, 133.9, None, 0),
         ('CZ2', 'CG', 'CD2', 'CE2', 1.40, 122.3, None, 180), ('CZ3', 'CG', 'CD2', 'CE3', 1.39, 118.7, None, 180),
         ('CH2', 'CD2', 'CE2', 'CZ2', 1.37, 117.5, None, 0)],
 'HIS': [('CG', 'N', 'CA', 'CB', 1.50, 113.7, 0, 0), ('ND1', 'CA', 'CB', 'CG', 1.38, 122.7, 1, 0),
         ('CD2', 'CA', 'CB', 'CG', 1.36, 131.0, 1, 180), ('CE1', 'CB', 'CG', 'ND1', 1.32, 109.0, None, 180),
         ('NE2', 'CB', 'CG', 'CD2', 1.37, 107.0, None, 180)],
 'ASP': [('CG', 'N', 'CA', 'CB', 1.52, 113.0, 0, 0), ('OD1', 'CA', 'CB', 'CG', 1.25, 119.2, 1, 0),
         ('OD2', 'CA', 'CB', 'CG', 1.25, 118.2, 1, 180)],
 'ASN': [('CG', 'N', 'CA', 'CB', 1.52, 112.6, 0, 0), ('OD1', 'CA', 'CB', 'CG', 1.23, 120.8, 1, 0),
         ('ND2', 'CA', 'CB', 'CG', 1.33, 116.4, 1, 180)],
 'GLU': [('CG', 'N', 'CA', 'CB', 1.52, 114.0, 0, 0), ('CD', 'CA', 'CB', 'CG', 1.52, 113.0, 1, 0),
         ('OE1', 'CB', 'CG', 'CD', 1.25, 119.0, 2, 0), ('OE2', 'CB', 'CG', 'CD', 1.25, 118.0, 2, 180)],
 'GLN': [('CG', 'N', 'CA', 'CB', 1.52, 114.0, 0, 0), ('CD', 'CA', 'CB', 'CG', 1.52, 112.6, 1, 0),
         ('OE1', 'CB', 'CG', 'CD', 1.23, 120.8, 2, 0), ('NE2', 'CB', 'CG', 'CD', 1.33, 116.4, 2, 180)],
 'LYS': [('CG', 'N', 'CA', 'CB', 1.52, 114.0, 0, 0), ('CD', 'CA', 'CB', 'CG', 1.52, 111.5, 1, 0),
         ('CE', 'CB', 'CG', 'CD', 1.52, 111.5, 2, 0), ('NZ', 'CG', 'CD', 'CE', 1.49, 111.7, 3, 0)],
 'ARG': [('CG', 'N', 'CA', 'CB', 1.52, 114.0, 0, 0), ('CD', 'CA', 'CB', 'CG', 1.52, 111.5, 1, 0),
         ('NE', 'CB', 'CG', 'CD', 1.46, 112.0, 2, 0), ('CZ', 'CG', 'CD', 'NE', 1.33, 124.5, 3, 0),
         ('NH1', 'CD', 'NE', 'CZ', 1.33, 120.0, None, 0), ('NH2', 'CD', 'NE', 'CZ', 1.33, 120.0, None, 180)],
}
def _g(c, d=(0,)):
    return [x + e for x in c for e in d]
_S3, _F15, _F20 = [-60, 60, 180], (-15, 0, 15), (-20, 0, 20)
CHIS = {
 'SER': [_g(_S3, _F20)], 'CYS': [_g(_S3, _F20)], 'THR': [_g(_S3, _F20)], 'VAL': [_g(_S3, _F20)],
 'ILE': [_g(_S3, _F15)] * 2, 'LEU': [_g(_S3, _F15)] * 2, 'MET': [_g(_S3, _F15)] * 3,
 'PHE': [_g(_S3, _F15), list(range(-90, 90, 15))], 'TYR': [_g(_S3, _F15), list(range(-90, 90, 15))],
 'TRP': [_g(_S3, _F15), list(range(-180, 180, 20))], 'HIS': [_g(_S3, _F15), list(range(-180, 180, 20))],
 'ASP': [_g(_S3, _F15), list(range(-90, 90, 15))], 'ASN': [_g(_S3, _F15), list(range(-180, 180, 20))],
 'GLU': [_g(_S3, _F15)] * 2 + [list(range(-90, 90, 20))],
 'GLN': [_g(_S3, _F15)] * 2 + [list(range(-180, 180, 30))],
 'LYS': [_g(_S3, _F15)] * 2 + [_S3, _g(_S3, _F20)],
 'ARG': [_g(_S3, _F15)] * 2 + [_S3, [-170, -90, -75, 75, 90, 170]],
}
SC_ATOMS = {r: ['CB'] + [t[0] for t in v] for r, v in TOPO.items()}
SC_ATOMS.update({'GLY': [], 'ALA': ['CB'], 'PRO': ['CB', 'CG', 'CD']})
DONOR = {('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2'), ('LYS', 'NZ'), ('ASN', 'ND2'), ('GLN', 'NE2'),
         ('HIS', 'ND1'), ('HIS', 'NE2'), ('SER', 'OG'), ('THR', 'OG1'), ('TYR', 'OH'), ('TRP', 'NE1')}
ACCEPT = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2'), ('ASN', 'OD1'), ('GLN', 'OE1'),
          ('HIS', 'ND1'), ('HIS', 'NE2'), ('SER', 'OG'), ('THR', 'OG1'), ('TYR', 'OH')}
POS = {('LYS', 'NZ'), ('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2')}
NEG = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2')}
CHG = {'ASP': (('OD1', 'OD2'), -1), 'GLU': (('OE1', 'OE2'), -1), 'LYS': (('NZ',), 1), 'ARG': (('NH1', 'NH2', 'NE'), 1)}
RINGS = {'PHE': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'), 'TYR': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'),
         'TRP': ('CD2', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2'), 'HIS': ('CG', 'ND1', 'CD2', 'CE1', 'NE2')}


def _depth(name):
    return GREEK.get(name[1], 9) if len(name) > 1 else 9
def _don(res, at):
    return (at == 'N' and res != 'PRO') or (res, at) in DONOR
def _acc(res, at):
    return at in ('O', 'OXT') or (res, at) in ACCEPT
def _pol(at):
    return at[0] in 'NO'


class _S:
    pass


def _load(path):
    rows = []
    with open(path) as f:
        for l in f:
            if not l.startswith(('ATOM', 'HETATM')) or l[16] not in ' A1':
                continue
            name = l[12:16].strip()
            el = l[76:78].strip()
            if el in ('H', 'D') or (not el and name[0] == 'H'):
                continue
            try:
                occ, b = float(l[54:60]), float(l[60:66])
            except ValueError:
                occ, b = 1.0, 0.0
            rows.append((l[21], int(l[22:26]), l[26], l[17:20].strip(), name,
                         float(l[30:38]), float(l[38:46]), float(l[46:54]), occ, b))
    s = _S()
    s.chain = np.array([r[0] for r in rows]); s.resn = np.array([r[1] for r in rows])
    s.rname = np.array([r[3] for r in rows]); s.name = np.array([r[4] for r in rows])
    s.xyz = np.array([r[5:8] for r in rows], float)
    s.occ = np.array([r[8] for r in rows]); s.b = np.array([r[9] for r in rows])
    keys = {}
    s.rid = np.array([keys.setdefault((r[0], r[1], r[2]), len(keys)) for r in rows])
    s.tree = cKDTree(s.xyz)
    s.res = {}
    for i, r in enumerate(s.rid):
        s.res.setdefault(int(r), {})[s.name[i]] = i
    return s


def _lab(s, i):
    return '%s %s%d' % (s.rname[i], s.chain[i], s.resn[i])


def _place(a, b, c, bond, ang, tor):
    ang = np.radians(ang); tor = np.radians(tor)
    bc = c - b; bc = bc / np.linalg.norm(bc, axis=-1, keepdims=True)
    n = np.cross(b - a, bc); n = n / np.linalg.norm(n, axis=-1, keepdims=True)
    m = np.cross(n, bc)
    return (c + (-bond * np.cos(ang))[..., None] * bc + (bond * np.sin(ang) * np.cos(tor))[..., None] * m
            + (bond * np.sin(ang) * np.sin(tor))[..., None] * n)


def _dih(p0, p1, p2, p3):
    b0 = p0 - p1; b1 = p2 - p1; b1 = b1 / np.linalg.norm(b1); b2 = p3 - p2
    v = b0 - np.dot(b0, b1) * b1; w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def _rotamers(mut3, N, CA, CB):
    chis = CHIS[mut3]
    grid = np.array(np.meshgrid(*chis, indexing='ij'), float).reshape(len(chis), -1).T
    R = len(grid)
    pos = {'N': np.repeat(N[None], R, 0), 'CA': np.repeat(CA[None], R, 0), 'CB': np.repeat(CB[None], R, 0)}
    names = []
    for at, p1, p2, p3, bond, ang, ci, off in TOPO[mut3]:
        tor = (grid[:, ci] if ci is not None else np.zeros(R)) + off
        pos[at] = _place(pos[p1], pos[p2], pos[p3], np.full(R, bond), np.full(R, ang), tor)
        names.append(at)
    return names, np.stack([pos[n] for n in names], 1)


def _modelled(s, atoms, grouped):
    """side chain looks built rather than observed: occupancy 0, or one shared B unlike the backbone"""
    sc = [i for i in atoms if s.name[i] not in BB]
    bb = [i for i in atoms if s.name[i] in BB]
    if any(s.occ[i] == 0 for i in atoms):
        return 'occupancy 0'
    if not grouped and len(sc) >= 2 and len(set(s.b[sc])) == 1 and bb and abs(s.b[bb].mean() - s.b[sc[0]]) > 1:
        return 'all side-chain B=%.0f' % s.b[sc[0]]
    return None


def extra_lines(pdb_path, chain, resnum, wt3, mut1):
    s = _load(pdb_path)
    wt3 = wt3.upper(); mut3 = THREE[mut1.upper()]
    sel = np.where((s.chain == chain) & (s.resn == resnum))[0]
    if len(sel) == 0:
        return ['extra features: site %s%d not found in structure' % (chain, resnum)]
    rid = int(s.rid[sel[0]])
    sel = [int(i) for i in sel if s.rid[i] == rid]
    nm = s.res[rid]
    other = s.chain != chain
    out = []
    ngrp = nsc = 0
    for at in s.res.values():
        scb = [s.b[i] for n_, i in at.items() if n_ not in BB]
        if len(scb) >= 2:
            nsc += 1; ngrp += len(set(scb)) == 1
    grouped = nsc > 0 and ngrp > 0.5 * nsc          # B refined per residue group

    def near(idx, cut, mask=None):
        if len(idx) == 0:
            return set()
        hits = s.tree.query_ball_point(s.xyz[list(idx)], cut)
        return {j for h in hits for j in h if s.rid[j] != rid and (mask is None or mask[j])}

    sc = [i for i in sel if s.name[i] not in BB]
    mut_names = SC_ATOMS.get(mut3, [])
    cut_depth = max([_depth(a) for a in mut_names] + [0])
    lost = [i for i in sc if _depth(s.name[i]) > cut_depth]
    lost_set = set(lost)
    retained = [i for i in sel if i not in lost_set]

    # 1. deleted atoms and the partner contacts that go with them
    if lost:
        pc_all = near(sel, 4.5, other); pc_lost = near(lost, 4.5, other)
        orphan = pc_lost - near(retained, 4.5, other)
        out.append('atoms deleted by %s->%s: %s; partner heavy atoms <4.5A of them: %d (of %d touching wt residue); '
                   '%d partner atoms lose ALL contact with the site (void at interface)'
                   % (wt3, mut3, ','.join(s.name[i] for i in lost), len(pc_lost), len(pc_all), len(orphan)))

    # 2. polar / aromatic bonds of the wt residue
    found = {}
    for i in sel:
        a = s.name[i]
        dn, ac = _don(wt3, a), _acc(wt3, a)
        if not (dn or ac):
            continue
        for j in s.tree.query_ball_point(s.xyz[i], 4.0):
            if s.rid[j] == rid or (a in BB and s.name[j] in BB and abs(s.rid[j] - rid) <= 1 and not other[j]):
                continue
            rj, aj = s.rname[j], s.name[j]
            d = float(np.linalg.norm(s.xyz[i] - s.xyz[j]))
            if ((wt3, a) in POS and (rj, aj) in NEG) or ((wt3, a) in NEG and (rj, aj) in POS):
                kind = 'salt bridge'
            elif d <= 3.5 and ((dn and _acc(rj, aj)) or (ac and _don(rj, aj))):
                kind = 'H-bond'
            else:
                continue
            key = (int(s.rid[j]), a)
            if key not in found or d < found[key][2]:
                found[key] = (a, j, d, kind)

    def lost_tag(a):
        if a == 'N':
            return ' [LOST: Pro has no NH]' if mut3 == 'PRO' else ''
        if a in BB:
            return ''
        if nm.get(a) in lost_set or a not in mut_names or ((mut3, a) not in DONOR and (mut3, a) not in ACCEPT):
            return ' [LOST]'
        return ''

    def fmt(t, cross):
        a, j, d, k = t
        txt = '%s %s(%s)-%s %s %.1fA%s' % (k, a, 'bb' if a in BB else 'sc', _lab(s, j), s.name[j], d, lost_tag(a))
        if cross and s.name[j] not in BB:
            f = _modelled(s, list(s.res[int(s.rid[j])].values()), grouped)
            if f:
                txt += ' (that side chain looks modelled: %s)' % f
        return txt
    pol = sorted(found.values(), key=lambda t: t[2])
    cross = [fmt(t, True) for t in pol if other[t[1]]]
    own = [fmt(t, False) for t in pol if not other[t[1]]]

    def ring_center(r):
        at = s.res[r]; rn = s.rname[next(iter(at.values()))]
        if rn in RINGS and all(x in at for x in RINGS[rn]):
            return s.xyz[[at[x] for x in RINGS[rn]]].mean(0)
        return None
    arom = []
    if wt3 in RINGS:
        c0 = ring_center(rid)
        if c0 is not None:
            for r in sorted({int(s.rid[j]) for j in s.tree.query_ball_point(c0, 7.0) if other[j]}):
                at = s.res[r]; i0 = next(iter(at.values())); rn = s.rname[i0]
                q = at.get('NZ') if rn == 'LYS' else at.get('CZ') if rn == 'ARG' else None
                if q is not None and np.linalg.norm(s.xyz[q] - c0) <= 6.0:
                    arom.append('cation-pi ring-%s %.1fA%s' % (_lab(s, q), np.linalg.norm(s.xyz[q] - c0),
                                                              '' if mut3 in RINGS else ' [LOST]'))
                c1 = ring_center(r)
                if c1 is not None and np.linalg.norm(c1 - c0) <= 6.5:
                    arom.append('ring stack with %s %.1fA%s' % (_lab(s, i0), np.linalg.norm(c1 - c0),
                                                               '' if mut3 in RINGS else ' [LOST]'))
    if wt3 in ('LYS', 'ARG'):
        q = nm.get('NZ' if wt3 == 'LYS' else 'CZ')
        if q is not None:
            for r in sorted({int(s.rid[j]) for j in s.tree.query_ball_point(s.xyz[q], 7.0) if other[j]}):
                c1 = ring_center(r)
                if c1 is not None and np.linalg.norm(c1 - s.xyz[q]) <= 6.0:
                    arom.append('cation-pi %s-ring %s %.1fA%s' % (s.name[q], _lab(s, next(iter(s.res[r].values()))),
                                np.linalg.norm(c1 - s.xyz[q]), '' if mut3 in ('LYS', 'ARG') else ' [LOST]'))
    items = cross[:4] + arom[:2]
    out.append('wt bonds ACROSS interface (H-bond<=3.5A, salt bridge<=4A, cation-pi<=6A, ring stack<=6.5A; '
               'bb/sc=backbone/side-chain atom): ' + ('; '.join(items) if items else 'none'))
    out.append('wt polar bonds to own chain: ' + ('; '.join(own[:2]) if own else 'none')
               + (' (+%d more)' % (len(own) - 2) if len(own) > 2 else ''))

    # 3. mutant side chain built on the fixed wt structure
    N, CA, C = (s.xyz[nm[x]] if x in nm else None for x in ('N', 'CA', 'C'))
    best_tip = None
    if mut3 in TOPO and N is not None and CA is not None and C is not None:
        CB = s.xyz[nm['CB']] if 'CB' in nm else _place(C, N, CA, np.array(1.53), np.array(110.6), np.array(-122.9))
        names, X = _rotamers(mut3, N, CA, CB)
        R, n = X.shape[:2]
        env = np.array(sorted(j for j in s.tree.query_ball_point(CB, 14.0)
                              if s.rid[j] != rid and not (s.rid[j] == rid - 1 and s.name[j] == 'C')
                              and not (s.rid[j] == rid + 1 and s.name[j] == 'N')))
        d, k = cKDTree(s.xyz[env]).query(X.reshape(-1, 3), k=24, distance_upper_bound=4.5)
        d = d.reshape(R, n, -1); k = k.reshape(R, n, -1)
        ok = np.isfinite(d); kk = np.where(ok, k, 0)
        envpol = np.array([_pol(x) for x in s.name[env]]); mpol = np.array([_pol(x) for x in names])
        hbp = ok & mpol[None, :, None] & envpol[kk]
        ov = np.where(ok, np.clip(np.where(hbp, 2.6, 3.05) - d, 0, None), 0)
        score = ov.sum((1, 2)); hb = (hbp & (d <= 3.3)).sum((1, 2))
        b = int(np.argmin(score * 10 - 0.02 * ok.sum((1, 2)) - 0.3 * hb))
        clashfree = int((ov.max((1, 2)) < 0.4).sum())
        worst = ''
        if ov[b].max() >= 0.2:
            ai, ki = np.unravel_index(np.argmax(ov[b]), ov[b].shape)
            jj = env[k[b, ai, ki]]
            worst = '; tightest %s..%s %s %.1fA (%s)' % (names[ai], _lab(s, jj), s.name[jj], d[b, ai, ki],
                                                       'partner' if other[jj] else 'own chain')
        envo = other[env][kk]
        mp = {int(env[k[b, ai, ki]]) for ai in range(n) if names[ai] != 'CB'
              for ki in range(k.shape[2]) if ok[b, ai, ki] and envo[b, ai, ki]}
        wp = near([i for i in sc if s.name[i] != 'CB'], 4.5, other)
        hbl = sorted({'%s..%s %s%s' % (names[ai], _lab(s, env[k[b, ai, ki]]), s.name[env[k[b, ai, ki]]],
                                       '*' if other[env[k[b, ai, ki]]] else '')
                      for ai in range(n) for ki in range(k.shape[2]) if hbp[b, ai, ki] and d[b, ai, ki] <= 3.3},
                     key=lambda x: not x.endswith('*'))
        out.append('mutant %s modelled on fixed wt structure (%d rotamers): %d clash-free (max heavy-atom overlap '
                   '<0.4A); best rotamer total overlap %.1fA%s' % (mut3, R, clashfree, score[b], worst))
        line = ('best mutant rotamer: side chain beyond CB touches %d partner heavy atoms (<4.5A) vs %d for wt side chain'
                % (len(mp), len(wp)))
        if mpol.any():
            line += '; its N/O can H-bond (<=3.3A, *=partner): ' + (', '.join(hbl[:3]) if hbl else 'none')
        out.append(line)
        cg = {'LYS': ['NZ'], 'ARG': ['NH1', 'NH2', 'NE'], 'ASP': ['OD1', 'OD2'], 'GLU': ['OE1', 'OE2']}.get(mut3)
        if cg:
            best_tip = X[b][[names.index(x) for x in cg]].mean(0)

    # 4. backbone context
    prev = s.res.get(rid - 1, {}); nxt = s.res.get(rid + 1, {})
    phi = psi = None
    if N is not None and 'C' in prev and np.linalg.norm(s.xyz[prev['C']] - N) < 2.0:
        phi = _dih(s.xyz[prev['C']], N, CA, C)
    if C is not None and 'N' in nxt and np.linalg.norm(s.xyz[nxt['N']] - C) < 2.0:
        psi = _dih(N, CA, C, s.xyz[nxt['N']])
    if phi is None or psi is None:
        reg = 'undetermined'
    elif phi > 0:
        reg = 'left-handed, phi>0 (easy only for Gly)'
    elif -160 < phi < -20 and -120 < psi < 50:
        reg = 'alpha region'
    elif phi < -45 and (psi > 90 or psi < -150):
        reg = 'beta region'
    else:
        reg = 'other'
    def hb_on(j_o, j_n):
        o = s.res.get(j_o, {}).get('O'); nn = s.res.get(j_n, {}).get('N')
        return (o is not None and nn is not None and s.chain[o] == chain and s.chain[nn] == chain
                and np.linalg.norm(s.xyz[o] - s.xyz[nn]) <= 3.5)
    hcount = sum(hb_on(j, j + 4) for j in range(rid - 4, rid + 1))
    interior = hb_on(rid - 4, rid) or hb_on(rid - 3, rid)
    ss = 'loop'
    if hcount >= 2:
        ss = 'helix' + (' interior (own NH bonded to i-3/i-4)' if interior else ' end')
    elif reg == 'beta region':
        far = [j for j in near([nm[x] for x in ('N', 'O') if x in nm], 3.5)
               if s.name[j] in ('N', 'O') and (other[j] or abs(s.rid[j] - rid) > 3)]
        if far:
            ss = 'strand (backbone paired with %s)' % ('PARTNER' if any(other[j] for j in far) else 'own chain')
    bl = 'backbone: phi %s psi %s (%s); %s' % ('%.0f' % phi if phi is not None else 'n/a',
                                              '%.0f' % psi if psi is not None else 'n/a', reg, ss)
    if mut3 == 'PRO':
        nh = [t for t in pol if t[0] == 'N']
        bl += '; Pro needs phi -100..-40: %s' % ('ok' if phi is not None and -100 <= phi <= -40 else 'VIOLATED')
        bl += '; NH H-bond lost: %s' % (('yes, to ' + ','.join(_lab(s, t[1]) for t in nh)) if nh else 'none present')
        if 'C' in prev and N is not None and CA is not None:
            u = (N - s.xyz[prev['C']]) / np.linalg.norm(N - s.xyz[prev['C']]) + (N - CA) / np.linalg.norm(N - CA)
            cd = N + 1.47 * u / np.linalg.norm(u)
            bad = [j for j in s.tree.query_ball_point(cd, 3.0) if s.rid[j] != rid
                   and not (s.rid[j] == rid - 1 and s.name[j] in ('C', 'CA', 'O'))]
            bl += '; atoms <3.0A of Pro ring CD position: %d' % len(bad)
        np_ = [x for x in (prev, nxt) if x and s.rname[next(iter(x.values()))] == 'PRO']
        if np_:
            bl += '; flanking Pro already at i-1/i+1: %d' % len(np_)
        if hcount >= 2 and interior:
            bl += '; Pro inside helix breaks it'
    if wt3 == 'GLY' and phi is not None and phi > 0:
        bl += '; wt Gly at phi>0: any side chain strains backbone'
    if mut3 == 'GLY' and wt3 != 'GLY':
        bl += '; Gly adds backbone flexibility'
    if wt3 == 'PRO':
        bl += '; wt Pro rigidity lost'
    out.append(bl)

    # 5. electrostatic surroundings
    if wt3 in CHG and any(x in nm for x in CHG[wt3][0]):
        P = s.xyz[[nm[x] for x in CHG[wt3][0] if x in nm]].mean(0); pdesc = 'wt charged group'
    elif best_tip is not None:
        P = best_tip; pdesc = 'modelled mutant charged group'
    elif sc:
        P = s.xyz[sc].mean(0); pdesc = 'wt side-chain centre'
    else:
        P = CA; pdesc = 'CA'
    grp, seen = [], set()
    for j in s.tree.query_ball_point(P, 10.0):
        r = int(s.rid[j])
        if r == rid or r in seen or s.rname[j] not in CHG:
            continue
        seen.add(r)
        at = s.res[r]; pts = [at[x] for x in CHG[s.rname[j]][0] if x in at]
        if pts:
            dd = min(float(np.linalg.norm(s.xyz[p] - P)) for p in pts)
            if dd <= 10.0:
                grp.append((dd, CHG[s.rname[j]][1], bool(other[pts[0]]), pts[0]))
    grp.sort()
    px = [g for g in grp if g[2]]; ox = [g for g in grp if not g[2]]
    out.append('charged D/E/K/R groups <10A of %s: partner net %+d [%s]; own chain net %+d (%d groups)'
               % (pdesc, sum(g[1] for g in px),
                  ', '.join('%s(%+d) %.1fA' % (_lab(s, g[3]), g[1], g[0]) for g in px[:4]) or 'none',
                  sum(g[1] for g in ox), len(ox)))

    # 6. chemical environment of the wt side chain
    core = sc if sc else [nm.get('CA', sel[0])]
    envset = {j for j in near(core, 4.5) if abs(s.rid[j] - rid) > 1 or other[j]}
    def cnt(mask):
        js = [j for j in envset if mask[j]]
        npl = sum(_pol(s.name[j]) for j in js)
        return len(js) - npl, npl
    pc, pp = cnt(other); oc, op = cnt(~other)
    out.append('heavy atoms <4.5A of wt side chain: partner %d C/S + %d N/O; own chain %d C/S + %d N/O (polar %.0f%%)'
               % (pc, pp, oc, op, 100.0 * (pp + op) / max(1, pc + pp + oc + op)))

    # 7. second-shell support
    sup = []
    for r in {int(s.rid[j]) for j in near(core, 4.5, ~other) if abs(s.rid[j] - rid) > 1}:
        ia = list(s.res[r].values())
        c_ = len({j for h in s.tree.query_ball_point(s.xyz[ia], 4.5) for j in h if other[j]})
        if c_:
            sup.append((c_, ia[0]))
    sup.sort(reverse=True)
    out.append('own-chain neighbours of the site that also touch the partner (partner atoms <4.5A): '
               + (', '.join('%s (%d)' % (_lab(s, i), c_) for c_, i in sup[:4]) if sup else 'none'))

    # 8. position in interface + flexibility / model reliability
    inP = np.where(other)[0]; inO = np.where(~other)[0]
    hitsP = {inP[j] for h in cKDTree(s.xyz[inP]).query_ball_point(s.xyz[inO], 5.0) for j in h}
    hitsO = {inO[j] for h in cKDTree(s.xyz[inO]).query_ball_point(s.xyz[inP], 5.0) for j in h}
    allif = np.array(sorted(hitsP | hitsO), int)
    txt = ''
    if len(allif) > 10:
        Y = s.xyz[allif]; cen = Y.mean(0)
        vt = np.linalg.svd(Y - cen, full_matrices=False)[2]
        rad = np.percentile(np.linalg.norm((Y - cen) @ vt[:2].T, axis=1), 90)
        rr = np.linalg.norm((s.xyz[core].mean(0) - cen) @ vt[:2].T) / rad
        txt = 'distance from interface centre: %.2f of interface radius (0=centre, 1=edge; radius %.0fA) | ' % (rr, rad)
    flag = _modelled(s, sel, grouped)
    if grouped:
        txt += 'B-factors refined per residue group: flexibility not assessable'
    else:
        bsc = s.b[core].mean(); bif = np.median(s.b[allif]) if len(allif) else np.median(s.b)
        txt += 'site side-chain B-factor %.0f vs interface median %.0f (x%.1f)' % (bsc, bif, bsc / max(bif, 1e-3))
    if flag:
        txt += '; WARNING site side chain looks modelled, not observed (%s)' % flag
    out.append(txt)
    return out
```

**Things to know about the output**
- The rotamer scan keeps the backbone and all neighbours fixed. "0 clash-free" therefore means "would need some rearrangement", not "impossible".
- The scan uses only heavy atoms, with ideal bond geometry.
- If the card needs to stay under 350 tokens for long side chains, drop the own-chain polar-bond line first.

## 3. Rejected ideas
- **Raw coordinates or distance matrices:** the model cannot turn them into geometry; named counts work better.
- **Coulomb energy in kcal/mol:** the result depends almost entirely on the dielectric model you pick (a factor of 5 to 10 either way) and would look falsely exact. Listing the charged groups with distances is more honest.
- **Recomputing buried area for the mutant:** it largely repeats the "contribution" and burial lines already on the card. The deleted-atom and rotamer features carry the part that is new.
- **Full repacking or energy minimisation:** too slow for 2 s, and too much uncertain machinery to compress into one line.
- **Water-mediated bonds:** the waters have been removed from the files.
- **Residue-type hot-spot tables or amino-acid statistics:** these are labels rather than structure, and the model already knows typical Trp/Tyr/Arg behaviour.
- **Conservation or evolutionary features:** they need sequence data from outside the structure.
- **A raw per-atom B-factor list:** too noisy and often placeholder values, so only a ratio plus the modelled / grouped-B flags are given.