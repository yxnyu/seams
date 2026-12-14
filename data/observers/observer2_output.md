I've written the module and run it on all eight examples. It returns 5 to 7 lines per card (at most about 320 tokens), in at most 0.15 s per call. I also ran it for all 20 mutant types at every site: 160 calls, no errors, slowest 0.49 s. On a Cys site in e01 the disulfide line works. None of this has been checked against measured ddG, since there were none to use; the ranking and cut-offs are physics-based guesses.

## 1. Ranked additional quantities

**1. Side-chain area buried by the partner: non-polar vs polar, wild type vs mutant**
- **Definition:** Shrake-Rupley SASA (1.4 Å probe; radii C 1.70, N 1.55, O 1.52, S 1.80 Å). For each side-chain atom (CB onward), area buried = SASA with the own chain alone minus SASA in the complex. Summed separately for C/S and N/O atoms.
- **Mutant:** built with the same rotamer scan and best-rotamer rule as the existing lines, so both describe one model. Pro gets a built ring (both puckers tried); Gly has no side chain.
- **Why:** Buried non-polar area is the main hydrophobic term, roughly linear in area. Buried polar area is mostly paid for by desolvation. The card gives one total area, and the existing lines only count atoms.
- **Example (e01 F→R):** `wt PHE C/S 89 + N/O 0 A^2; mutant ARG C/S 47 + N/O 64 A^2; change C/S -41, N/O +64 A^2`

**2. Desolvation and pairing of each side-chain polar atom (wild type and mutant)**
- **Definition:** For each donor or acceptor atom: SASA alone → in complex, and the number of compatible donor/acceptor partners on other residues within 3.5 Å. It is flagged BURIED-UNPAIRED if it has under 2 Å² in the complex and no partner.
- **Why:** A buried polar or charged atom with no partner costs binding energy, so deleting it can be neutral or even favourable. A salt bridge buried on binding counts for far more than one exposed to solvent. The existing bond list gives distances only.
- **Examples:**
  - e02: `wt NE 17->1 A^2 0Hb BURIED-UNPAIRED; NH1 3->0 A^2 2Hb; NH2 47->1 A^2 1Hb`
  - e07 mutant: `NZ 13->0 A^2 3Hb`

**3. Atom crowding (solvent occlusion) with its rank in this interface**
- **Definition:** Heavy atoms within 10 Å of the side-chain centre (CA for Gly), site excluded: total, how many are partner atoms, and the count with the partner removed. Then the percentile of the total among all interface residues (any atom within 5 Å of the other chain).
- **Why:** Hot spots sit where the surroundings keep water out, which a per-residue SASA misses. The percentile gives the model a scale within the same complex.
- **Example (e01):** `209 heavy atoms <10A ... (92 of them partner), 117 with partner removed; more than 92% of the 52 interface residues`

**4. Empty, water-sized enclosed spots next to the site**
- **Definition:** Points on a 0.8 Å grid within 5 Å of the wild-type side chain that are at least 3.0 Å from every heavy atom. Of 60 rays from each point, the fraction that hit an atom (within 2 Å) inside 10 Å is measured. Points are merged greedily into sites at least 2.8 Å apart.
- **Reported:** sites that are fully enclosed (all 60 rays hit), how many of those are lined by both chains, and sites that are 90–99% enclosed.
- **Why:** Waters were removed from the files. Enclosed empty spots mark bridging waters or packing defects, which change how a deletion or a new polar group plays out.
- **Example (e04):** `3 fully enclosed ..., 3 of them lined by both chains; 2 partly enclosed`

**5. Net formal charge of each chain and each interface patch**
- **Definition:** K and R count +1, D and E count −1; His and termini count 0. Given for each whole chain and for its patch (residues within 8 Å of the other chain), plus the site patch after the substitution.
- **Why:** Long-range electrostatic steering. The existing charge line only looks within 10 Å.
- **Example (e05):** `site chain U whole +10, patch +4; partner M whole -22, patch -15; site patch after substitution +3`

**6. Model completeness around the site**
- **Definition:** Within 8 Å of the site side chain: residues missing expected side-chain atoms, residues with occupancy-0 atoms, and backbone breaks (C–N over 2.0 Å) within 6 residues in sequence.
- **Why:** Missing atoms mean the contact, charge and area numbers are undercounted, so all of them are less certain.
- **Example (e01):** `chain breaks within 6 residues of site: 699/700`

**7. Disulfide (only shown when Cys is involved)**
- **Definition:** Wild-type Cys SG within 2.5 Å of another SG (marked if the partner is across the interface), or the mutant adds an unpaired Cys.
- **Why:** Breaking a covalent cross-link is a large effect that no existing line catches; it was missed because the H-bond test ignores S.
- **Example (e01 C625→S test):** `disulfide: wt CYS SG bonded (<2.5A) to CYS M688; substitution breaks it`

## 2. Module

```python
"""Additional interface-card lines (second designer). numpy + scipy only.
extra_lines(pdb_path, chain, resnum, wt3, mut1) -> list[str]"""
import numpy as np
from scipy.spatial import cKDTree

THREE = dict(A='ALA', R='ARG', N='ASN', D='ASP', C='CYS', Q='GLN', E='GLU', G='GLY', H='HIS', I='ILE',
             L='LEU', K='LYS', M='MET', F='PHE', P='PRO', S='SER', T='THR', W='TRP', Y='TYR', V='VAL')
BB = ('N', 'CA', 'C', 'O', 'OXT')
RAD = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}
PROBE = 1.4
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
EXPECT = {r: ['CB'] + [t[0] for t in v] for r, v in TOPO.items()}
EXPECT.update({'GLY': [], 'ALA': ['CB'], 'PRO': ['CB', 'CG', 'CD']})
DONOR = {('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2'), ('LYS', 'NZ'), ('ASN', 'ND2'), ('GLN', 'NE2'),
         ('HIS', 'ND1'), ('HIS', 'NE2'), ('SER', 'OG'), ('THR', 'OG1'), ('TYR', 'OH'), ('TRP', 'NE1')}
ACCEPT = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2'), ('ASN', 'OD1'), ('GLN', 'OE1'),
          ('HIS', 'ND1'), ('HIS', 'NE2'), ('SER', 'OG'), ('THR', 'OG1'), ('TYR', 'OH')}
QCHG = {'ASP': -1, 'GLU': -1, 'LYS': 1, 'ARG': 1}


def _don(res, at):
    return (at == 'N' and res != 'PRO') or (res, at) in DONOR
def _acc(res, at):
    return at in ('O', 'OXT') or (res, at) in ACCEPT
def _el(name):
    return name[0] if name[0] in RAD else 'C'


def _sphere(n):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n); th = np.pi * (1 + 5 ** 0.5) * k
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
_SPH = _sphere(120)   # SASA dots
_DIRS = _sphere(60)   # rays for the enclosure test


def _load(path):
    rows = []
    with open(path) as f:
        for l in f:
            if not l.startswith(('ATOM', 'HETATM')) or l[16] not in ' A1':
                continue
            name = l[12:16].strip(); el = l[76:78].strip()
            if el in ('H', 'D') or (not el and name[0] == 'H'):
                continue
            try:
                occ = float(l[54:60])
            except ValueError:
                occ = 1.0
            rows.append((l[21], int(l[22:26]), l[26], l[17:20].strip(), name,
                         float(l[30:38]), float(l[38:46]), float(l[46:54]), occ))
    class S:
        pass
    s = S()
    s.chain = np.array([r[0] for r in rows]); s.resn = np.array([r[1] for r in rows])
    s.rname = np.array([r[3] for r in rows]); s.name = np.array([r[4] for r in rows])
    s.xyz = np.array([r[5:8] for r in rows], float); s.occ = np.array([r[8] for r in rows])
    keys = {}
    s.rid = np.array([keys.setdefault((r[0], r[1], r[2]), len(keys)) for r in rows])
    s.res = {}
    for i, r in enumerate(s.rid):
        s.res.setdefault(int(r), {})[s.name[i]] = i
    s.rad = np.array([RAD[_el(n)] for n in s.name])
    s.tree = cKDTree(s.xyz)
    return s


def _first(s, r):
    return next(iter(s.res[r].values()))


def _lab(s, r):
    i = _first(s, r)
    return '%s %s%d' % (s.rname[i], s.chain[i], s.resn[i])


def _place(a, b, c, bond, ang, tor):
    ang = np.radians(ang); tor = np.radians(tor)
    bc = c - b; bc = bc / np.linalg.norm(bc, axis=-1, keepdims=True)
    n = np.cross(b - a, bc); n = n / np.linalg.norm(n, axis=-1, keepdims=True)
    m = np.cross(n, bc)
    return (c + (-bond * np.cos(ang))[..., None] * bc + (bond * np.sin(ang) * np.cos(tor))[..., None] * m
            + (bond * np.sin(ang) * np.sin(tor))[..., None] * n)


def _best_rotamer(s, rid, mut3, N, CA, CB):
    """same build and selection rule as the existing rotamer-scan line, so both lines describe one model"""
    chis = CHIS[mut3]
    grid = np.array(np.meshgrid(*chis, indexing='ij'), float).reshape(len(chis), -1).T
    R = len(grid)
    pos = {'N': np.repeat(N[None], R, 0), 'CA': np.repeat(CA[None], R, 0), 'CB': np.repeat(CB[None], R, 0)}
    names = []
    for at, p1, p2, p3, bond, ang, ci, off in TOPO[mut3]:
        tor = (grid[:, ci] if ci is not None else np.zeros(R)) + off
        pos[at] = _place(pos[p1], pos[p2], pos[p3], np.full(R, bond), np.full(R, ang), tor)
        names.append(at)
    X = np.stack([pos[n] for n in names], 1)
    n = len(names)
    env = np.array(sorted(j for j in s.tree.query_ball_point(CB, 14.0)
                          if s.rid[j] != rid and not (s.rid[j] == rid - 1 and s.name[j] == 'C')
                          and not (s.rid[j] == rid + 1 and s.name[j] == 'N')))
    d, k = cKDTree(s.xyz[env]).query(X.reshape(-1, 3), k=24, distance_upper_bound=4.5)
    d = d.reshape(R, n, -1); k = k.reshape(R, n, -1)
    ok = np.isfinite(d); kk = np.where(ok, k, 0)
    envpol = np.array([x[0] in 'NO' for x in s.name[env]]); mpol = np.array([x[0] in 'NO' for x in names])
    hbp = ok & mpol[None, :, None] & envpol[kk]
    ov = np.where(ok, np.clip(np.where(hbp, 2.6, 3.05) - d, 0, None), 0)
    score = ov.sum((1, 2)); hb = (hbp & (d <= 3.3)).sum((1, 2))
    b = int(np.argmin(score * 10 - 0.02 * ok.sum((1, 2)) - 0.3 * hb))
    return names, X[b]


def _pro_ring(s, rid, N, CA, CB):
    """CG, CD of a Pro ring on the wt backbone (both puckers tried; keep the one closing best on N)"""
    best = None
    for c1, c2 in ((25.0, -34.0), (-26.0, 36.0)):
        CG = _place(N, CA, CB, np.array(1.50), np.array(104.5), np.array(c1))
        CD = _place(CA, CB, CG, np.array(1.50), np.array(105.5), np.array(c2))
        clash = sum(1 for p in (CG, CD) for j in s.tree.query_ball_point(p, 3.0)
                    if s.rid[j] != rid and not (s.rid[j] == rid - 1 and s.name[j] in ('C', 'O', 'CA')))
        sc = abs(np.linalg.norm(CD - N) - 1.47) + clash
        if best is None or sc < best[0]:
            best = (sc, CG, CD)
    return ['CG', 'CD'], np.vstack([best[1], best[2]])


def _sasa(xyz, rad, targets, ctx):
    """Shrake-Rupley SASA (A^2) of xyz[targets]; only atoms in ctx (index array) occlude"""
    ctx = np.asarray(ctx); t = cKDTree(xyz[ctx]); out = []
    for i in targets:
        r = rad[i] + PROBE
        nb = ctx[[j for j in t.query_ball_point(xyz[i], r + 1.8 + PROBE) if ctx[j] != i]]
        p = xyz[i] + _SPH * r
        if len(nb):
            free = (np.linalg.norm(p[:, None] - xyz[nb][None], axis=2) > rad[nb] + PROBE).all(1)
        else:
            free = np.ones(len(p), bool)
        out.append(free.mean() * 4 * np.pi * r * r)
    return np.array(out)


def _nhb(s, p, res3, at, rid):
    """number of compatible donor/acceptor N/O atoms of other residues within 3.5 A of point p"""
    dn, ac = _don(res3, at), _acc(res3, at)
    c = 0
    for j in s.tree.query_ball_point(p, 3.5):
        if s.rid[j] == rid or s.name[j][0] not in 'NO':
            continue
        if (dn and _acc(s.rname[j], s.name[j])) or (ac and _don(s.rname[j], s.name[j])):
            c += 1
    return c


def _lst(items, k=4):
    return (', '.join(items[:k]) + (' +%d more' % (len(items) - k) if len(items) > k else '')) or 'none'


def extra_lines(pdb_path, chain, resnum, wt3, mut1):
    s = _load(pdb_path)
    wt3 = wt3.upper(); mut3 = THREE[mut1.upper()]
    sel = np.where((s.chain == chain) & (s.resn == resnum))[0]
    if len(sel) == 0:
        return ['additional features: site %s%d not found' % (chain, resnum)]
    rid = int(s.rid[sel[0]]); nm = s.res[rid]
    sel = [int(i) for i in sel if s.rid[i] == rid]
    own = s.chain == chain; other = ~own
    sc = [i for i in sel if s.name[i] not in BB]
    out = []

    # ---- A. side-chain area buried by the partner, non-polar vs polar, wt vs modelled mutant
    N, CA, C = (s.xyz[nm[x]] if x in nm else None for x in ('N', 'CA', 'C'))
    centre_pt = CA if CA is not None else s.xyz[sel[0]]
    local = np.array(s.tree.query_ball_point(centre_pt, 24.0))
    ctx = np.array([i for i in local if s.rid[i] != rid or s.name[i] in BB])

    def buried(xyz_sc, els):
        xyz = np.vstack([s.xyz[ctx], xyz_sc]); rad = np.r_[s.rad[ctx], [RAD[e] for e in els]]
        tg = np.arange(len(ctx), len(xyz))
        return (_sasa(xyz, rad, tg, np.arange(len(xyz))),
                _sasa(xyz, rad, tg, np.r_[np.where(own[ctx])[0], tg]))
    wnames = [s.name[i] for i in sc]
    wxyz = s.xyz[sc] if sc else np.zeros((0, 3))
    wc, wu = buried(wxyz, [_el(n) for n in wnames]) if sc else (np.zeros(0), np.zeros(0))
    mnames, mxyz = [], np.zeros((0, 3))
    if N is not None and CA is not None and C is not None and mut3 != 'GLY':
        CB = s.xyz[nm['CB']] if 'CB' in nm else _place(C, N, CA, np.array(1.53), np.array(110.6), np.array(-122.9))
        if mut3 in TOPO:
            nn, X = _best_rotamer(s, rid, mut3, N, CA, CB)
        elif mut3 == 'PRO':
            nn, X = _pro_ring(s, rid, N, CA, CB)
        else:
            nn, X = [], np.zeros((0, 3))
        mnames = ['CB'] + nn; mxyz = np.vstack([CB[None], X])
    mc, mu = buried(mxyz, [_el(n) for n in mnames]) if mnames else (np.zeros(0), np.zeros(0))

    def split(names, c, u):
        pol = np.array([n[0] in 'NO' for n in names], bool); b = u - c
        return (b[~pol].sum(), b[pol].sum()) if len(names) else (0.0, 0.0)
    wa, wp = split(wnames, wc, wu); ma, mp = split(mnames, mc, mu)
    out.append('side-chain area buried by partner (SASA alone minus in complex; mutant = best fixed-backbone model): '
               'wt %s C/S %.0f + N/O %.0f A^2; mutant %s C/S %.0f + N/O %.0f A^2; change C/S %+.0f, N/O %+.0f A^2'
               % (wt3, wa, wp, mut3, ma, mp, ma - wa, mp - wp))

    # ---- B. desolvation and pairing of side-chain polar atoms (wt and modelled mutant)
    def polar(names, xyz, c, u, res3):
        items = []
        for k_, a in enumerate(names):
            if (res3, a) not in DONOR and (res3, a) not in ACCEPT:
                continue
            h = _nhb(s, xyz[k_], res3, a, rid)
            items.append('%s %.0f->%.0f A^2 %dHb%s' % (a, u[k_], c[k_], h,
                                                     ' BURIED-UNPAIRED' if c[k_] < 2.0 and h == 0 else ''))
        return items
    wl = polar(wnames, wxyz, wc, wu, wt3); ml = polar(mnames, mxyz, mc, mu, mut3)
    if wl or ml:
        out.append('side-chain N/O atoms: SASA alone->complex, nHb = H-bond partners <=3.5A (BURIED-UNPAIRED = '
                   '<2 A^2 and 0 partners): wt %s | mutant %s' % ('; '.join(wl) or 'none', '; '.join(ml) or 'none'))

    # ---- C. atom crowding (solvent occlusion) and its rank among interface residues
    def centre(r):
        at = s.res[r]; ii = [at[x] for x in at if x not in BB]
        return s.xyz[ii].mean(0) if ii else s.xyz[at.get('CA', _first(s, r))]
    def crowd(r):
        js = [j for j in s.tree.query_ball_point(centre(r), 10.0) if s.rid[j] != r]
        ch = s.chain[_first(s, r)]
        return len(js), sum(s.chain[j] != ch for j in js)
    t_other = cKDTree(s.xyz[other]); t_own = cKDTree(s.xyz[own])
    def res_within(cut):
        rs = set()
        for mask, t in ((own, t_other), (other, t_own)):
            idx = np.where(mask)[0]
            d, _ = t.query(s.xyz[idx], distance_upper_bound=cut)
            rs |= {int(s.rid[i]) for i in idx[np.isfinite(d)]}
        return rs
    iface = res_within(5.0)
    tot, fromp = crowd(rid)
    vals = [crowd(r)[0] for r in iface if r != rid]
    pct = 100.0 * np.mean([v < tot for v in vals]) if vals else float('nan')
    out.append('crowding: %d heavy atoms <10A of side-chain centre (%d of them partner), %d with partner removed; '
               'more than %.0f%% of the %d interface residues (<5A of other chain)'
               % (tot, fromp, tot - fromp, pct, len(vals)))

    # ---- D. water-sized empty enclosed spots next to the site (waters were stripped)
    core = wxyz if sc else s.xyz[[nm.get('CA', sel[0])]]
    lo, hi = core.min(0) - 5, core.max(0) + 5
    g = np.stack(np.meshgrid(*[np.arange(lo[k], hi[k] + 1e-6, 0.8) for k in range(3)], indexing='ij'),
                 -1).reshape(-1, 3)
    g = g[cKDTree(core).query(g)[0] <= 5.0]
    g = g[s.tree.query(g)[0] >= 3.0]
    full = semi = both = 0
    if len(g):
        steps = np.arange(1.5, 10.01, 1.0)
        rays = g[:, None, None, :] + _DIRS[None, :, None, :] * steps[None, None, :, None]
        hit = (s.tree.query(rays.reshape(-1, 3), distance_upper_bound=2.0)[0] < np.inf).reshape(len(g), len(_DIRS), -1)
        frac = hit.any(2).mean(1)
        keep = frac >= 0.9; g, frac = g[keep], frac[keep]
        order = np.lexsort((-s.tree.query(g)[0], -frac)) if len(g) else []
        picked = []
        for o in order:
            if all(np.linalg.norm(g[o] - g[q]) >= 2.8 for q in picked):
                picked.append(o)
        for o in picked:
            if frac[o] >= 1.0:
                full += 1
                js = s.tree.query_ball_point(g[o], 5.0)
                both += any(own[j] for j in js) and any(other[j] for j in js)
            else:
                semi += 1
    out.append('empty water-sized spots <5A of wt side chain (>=3.0A from all heavy atoms; waters were removed from file): '
               '%d fully enclosed (all 60 rays hit protein within 10A), %d of them lined by both chains; '
               '%d partly enclosed (90-99%% of rays)' % (full, both, semi))

    # ---- E. long-range electrostatics: net formal charge of each chain and interface patch
    def netq(rs):
        return sum(QCHG.get(s.rname[_first(s, r)], 0) for r in rs)
    patch = res_within(8.0)
    ch_res = {c_: {int(r) for r in set(s.rid[s.chain == c_])} for c_ in sorted(set(s.chain))}
    partners = [c_ for c_ in ch_res if c_ != chain]
    dq = QCHG.get(mut3, 0) - QCHG.get(wt3, 0)
    pr = ch_res[chain] & patch
    txt = ('net formal charge (K,R +1; D,E -1; His, termini 0): site chain %s whole %+d, interface patch '
           '(residues <8A of partner) %+d' % (chain, netq(ch_res[chain]), netq(pr)))
    for p_ in partners:
        txt += '; partner %s whole %+d, patch %+d' % (p_, netq(ch_res[p_]), netq(ch_res[p_] & patch))
    if dq:
        txt += '; site patch after substitution %+d' % (netq(pr) + (dq if rid in patch else 0))
    out.append(txt)

    # ---- F. model completeness around the site
    near_r = sorted({int(s.rid[j]) for h in s.tree.query_ball_point(core, 8.0) for j in h})
    inc, occ0 = [], []
    for r in near_r:
        at = s.res[r]; rn = s.rname[_first(s, r)]
        miss = [x for x in EXPECT.get(rn, []) if x not in at]
        star = '*' if s.chain[_first(s, r)] != chain else ''
        if miss:
            inc.append('%s%s (no %s)' % (_lab(s, r), star, ','.join(miss)))
        if any(s.occ[i] == 0 for i in at.values()):
            occ0.append(_lab(s, r) + star)
    ordered = sorted(ch_res[chain], key=lambda r: (s.resn[_first(s, r)], r))
    p0 = ordered.index(rid); seg = ordered[max(0, p0 - 6):p0 + 7]
    br = []
    for a, b in zip(seg[:-1], seg[1:]):
        cA = s.res[a].get('C'); nB = s.res[b].get('N')
        if cA is None or nB is None or np.linalg.norm(s.xyz[cA] - s.xyz[nB]) > 2.0:
            br.append('%d/%d' % (s.resn[_first(s, a)], s.resn[_first(s, b)]))
    out.append('model completeness <8A of site (*=partner): truncated side chains %s; occupancy-0 atoms in %s; '
               'chain breaks within 6 residues of site: %s' % (_lst(inc), _lst(occ0), ', '.join(br) or 'none'))

    # ---- G. covalent cross-link (only when Cys is involved)
    if wt3 == 'CYS' and 'SG' in nm:
        ss = [int(s.rid[j]) for j in s.tree.query_ball_point(s.xyz[nm['SG']], 2.5)
              if s.name[j] == 'SG' and s.rid[j] != rid]
        out.append(('disulfide: wt CYS SG bonded (<2.5A) to %s%s; substitution breaks it'
                    % (_lab(s, ss[0]), ' ACROSS the interface' if s.chain[_first(s, ss[0])] != chain else ''))
                   if ss else 'disulfide: wt CYS is free (no SG within 2.5A)')
    elif mut3 == 'CYS':
        out.append('disulfide: mutant introduces an unpaired CYS')
    return out
```

**What the test output showed**
- **Area line:** In e02 (R→L), Leu buries 40 Å² more non-polar area but loses 66 Å² of buried polar area. At the support sites e06 and e08 the area line correctly shows about 0 Å² buried by the partner.
- **Unpaired buried polar atoms:** e02 Arg NE and e03 Tyr OH are both buried with no H-bond partner, so removing them may cost less than their bond counts suggest.
- **Mutant polar atom:** the e08 Tyr OH stays partly exposed (16 Å²) with no partner.
- **Crowding:** e01 ranks higher than 92% of its interface residues; e06 ranks higher than only 25%, which fits its rim role.

## 3. Rejected ideas
- **Alternate conformations:** none of the eight files has any altlocs.
- **Coulomb or Debye-Hückel energy:** the number depends almost entirely on the chosen dielectric. Formal charge counts at two ranges are more honest.
- **H-bond angle quality:** there are no hydrogens and the geometry is noisy. Burial and pairing of each polar atom is the stronger signal.
- **Side-chain entropy (number of chi angles):** the model can infer it from the residue type.
- **Per-residue buried-area rank across the whole interface:** close to the card's existing contribution percentage; the crowding rank replaces it more cheaply.
- **Explicit energy conversions (for example cal/mol per Å²):** these are fixed constants the model already knows, and putting them on the card would look falsely exact.
- **Ray-based hit fraction with no fully-enclosed threshold:** at the 90% level it counted surface grooves at rim sites, so the line reports "fully enclosed" separately.