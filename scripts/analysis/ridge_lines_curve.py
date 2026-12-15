"""Exploratory grouped regression on the saved seams_ppi feature blocks.
Run only after freezing the records. Use --ablate to inspect feature contributions.
"""
import collections, csv, gzip, json, re, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, load_rows  # noqa: E402
import ridge_observer_lines as r1   # noqa: E402  (its parsers, folds, bootstrap; importing it runs nothing)


def _count(x: str) -> int:
    """Items shown by observer 2's list helper: 'a, b, c +2 more' -> 5; 'none' -> 0."""
    return 0 if x.strip() == 'none' else len(x.split(', ')) + sum(int(v) for v in re.findall(r'\+(\d+) more', x))

def parse_obs2(lines, fails):
    f = collections.defaultdict(float)
    for l in lines:
        try:
            if l.startswith('side-chain area buried'):
                m = re.search(r'wt (\w{3}) C/S (-?\d+) \+ N/O (-?\d+) A\^2; mutant (\w{3}) C/S (-?\d+) \+ N/O (-?\d+) A\^2; change C/S ([+-]?\d+), N/O ([+-]?\d+) A\^2', l)
                for k, i in (('j1_wt_cs', 2), ('j1_wt_no', 3), ('j1_mut_cs', 5), ('j1_mut_no', 6), ('j1_d_cs', 7), ('j1_d_no', 8)): f[k] = int(m.group(i))
            elif l.startswith('side-chain N/O atoms'):
                body = l.split('partners): ', 1)[1]; wt, _, mut = body.partition(' | mutant ')
                for tag, part in (('wt', wt), ('mut', mut)):
                    it = re.findall(r'(\w+) (\d+)->(\d+) A\^2 (\d+)Hb( BURIED-UNPAIRED)?', part)
                    f[f'j2_{tag}_n'], f[f'j2_{tag}_unpaired'] = len(it), sum(1 for x in it if x[4])
                    f[f'j2_{tag}_alone'], f[f'j2_{tag}_cpx'], f[f'j2_{tag}_hb'] = sum(int(x[1]) for x in it), sum(int(x[2]) for x in it), sum(int(x[3]) for x in it)
            elif l.startswith('crowding:'):
                m = re.match(r'crowding: (\d+) heavy atoms <10A of side-chain centre \((\d+) of them partner\), (\d+) with partner removed; more than (\d+)% of the (\d+) interface residues', l)
                for k, i in (('j3_total', 1), ('j3_partner', 2), ('j3_nopartner', 3), ('j3_pct', 4), ('j3_niface', 5)): f[k] = int(m.group(i))
            elif l.startswith('empty water-sized'):
                m = re.search(r': (\d+) fully enclosed .*?, (\d+) of them lined by both chains; (\d+) partly enclosed', l)
                f['j4_full'], f['j4_both'], f['j4_partly'] = (int(m.group(i)) for i in (1, 2, 3))
            elif l.startswith('net formal charge'):
                m = re.search(r'site chain \w+ whole ([+-]\d+), interface patch \(residues <8A of partner\) ([+-]\d+); partner \w+ whole ([+-]\d+), patch ([+-]\d+)', l)
                f['j5_site_whole'], f['j5_site_patch'], f['j5_part_whole'], f['j5_part_patch'] = (int(m.group(i)) for i in range(1, 5))
                mm = re.search(r'site patch after substitution ([+-]\d+)', l)
                f['j5_after'] = int(mm.group(1)) if mm else f['j5_site_patch']; f['j5_changed'] = float(bool(mm))
            elif l.startswith('model completeness'):
                tr, oc, br = re.search(r'truncated side chains (.*?); occupancy-0 atoms in (.*?); chain breaks within 6 residues of site: (.*)$', l).groups()
                f['j6_trunc'], f['j6_occ0'], f['j6_breaks'] = _count(tr), _count(oc), _count(br)
            elif l.startswith('disulfide'):
                f['j7_present'], f['j7_bonded'] = 1.0, float('bonded' in l)
                f['j7_across'], f['j7_unpaired_mut'], f['j7_free'] = float('ACROSS' in l), float('unpaired' in l), float('free' in l)
            else:
                fails['unrecognised: ' + l[:25]] += 1
        except (AttributeError, ValueError, IndexError):
            fails['parse failed: ' + l[:25]] += 1
    return f

def item2(k: str) -> int:
    m = re.match(r'j(\d)', k)
    return int(m.group(1)) if m else 0

def main():
    rows = load_rows()
    S = [r['S_id'] for r in rows]; y = np.array([float(r['ddg_label']) for r in rows]); g = np.array([r['cluster_id_60pct'] for r in rows])
    cards = json.load(gzip.open(DATA / 'cards' / 'cards_base.json.gz', 'rt')); bfs = json.load(gzip.open(DATA / 'derived' / 'base_fields.json.gz', 'rt'))
    e1 = json.load(gzip.open(DATA / 'derived' / 'extras_obs1.json.gz', 'rt')); e2 = json.load(gzip.open(DATA / 'derived' / 'extras_obs2.json.gz', 'rt'))
    types = sorted({c[0] for bf in bfs.values() for c in bf['contacts']})
    f1, f2 = collections.Counter(), collections.Counter()
    base = [r1.parse_base(cards[s], bfs[s], types) for s in S]; o1 = [r1.parse_obs(e1[s], f1) for s in S]; o2 = [parse_obs2(e2[s], f2) for s in S]
    r1.log('parse problems: obs1', dict(f1) or 'none', '| obs2', dict(f2) or 'none')
    bk = sorted(base[0]); k1 = sorted({k for o in o1 for k in o}); k2 = sorted({k for o in o2 for k in o})
    r1.log('features: base', len(bk), 'obs1', len(k1), 'obs2', len(k2), 'by obs2 item:', {i: sum(item2(k) == i for k in k2) for i in range(1, 8)})
    Xb = np.array([[b[k] for k in bk] for b in base]); X1 = np.array([[o.get(k, 0.0) for k in k1] for o in o1]); X2 = np.array([[o.get(k, 0.0) for k in k2] for o in o2])
    r1.log("seams_ppi mean annotation lines", np.mean([len(e1[s]) + len(e2[s]) for s in S]))
    sets = {"seams_ppi": np.hstack([Xb, X1, X2])}
    cum = {}
    pairs = {}
    if "--ablate" in sys.argv:
        sets.update({"body": Xb, "without first block": np.hstack([Xb, X2]),
                     "without second block": np.hstack([Xb, X1])})
        i2 = np.array([item2(k) for k in k2])
        cum = {f"second block through item {k}": np.hstack([Xb, X1, X2[:, i2 <= k]]) for k in sorted(set(i2))}
        pairs = {f"seams_ppi minus {nm}": ("seams_ppi", nm) for nm in sets if nm != "seams_ppi"}
    P = {}
    for nm, X in {**sets, **cum}.items():
        P[('ridge', nm)] = r1.oof(X, y, g, 'ridge'); r1.log('fitted ridge', nm)
    print(f'\n--- ridge Pearson (n={len(S)}) by feature set:')
    for nm in list(sets) + list(cum): print(f'   {nm:26s} {r1.pear(P[("ridge", nm)], y):.3f}')
    for nm in sets: P[('hgb', nm)] = r1.oof(sets[nm], y, g, 'hgb'); r1.log('fitted hgb', nm)
    ix_sets = {"All samples": np.arange(len(S))}
    for model in ('ridge', 'hgb'):
        for label, ix in ix_sets.items():
            print(f'\n===== {model} | {label}: n={len(ix)}, clusters={len(set(g[ix]))}')
            for nm in sets:
                p = P[(model, nm)][ix]
                print(f'   {nm:24s} Pearson {r1.pear(p, y[ix]):.3f}  Spearman {spearmanr(p, y[ix])[0]:.3f}  MAE {np.abs(p - y[ix]).mean():.2f}')
            if not pairs:
                continue
            fns = {k: (lambda s, a=a, b=b: r1.pear(P[(model, a)][s], y[s]) - r1.pear(P[(model, b)][s], y[s])) for k, (a, b) in pairs.items()}
            ci = r1.boot(ix, g, fns)
            for k, (a, b) in pairs.items():
                d = r1.pear(P[(model, a)][ix], y[ix]) - r1.pear(P[(model, b)][ix], y[ix])
                print(f'   dPearson {k:18s} {d:+.3f} [{ci[k][0]:+.3f}, {ci[k][1]:+.3f}]')
    r1.log('done')

if __name__ == '__main__':
    main()
