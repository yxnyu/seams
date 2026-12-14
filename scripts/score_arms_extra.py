"""EXPLORATORY, run after the pre-registered scoring (score_lines.py); nothing here changes it.

 1. Averaging the arms' predictions (a free "ensemble" of the four card variants).
 2. Pearson of each arm by SKEMPI complex class (Hold_out_type; the class column only stratifies the report).
 3. The pre-registered contrasts again, restricted to the two halves of B (old 1,000 / B2 2,945), as a consistency check.
usage: python scripts/score_arms_extra.py
"""
import collections, csv, glob, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, EXT, load_arm, load_rows  # noqa: E402
NB = 1000

def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
rows = load_rows()
ids = [r['S_id'] for r in rows]; y = np.array([float(r['ddg_label']) for r in rows]); g = np.array([r['cluster_id_60pct'] for r in rows])
def load(name):
    d = load_arm(name)
    return np.array([d[s] for s in ids])
P = {'B': load('B'), 'L5': load('L5'), 'L10': load('L10'), 'L20': load('L20')}

def boot(ix, fns, nb=NB, seed=0):
    cl = g[ix]; uc = sorted(set(cl)); idxs = [ix[np.where(cl == c)[0]] for c in uc]; rng = np.random.default_rng(seed); res = collections.defaultdict(list)
    for _ in range(nb):
        sel = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, f in fns.items(): res[k].append(f(sel))
    return {k: (np.percentile(v, 2.5), np.percentile(v, 97.5)) for k, v in res.items()}

allix = np.arange(len(ids))
print('##### 1. averaging predictions across arms (all 3,945)')
E = {'mean(B,L10)': (P['B'] + P['L10']) / 2, 'mean(L10,L20)': (P['L10'] + P['L20']) / 2, 'mean(B,L5,L10,L20)': sum(P.values()) / 4}
fns = {}
for k, v in {**P, **E}.items(): fns[k] = lambda s, v=v: pear(v[s], y[s])
for k, v in E.items():
    for a in ('L20', 'B'): fns[k + ' - ' + a] = lambda s, v=v, a=a: pear(v[s], y[s]) - pear(P[a][s], y[s])
ci = boot(allix, fns)
for k, v in {**P, **E}.items(): print('  %-20s Pearson %.3f [%.3f, %.3f]' % (k, pear(v, y), *ci[k]))
for k, v in E.items():
    for a in ('L20', 'B'): print('  %-30s %+.3f [%+.3f, %+.3f]' % (k + ' - ' + a, pear(v, y) - pear(P[a], y), *ci[k + ' - ' + a]))
print('  prediction noise between arms: mean pairwise r among B, L5, L10, L20 = %.3f' % np.mean([pear(P[a], P[b]) for i, a in enumerate(P) for b in list(P)[i + 1:]]))

print('\n##### 2. by SKEMPI complex class (exploratory, post hoc)')
HT = {}
with open(EXT / 'skempi' / 'skempi_v2.csv', encoding='utf-8-sig') as f:
    for r in csv.DictReader(f, delimiter=';'): HT[r['#Pdb']] = r['Hold_out_type']
sid_of = {r['S_id']: r['sample_id'] for r in rows}
cls = np.array([HT.get('_'.join(sid_of[s].split('_')[:3]), '?') or 'other' for s in ids])
print('  %-22s %5s %4s | Pearson  B     L5    L10   L20  | L10-B [CI]            | L20-B [CI]            | L20-L10 [CI]' % ('class', 'n', 'cl'))
for k in sorted(set(cls), key=lambda c: -(cls == c).sum()):
    ix = np.where(cls == k)[0]
    if len(ix) < 300: continue
    fn = {'a': lambda s: pear(P['L10'][s], y[s]) - pear(P['B'][s], y[s]), 'b': lambda s: pear(P['L20'][s], y[s]) - pear(P['B'][s], y[s]), 'c': lambda s: pear(P['L20'][s], y[s]) - pear(P['L10'][s], y[s])}
    c = boot(ix, fn)
    d = {'a': pear(P['L10'][ix], y[ix]) - pear(P['B'][ix], y[ix]), 'b': pear(P['L20'][ix], y[ix]) - pear(P['B'][ix], y[ix]), 'c': pear(P['L20'][ix], y[ix]) - pear(P['L10'][ix], y[ix])}
    print('  %-22s %5d %4d |        %.3f %.3f %.3f %.3f | %+.3f [%+.3f, %+.3f] | %+.3f [%+.3f, %+.3f] | %+.3f [%+.3f, %+.3f]' % (
        k or 'other', len(ix), len(set(g[ix])), *[pear(P[a][ix], y[ix]) for a in ('B', 'L5', 'L10', 'L20')], d['a'], *c['a'], d['b'], *c['b'], d['c'], *c['c']))

print('\n##### 3. the contrasts within each half of B (old 1,000 samples / B2 2,945 samples)')
b_old = set(json.load(open(DATA / 'ids_B1000.json')))
for name, ix in (('B-old 1,000', np.array([i for i, s in enumerate(ids) if s in b_old])), ('B2 2,945', np.array([i for i, s in enumerate(ids) if s not in b_old]))):
    fn = {'L10-B': lambda s: pear(P['L10'][s], y[s]) - pear(P['B'][s], y[s]), 'L20-B': lambda s: pear(P['L20'][s], y[s]) - pear(P['B'][s], y[s]), 'L5-B': lambda s: pear(P['L5'][s], y[s]) - pear(P['B'][s], y[s])}
    c = boot(ix, fn)
    print('  %-12s n=%d  Pearson B %.3f L5 %.3f L10 %.3f L20 %.3f | ' % (name, len(ix), *[pear(P[a][ix], y[ix]) for a in ('B', 'L5', 'L10', 'L20')]) +
          ' | '.join('%s %+.3f [%+.3f, %+.3f]' % (k, pear(P[k.split('-')[0]][ix], y[ix]) - pear(P['B'][ix], y[ix]), *c[k]) for k in fn))
