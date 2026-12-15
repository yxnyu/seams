"""Check the seams_ppi scores using the original manual average-rank routine.
Optional comparison tables use the same rows and cluster bootstrap draws.
"""
import sys, collections
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import load_arm, load_rows, scoring_options
names, NB = scoring_options(__doc__, 2000)

def rank(a):
    a = np.asarray(a, float); o = a.argsort(kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    idx = collections.defaultdict(list)
    for i, v in enumerate(a): idx[v].append(i)
    for v, l in idx.items():
        if len(l) > 1: r[l] = np.mean(r[l])
    return r
def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return pear(rank(a), rank(b))

rows = load_rows()
Y = {r['S_id']: float(r['ddg_label']) for r in rows}; CL = {r['S_id']: r['cluster_id_60pct'] for r in rows}
ARMS = {name: load_arm(name) for name in names}
if any(set(values) != set(Y) for values in ARMS.values()):
    raise SystemExit("Prediction identifiers differ from the study roster")

def boot(ids, fns, nb=NB, seed=0):
    cl = np.array([CL[s] for s in ids]); uc = sorted(set(cl)); idxs = [np.where(cl == c)[0] for c in uc]
    rng = np.random.default_rng(seed); res = collections.defaultdict(list)
    for _ in range(nb):
        ix = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, f in fns.items(): res[k].append(f(ix))
    return {k: (np.percentile(v, 2.5), np.percentile(v, 97.5)) for k, v in res.items()}

def report(ids, name, arms, ref):
    y = np.array([Y[s] for s in ids]); P = {a: np.array([ARMS[a][s] for s in ids]) for a in arms}
    print(f'\n##### {name}: n={len(ids)} samples, {len(set(CL[s] for s in ids))} clusters')
    fns = {}
    for a in arms:
        fns[(a, 'P')] = lambda ix, a=a: pear(P[a][ix], y[ix]); fns[(a, 'S')] = lambda ix, a=a: spear(P[a][ix], y[ix])
        fns[(a, 'M')] = lambda ix, a=a: float(np.abs(P[a][ix] - y[ix]).mean())
        if a != ref:
            fns[(a + '-' + ref, 'P')] = lambda ix, a=a: pear(P[a][ix], y[ix]) - pear(P[ref][ix], y[ix])
            fns[(a + '-' + ref, 'S')] = lambda ix, a=a: spear(P[a][ix], y[ix]) - spear(P[ref][ix], y[ix])
            fns[(a + '-' + ref, 'M')] = lambda ix, a=a: float(np.abs(P[a][ix] - y[ix]).mean() - np.abs(P[ref][ix] - y[ix]).mean())
    ci = boot(ids, fns)
    full = {k: f(np.arange(len(ids))) for k, f in fns.items()}
    for a in arms:
        print('  %-4s Pearson %.3f [%.3f, %.3f]  Spearman %.3f [%.3f, %.3f]  MAE %.2f [%.2f, %.2f]' % (
            a, full[(a, 'P')], *ci[(a, 'P')], full[(a, 'S')], *ci[(a, 'S')], full[(a, 'M')], *ci[(a, 'M')]))
    for a in arms:
        if a == ref: continue
        k = a + '-' + ref
        flag = lambda t: ' *' if (ci[(k, t)][0] > 0 or ci[(k, t)][1] < 0) else ''
        print('  %-6s dPearson %+.3f [%+.3f, %+.3f]%s   dSpearman %+.3f [%+.3f, %+.3f]%s   dMAE %+.3f [%+.3f, %+.3f]%s' % (
            k, full[(k, 'P')], *ci[(k, 'P')], flag('P'), full[(k, 'S')], *ci[(k, 'S')], flag('S'), full[(k, 'M')], *ci[(k, 'M')], flag('M')))
    if len(arms) > 1:
        print('  prediction agreement: ' + '  '.join(f'r({a},{b})={pear(P[a], P[b]):.2f}' for i, a in enumerate(arms) for b in arms[i + 1:]))

report(sorted(Y), "all samples", names, names[0])
