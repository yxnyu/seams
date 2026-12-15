"""Score seams_ppi with paired cluster resampling. Additional tables are optional.
usage: python scripts/score_arms.py [--boot 2000] [--compare NAME]
"""
import collections, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import load_arm, load_clusters, load_labels, scoring_options

names, NB = scoring_options(__doc__, 2000)

def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return pear(rankdata(a), rankdata(b))

Y = load_labels(); CL = load_clusters(); ids = sorted(Y)
y = np.array([Y[s] for s in ids])
g = np.array([CL[s] for s in ids])
P = {}
for name in names:
    predictions = load_arm(name)
    if set(predictions) != set(ids):
        raise SystemExit(f"{name} prediction identifiers differ from the label table")
    P[name] = np.array([predictions[s] for s in ids])

def boot(fns, nb=NB, seed=0):
    uc = sorted(set(g)); idxs = [np.where(g == c)[0] for c in uc]; rng = np.random.default_rng(seed); res = collections.defaultdict(list)
    for _ in range(nb):
        ix = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, f in fns.items(): res[k].append(f(ix))
    return {k: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) for k, v in res.items()}

fns = {}
for a in P:
    fns[(a, 'P')] = lambda ix, a=a: pear(P[a][ix], y[ix]); fns[(a, 'S')] = lambda ix, a=a: spear(P[a][ix], y[ix])
    fns[(a, 'M')] = lambda ix, a=a: float(np.abs(P[a][ix] - y[ix]).mean())
CONTRASTS = [(a, b, 'exploratory') for i, a in enumerate(names) for b in names[i + 1:]]
for a, b, _ in CONTRASTS:
    for t, f in (('P', pear), ('S', spear)): fns[(a + '-' + b, t)] = lambda ix, a=a, b=b, f=f: f(P[a][ix], y[ix]) - f(P[b][ix], y[ix])
    fns[(a + '-' + b, 'M')] = lambda ix, a=a, b=b: float(np.abs(P[a][ix] - y[ix]).mean() - np.abs(P[b][ix] - y[ix]).mean())
full = {k: f(np.arange(len(ids))) for k, f in fns.items()}
ci = boot(fns)

print(f'\n##### n={len(ids)} samples, {len(set(g))} clusters, bootstrap {NB} reps')
for a in P:
    print('  %-4s Pearson %.3f [%.3f, %.3f]  Spearman %.3f [%.3f, %.3f]  MAE %.2f [%.2f, %.2f]' % (
        a, full[(a, 'P')], *ci[(a, 'P')], full[(a, 'S')], *ci[(a, 'S')], full[(a, 'M')], *ci[(a, 'M')]))
for a, b, kind in CONTRASTS:
    k = a + '-' + b; flag = lambda t: ' *' if (ci[(k, t)][0] > 0 or ci[(k, t)][1] < 0) else ''
    print('  %-9s %-10s dPearson %+.3f [%+.3f, %+.3f]%s   dSpearman %+.3f [%+.3f, %+.3f]%s   dMAE %+.3f [%+.3f, %+.3f]%s' % (
        k, '(' + kind + ')', full[(k, 'P')], *ci[(k, 'P')], flag('P'), full[(k, 'S')], *ci[(k, 'S')], flag('S'), full[(k, 'M')], *ci[(k, 'M')], flag('M')))
if len(P) > 1:
    print('  prediction agreement: ' + '  '.join(f'r({a},{b})={pear(P[a], P[b]):.2f}' for i, a in enumerate(P) for b in list(P)[i + 1:]))
for a in names:
    print('  %-4s prediction mean %.2f sd %.2f' % (a, P[a].mean(), P[a].std()))
