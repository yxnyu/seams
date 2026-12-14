"""Score the blind-design arms once. Cluster bootstrap over the 60%-identity clusters (same protocol as the earlier re-test).

arms: O = the original run (all 3,945); B = new base card only (the 1,000-sample control);
      D = new base card + observer-1 lines (all 3,945; called L10 elsewhere in this repository).
usage: python scripts/score_round1.py [--boot 2000]
"""
import sys, json, collections
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, load_arm, load_rows  # noqa: E402
NB = int(sys.argv[sys.argv.index('--boot') + 1]) if '--boot' in sys.argv else 2000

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
O = {r['S_id']: float(r['claude_card_masked_v2_pred']) for r in rows}
def load(prefix):
    d = load_arm({'B': 'B', 'D': 'L10'}[prefix])
    if prefix == 'B':                       # the round-1 control was the 1,000 samples listed in ids_B1000.json
        keep = set(json.load(open(DATA / 'ids_B1000.json')))
        d = {s: v for s, v in d.items() if s in keep}
    return d
ARMS = {'O': O, 'B': load('B'), 'D': load('D')}
print({k: len(v) for k, v in ARMS.items()})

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
    print('  prediction agreement: ' + '  '.join(f'r({a},{b})={pear(P[a], P[b]):.2f}' for i, a in enumerate(arms) for b in arms[i + 1:]))

allids = sorted(Y)
if len(ARMS['D']) >= 3900:
    report(allids, 'PRIMARY: all samples, D vs original run', ['O', 'D'], 'O')
bs = sorted(s for s in ARMS['B'] if s in ARMS['O'])
if len(bs) >= 900:
    arms = ['O', 'B'] + (['D'] if all(s in ARMS['D'] for s in bs) else [])
    report(bs, 'CONTROL SUBSET (the 1,000 base-card samples)', arms, 'B')
    report(bs, 'CONTROL SUBSET vs the original run', arms, 'O')
