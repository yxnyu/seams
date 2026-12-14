"""Score the arms once (the analysis of the 5/10/20-line round; its rules are in docs/PROTOCOL.md).

Arms, all on the same 3,945 samples:
  B   base card, 0 lines              (an earlier 1,000-sample run + a later 2,945-sample run, same protocol)
  L5  base + observer-1 items 1-3     (mean 3.54 lines)
  L10 base + all 8 observer-1 items   (mean 8.54 lines; called D in the first round)
  L20 = L10 + observer-2 lines        (about 14.3 lines, not 20: observer 2 designed only 7 items)
  O   the original 0.451 arm, for reference only
Cluster bootstrap over the 125 60%-identity clusters (2,000 reps, seed 0); every paired difference uses the same resamples.
usage: python scripts/score_arms.py [--boot 2000]
"""
import collections, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, load_arm, load_clusters, load_labels  # noqa: E402

NB = int(sys.argv[sys.argv.index('--boot') + 1]) if '--boot' in sys.argv else 2000

def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return pear(rankdata(a), rankdata(b))

Y = load_labels(); CL = load_clusters(); ids = sorted(Y)
ARMS = {a: load_arm(a) for a in ('O', 'B', 'L5', 'L10', 'L20')}
LINES = {'B': 0.0, 'L5': 3.54, 'L10': 8.54}
LINES['L20'] = 8.54 + json.load(open(DATA / 'expected' / 'lines_per_card.json'))['L20_adds_mean_lines']
print('predictions per arm:', {k: len(v) for k, v in ARMS.items()})
done = [a for a in ('B', 'L5', 'L10', 'L20') if all(s in ARMS[a] for s in ids)]
print('complete arms:', done)
if len(done) < 4: print('WARNING: not every arm is complete; scoring only what is complete')

y = np.array([Y[s] for s in ids]); g = np.array([CL[s] for s in ids])
P = {a: np.array([ARMS[a][s] for s in ids]) for a in ['O'] + done}
b_old = set(json.load(open(DATA / 'ids_B1000.json')))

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
CONTRASTS = [('L10', 'B', 'PRIMARY'), ('L5', 'B', 'secondary'), ('L20', 'B', 'secondary'), ('L20', 'L10', 'secondary'), ('L10', 'L5', 'secondary'), ('B', 'O', 'reference'), ('L10', 'O', 'reference')]
CONTRASTS = [c for c in CONTRASTS if c[0] in P and c[1] in P]
for a, b, _ in CONTRASTS:
    for t, f in (('P', pear), ('S', spear)): fns[(a + '-' + b, t)] = lambda ix, a=a, b=b, f=f: f(P[a][ix], y[ix]) - f(P[b][ix], y[ix])
    fns[(a + '-' + b, 'M')] = lambda ix, a=a, b=b: float(np.abs(P[a][ix] - y[ix]).mean() - np.abs(P[b][ix] - y[ix]).mean())
xs = np.array([LINES[a] for a in done if a in LINES])
if len(xs) >= 3:
    fns[('trend', 'P')] = lambda ix: float(np.polyfit(xs, [pear(P[a][ix], y[ix]) for a in done if a in LINES], 1)[0] * 10)   # Pearson change per +10 lines
full = {k: f(np.arange(len(ids))) for k, f in fns.items()}
ci = boot(fns)

print(f'\n##### n={len(ids)} samples, {len(set(g))} clusters, bootstrap {NB} reps')
for a in P:
    print('  %-4s lines %-5s Pearson %.3f [%.3f, %.3f]  Spearman %.3f [%.3f, %.3f]  MAE %.2f [%.2f, %.2f]' % (
        a, ('%.1f' % LINES[a]) if a in LINES else '-', full[(a, 'P')], *ci[(a, 'P')], full[(a, 'S')], *ci[(a, 'S')], full[(a, 'M')], *ci[(a, 'M')]))
for a, b, kind in CONTRASTS:
    k = a + '-' + b; flag = lambda t: ' *' if (ci[(k, t)][0] > 0 or ci[(k, t)][1] < 0) else ''
    print('  %-9s %-10s dPearson %+.3f [%+.3f, %+.3f]%s   dSpearman %+.3f [%+.3f, %+.3f]%s   dMAE %+.3f [%+.3f, %+.3f]%s' % (
        k, '(' + kind + ')', full[(k, 'P')], *ci[(k, 'P')], flag('P'), full[(k, 'S')], *ci[(k, 'S')], flag('S'), full[(k, 'M')], *ci[(k, 'M')], flag('M')))
if ('trend', 'P') in full: print('  trend: Pearson change per +10 lines %+.3f [%+.3f, %+.3f]  (exploratory, 4 points)' % (full[('trend', 'P')], *ci[('trend', 'P')]))
print('  prediction agreement: ' + '  '.join(f'r({a},{b})={pear(P[a], P[b]):.2f}' for i, a in enumerate(P) for b in list(P)[i + 1:]))
print('\nprotocol-drift check (prediction level; B-old = the earlier 1,000, B2 = the later 2,945):')
for name, sel in (('B-old', [i for i, s in enumerate(ids) if s in b_old]), ('B2', [i for i, s in enumerate(ids) if s not in b_old])):
    if 'B' in P: print('  %-6s n=%d  label mean %.2f sd %.2f | B prediction mean %.2f sd %.2f | Pearson %.3f' % (name, len(sel), y[sel].mean(), y[sel].std(), P['B'][sel].mean(), P['B'][sel].std(), pear(P['B'][sel], y[sel])))
for a in done: print('  %-4s prediction mean %.2f sd %.2f' % (a, P[a].mean(), P[a].std()))
