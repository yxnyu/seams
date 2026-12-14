"""POST-HOC supplement: Pearson comparison with the ONE variant removed on which Flex ddG predicts 139 kcal/mol (it alone drops Flex's Pearson from 0.460 to 0.218).
The removal is applied to every method alike (same variants); Spearman is unaffected (rank based) and stays as in compare_baselines_output.txt.
usage: python scripts/baselines/pearson_without_outlier.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, collections, csv, glob
import numpy as np

D = str(EXT)
NB = 2000
def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f, delimiter=delim))
def pear(a, b): return float(np.corrcoef(a, b)[0, 1])

rows = load_rows(); ids = [r['S_id'] for r in rows]
y = np.array([float(r['ddg_label']) for r in rows]); g = np.array([r['cluster_id_60pct'] for r in rows])
okey = [('_'.join(r['sample_id'].split('_')[:3]), r['sample_id'].split('_')[3]) for r in rows]
def load(prefixes):
    name = {('L20',): 'L20', ('D',): 'L10', ('L5',): 'L5', ('B', 'B2'): 'B'}[tuple(prefixes)]
    d = load_arm(name)
    return np.array([d[s] for s in ids])
def baseline(path, stab=False):
    out = {}
    for r in read(path):
        mut = ','.join(ast.literal_eval(r['Mutation'])) if stab else r['Mutation(s)_cleaned']
        if ',' not in mut: out[(r['#Pdb'], mut)] = -float(r['ddG_pred'])
    return np.array([out.get(k, np.nan) for k in okey])
M = {'Flex ddG': baseline(D + '/flexddg/flexddg.csv'), 'FoldX': baseline(D + '/foldx/foldx.csv'), 'StaB-ddG': baseline(D + '/stabddg/StaB-ddG.csv', True), 'L20': load(['L20']), 'B': load(['B', 'B2'])}
have = {k: ~np.isnan(M[k]) for k in ('Flex ddG', 'FoldX', 'StaB-ddG')}
bad = np.where(np.abs(np.nan_to_num(M['Flex ddG'])) > 20)[0]
print('variants with |Flex ddG| > 20:', [(okey[i], round(float(M['Flex ddG'][i]), 1), 'label %.2f' % y[i]) for i in bad])

def boot(ix, fns, nb=NB, seed=0):
    cl = g[ix]; uc = sorted(set(cl)); idxs = [ix[np.where(cl == c)[0]] for c in uc]; rng = np.random.default_rng(seed); res = collections.defaultdict(list)
    for _ in range(nb):
        sel = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, f in fns.items(): res[k].append(f(sel))
    return {k: tuple(np.percentile(v, [2.5, 97.5])) for k, v in res.items()}

def block(title, ix, bases):
    ix = np.array([i for i in ix if i not in set(bad)])
    fns = {('P', m): (lambda s, m=m: pear(M[m][s], y[s])) for m in list(bases) + ['L20', 'B']}
    for b in bases:
        fns[('d', 'L20', b)] = lambda s, b=b: pear(M['L20'][s], y[s]) - pear(M[b][s], y[s])
    ci = boot(ix, fns)
    print('\n%s | n=%d, %d clusters' % (title, len(ix), len(set(g[ix]))))
    for m in list(bases) + ['L20', 'B']: print('   %-9s Pearson %.3f [%.3f, %.3f]' % (m, pear(M[m][ix], y[ix]), *ci[('P', m)]))
    for b in bases:
        d = pear(M['L20'][ix], y[ix]) - pear(M[b][ix], y[ix]); lo, hi = ci[('d', 'L20', b)]
        print('   L20 - %-9s dPearson %+.3f [%+.3f, %+.3f]%s' % (b, d, lo, hi, '*' if (lo > 0 or hi < 0) else ' '))

block('all three baselines cover (outlier removed)', np.where(have['Flex ddG'] & have['FoldX'] & have['StaB-ddG'])[0], ['Flex ddG', 'FoldX', 'StaB-ddG'])
block('Flex ddG & FoldX cover (outlier removed)', np.where(have['Flex ddG'] & have['FoldX'])[0], ['Flex ddG', 'FoldX'])
