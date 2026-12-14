"""POST-HOC diagnostics for compare_baselines.py (run after seeing its output; nothing here changes a rule or a reported number).

 1. Why is Flex ddG's Pearson CI so lopsided? -> distribution of its predictions, Pearson with/without the extreme ones.
 2. How many matched variants carry a label that differs (beyond the sign flip) between our table and the baseline files?
usage: python scripts/baselines/diagnose_baselines.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, csv
import numpy as np
from scipy.stats import rankdata

D = str(EXT)
def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f, delimiter=delim))
def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return pear(rankdata(a), rankdata(b))

rows = read(str(EXT / 'labels.tsv'), '\t')
y = np.array([float(r['ddg_label']) for r in rows])
okey = [('_'.join(r['sample_id'].split('_')[:3]), r['sample_id'].split('_')[3]) for r in rows]

def table(path, stab=False):
    out = {}
    for r in read(path):
        mut = ','.join(ast.literal_eval(r['Mutation'])) if stab else r['Mutation(s)_cleaned']
        if ',' not in mut: out[(r['#Pdb'], mut)] = (-float(r['ddG_pred']), float(r['ddG']))
    return out

for name, path, stab in (('Flex ddG', D + '/flexddg/flexddg.csv', False), ('FoldX', D + '/foldx/foldx.csv', False), ('StaB-ddG', D + '/stabddg/StaB-ddG.csv', True)):
    t = table(path, stab)
    idx = [i for i, k in enumerate(okey) if k in t]
    p = np.array([t[okey[i]][0] for i in idx]); f = np.array([t[okey[i]][1] for i in idx]); yy = y[idx]
    q = np.percentile(p, [0, 0.1, 1, 50, 99, 99.9, 100])
    print('\n## %s (aligned sign), n=%d matched variants' % (name, len(idx)))
    print('   prediction percentiles 0/0.1/1/50/99/99.9/100: ' + ' / '.join('%.1f' % v for v in q))
    for cut in (10, 20, 50):
        m = np.abs(p) > cut
        print('   |pred| > %2d: %3d variants' % (cut, m.sum()))
    m = np.abs(p) <= 20
    print('   Pearson with our label: all %.3f | without |pred|>20 %.3f | Spearman all %.3f | without |pred|>20 %.3f' % (pear(p, yy), pear(p[m], yy[m]), spear(p, yy), spear(p[m], yy[m])))
    dd = np.abs(yy + f)
    print('   label vs file label (after sign flip): |diff| > 0.01 on %d of %d (%.1f %%), > 0.1 on %d, > 1.0 on %d' % ((dd > 0.01).sum(), len(dd), 100 * (dd > 0.01).mean(), (dd > 0.1).sum(), (dd > 1.0).sum()))
