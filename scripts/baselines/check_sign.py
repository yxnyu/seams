"""Sign / scale convention check between our labels and the StaB-ddG files (labels and the files' own predictions only; NO card arm is touched).

usage: python scripts/baselines/check_sign.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, csv, math
import numpy as np
from scipy.stats import rankdata

D = str(EXT)
OURS = str(EXT / 'labels.tsv')

def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f, delimiter=delim))
def spear(a, b): return float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])

fx = read(D + '/flexddg/flexddg.csv'); fo = read(D + '/foldx/foldx.csv'); st = read(D + '/stabddg/StaB-ddG.csv'); sk = read(D + '/skempi/skempi_v2.csv', ';')
for r in st:
    r['#Pdb'] = r['#Pdb'] or r['Name']; r['Mutation(s)_cleaned'] = ','.join(ast.literal_eval(r['Mutation']))
ours = read(OURS, '\t')
okey = {r['S_id']: ('_'.join(r['sample_id'].split('_')[:3]), r['sample_id'].split('_')[3]) for r in ours}
lab = {r['S_id']: float(r['ddg_label']) for r in ours}

# label recomputed from SKEMPI: RT ln(Kd_mut / Kd_wt) (+ weakens binding), at the entry's own temperature and at 298.15 K
R = 0.0019872041
skl = {}
for r in sk:
    try:
        km, kw = float(r['Affinity_mut_parsed']), float(r['Affinity_wt_parsed'])
        T = float(r['Temperature'].split('(')[0]) if r['Temperature'] else 298.15
    except ValueError:
        continue
    skl.setdefault((r['#Pdb'], r['Mutation(s)_cleaned']), []).append((R * 298.15 * math.log(km / kw), R * T * math.log(km / kw)))

print('## our label vs SKEMPI-recomputed RT ln(Kd_mut/Kd_wt)')
a = np.array([lab[s] for s, k in okey.items() if k in skl]); b298 = np.array([np.mean([x[0] for x in skl[k]]) for s, k in okey.items() if k in skl]); bT = np.array([np.mean([x[1] for x in skl[k]]) for s, k in okey.items() if k in skl])
print('   n=%d | corr(our, skempi@298.15K) %.4f, max|diff| %.4f | corr(our, skempi@own T) %.4f, max|diff| %.4f' % (len(a), np.corrcoef(a, b298)[0, 1], np.abs(a - b298).max(), np.corrcoef(a, bT)[0, 1], np.abs(a - bT).max()))

print('\n## file ddG vs our label on matched single keys (is the file the same quantity, flipped?)')
for name, rows in (('Flex ddG', fx), ('FoldX', fo), ('StaB-ddG', st)):
    first = {}
    for r in rows:
        k = (r['#Pdb'], r['Mutation(s)_cleaned'])
        if ',' not in k[1] and k not in first: first[k] = float(r['ddG'])
    ids = [s for s, k in okey.items() if k in first]
    y = np.array([lab[s] for s in ids]); f = np.array([first[okey[s]] for s in ids])
    print('   %-9s n=%d | corr(our, file) %+.4f | max|our + file| %.4f | median|our + file| %.5f | mean our %+.3f, mean file %+.3f' % (name, len(ids), np.corrcoef(y, f)[0, 1], np.abs(y + f).max(), np.median(np.abs(y + f)), y.mean(), f.mean()))

print('\n## each file\'s own prediction vs its own ddG label (their rows, single only): sign of the correlation')
for name, rows in (('Flex ddG', fx), ('FoldX', fo), ('StaB-ddG', st)):
    s = [r for r in rows if ',' not in r['Mutation(s)_cleaned']]
    p = np.array([float(r['ddG_pred']) for r in s]); l = np.array([float(r['ddG']) for r in s])
    print('   %-9s n=%d | Spearman(pred, file ddG) %+.3f | Pearson %+.3f' % (name, len(s), spear(p, l), np.corrcoef(p, l)[0, 1]))
