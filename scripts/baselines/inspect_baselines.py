"""Inspect the four StaB-ddG files (read as DATA only) and align them with our 3,945-variant benchmark.

Read-only; prints structure, duplicates, multi-mutation rows, key coverage against our variants, and the label agreement.
No metric of any card arm is computed here.
usage: python scripts/baselines/inspect_baselines.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, collections, csv
import numpy as np

D = str(EXT)
OURS = str(EXT / 'labels.tsv')

def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=delim))

fx = read(D + '/flexddg/flexddg.csv')
fo = read(D + '/foldx/foldx.csv')
st = read(D + '/stabddg/StaB-ddG.csv')
sk = read(D + '/skempi/skempi_v2.csv', ';')
for r in st:                                   # Mutation is a python-list string, e.g. "['HB8A']"
    r['#Pdb'] = r['#Pdb'] or r['Name']
    r['Mutation(s)_cleaned'] = ','.join(ast.literal_eval(r['Mutation']))

ours = read(OURS, '\t')
okey = {}
for r in ours:
    p = r['sample_id'].split('_')
    okey[r['S_id']] = ('_'.join(p[:3]), p[3])
print('our variants: %d | unique keys: %d' % (len(okey), len(set(okey.values()))))

def summarize(name, rows, label_col='ddG', pred_col='ddG_pred'):
    keys = [(r['#Pdb'], r['Mutation(s)_cleaned']) for r in rows]
    multi = sum(',' in k[1] for k in keys)
    single = [k for k in keys if ',' not in k[1]]
    cnt = collections.Counter(single)
    dup = sum(1 for k, n in cnt.items() if n > 1)
    pred = np.array([float(r[pred_col]) for r in rows]); lab = np.array([float(r[label_col]) for r in rows])
    print('\n## %s: rows %d | multi-mutation rows %d | single rows %d | unique single keys %d | keys with duplicates %d | NaN pred %d'
          % (name, len(rows), multi, len(single), len(cnt), dup, int(np.isnan(pred).sum())))
    print('   pdbs: %d | pred mean %.3f sd %.3f | label mean %.3f sd %.3f' % (len(set(k[0] for k in keys)), np.nanmean(pred), np.nanstd(pred), lab.mean(), lab.std()))
    return cnt

c_fx = summarize('Flex ddG', fx); c_fo = summarize('FoldX (StaB-ddG repo)', fo); c_st = summarize('StaB-ddG', st)

print('\n## SKEMPI v2 file: rows %d | columns of interest: Mutation(s)_PDB / Mutation(s)_cleaned / Hold_out_type' % len(sk))
sk_pdb = {(r['#Pdb'], r['Mutation(s)_PDB']) for r in sk}; sk_cl = {(r['#Pdb'], r['Mutation(s)_cleaned']) for r in sk}
vals = list(okey.values())
print('   our keys found in skempi Mutation(s)_cleaned: %d / %d | in Mutation(s)_PDB: %d / %d' % (sum(v in sk_cl for v in vals), len(vals), sum(v in sk_pdb for v in vals), len(vals)))

print('\n## coverage of OUR 3,945 variants by each baseline file (key = #Pdb + Mutation(s)_cleaned, single mutations)')
cov = {}
for name, cnt in (('Flex ddG', c_fx), ('FoldX', c_fo), ('StaB-ddG', c_st)):
    cov[name] = {s for s, k in okey.items() if k in cnt}
    print('   %-9s %4d / %d  (%.1f %%)' % (name, len(cov[name]), len(okey), 100 * len(cov[name]) / len(okey)))
allthree = cov['Flex ddG'] & cov['FoldX'] & cov['StaB-ddG']
print('   in all three baselines: %d | Flex & FoldX: %d | FoldX & StaB: %d | Flex & StaB: %d' % (
    len(allthree), len(cov['Flex ddG'] & cov['FoldX']), len(cov['FoldX'] & cov['StaB-ddG']), len(cov['Flex ddG'] & cov['StaB-ddG'])))

print('\n## label agreement: our ddg_label vs each file\'s own ddG on matched single keys (first row per key)')
lab_ours = {r['S_id']: float(r['ddg_label']) for r in ours}
for name, rows in (('Flex ddG', fx), ('FoldX', fo), ('StaB-ddG', st)):
    first = {}
    for r in rows:
        k = (r['#Pdb'], r['Mutation(s)_cleaned'])
        if ',' not in k[1] and k not in first: first[k] = float(r['ddG'])
    d = [abs(lab_ours[s] - first[k]) for s, k in okey.items() if k in first]
    print('   %-9s matched %4d | max |diff| %.4f | median |diff| %.5f | share with |diff| > 0.01: %.1f %%' % (name, len(d), max(d), float(np.median(d)), 100 * float(np.mean(np.array(d) > 0.01))))
