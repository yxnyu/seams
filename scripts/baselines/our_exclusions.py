"""Which SKEMPI single-point variants did OUR pipeline drop, and are those the ones the StaB-ddG files have but we do not?

Runs our own row-level filter (ppi_iface.acquire.skempi.load_skempi, default FilterConfig) on the downloaded skempi_v2.csv, then compares with the 3,945 benchmark samples
and with the single-mutation keys of the three baseline files. Counts only; no card arm is touched.
usage: python scripts/baselines/our_exclusions.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, collections, csv, sys
from pathlib import Path
sys.path.insert(0, str(ROOT / 'src'))
from ppi_iface.acquire.skempi import load_skempi
from ppi_iface.config import FilterConfig

T = str(EXT)
OURS = str(DATA / 'clusters_60pct.tsv')
def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f, delimiter=delim))

entries, ledger = load_skempi(Path(T + '/skempi/skempi_v2.csv'), FilterConfig())
stage1 = {e.sample_id for e in entries}
ours = {r['sample_id'] for r in read(OURS, '\t')}
print('our row-level filter on the downloaded SKEMPI file: %d unique single-point samples pass (the docs say 4,191)' % len(stage1))
print('drop ledger (rows):'); [print('   %-48s %5s' % (r['stage'], r['rows_dropped'])) for r in ledger.as_rows()]
print('benchmark samples: %d | in stage-1 set: %d | benchmark NOT in stage-1 set: %d' % (len(ours), len(ours & stage1), len(ours - stage1)))
print('stage 2 (dropped after the row filter, before the 3,945): %d variants in %d complexes' % (len(stage1 - ours), len({s.rsplit('_', 1)[0] for s in stage1 - ours})))
c2 = collections.Counter(s.rsplit('_', 1)[0] for s in sorted(stage1 - ours)); print('   largest complexes among them:', c2.most_common(8))
whole = [c for c, n in c2.items() if n == sum(1 for s in stage1 if s.rsplit('_', 1)[0] == c)]
print('   complexes lost entirely at stage 2: %d (%d variants)' % (len(whole), sum(c2[c] for c in whole)))

def base_keys(path, stab=False):
    out = set()
    for r in read(path):
        mut = ','.join(ast.literal_eval(r['Mutation'])) if stab else r['Mutation(s)_cleaned']
        if ',' not in mut: out.add(r['#Pdb'] + '_' + mut)
    return out
print('\nbaseline single-mutation variants that are NOT in the 3,945: where do we lose them?')
for name, path, stab in (('Flex ddG', T + '/flexddg/flexddg.csv', False), ('FoldX', T + '/foldx/foldx.csv', False), ('StaB-ddG', T + '/stabddg/StaB-ddG.csv', True)):
    miss = base_keys(path, stab) - ours
    s1 = miss & stage1
    print('   %-9s %3d not in ours: %3d pass our row filter but vanish later (stage 2) | %3d fail our row filter (stage 1)' % (name, len(miss), len(s1), len(miss - stage1)))
