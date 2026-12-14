"""Wrapper: validates a prediction TSV read from stdin for one task batch and stores it. Usage: python3 -I submit.py <batch_name>"""
import sys,json,re,os,time
EXP=os.path.dirname(os.path.abspath(__file__))
name=sys.argv[1]
exp=json.load(open(os.path.join(EXP,'expected.json')))
if name not in exp: print('ERROR unknown batch',name); sys.exit(2)
want=exp[name]
rows={}; errs=[]
for i,l in enumerate(sys.stdin.read().splitlines()):
    l=l.strip()
    if not l or l.startswith('sample_id'): continue
    parts=re.split(r'\t|\s{2,}|,',l)
    parts=[p for p in parts if p!='']
    if len(parts)<2: errs.append(f'line {i+1}: need id and value'); continue
    sid,v=parts[0],parts[1]
    if not re.fullmatch(r'S\d{5}',sid): errs.append(f'line {i+1}: bad id {sid}'); continue
    try: v=float(v)
    except ValueError: errs.append(f'line {i+1}: bad value {v}'); continue
    if sid in rows: errs.append(f'duplicate {sid}'); continue
    rows[sid]=v
miss=[s for s in want if s not in rows]; extra=[s for s in rows if s not in set(want)]
if miss: errs.append(f'missing {len(miss)} ids, e.g. {miss[:5]}')
if extra: errs.append(f'unexpected {len(extra)} ids, e.g. {extra[:5]}')
log=open(os.path.join(EXP,'audit.log'),'a')
if errs:
    log.write(f'{time.strftime("%H:%M:%S")} {name} REJECTED {errs[:3]}\n'); log.close()
    print('REJECTED:'); [print(' ',e) for e in errs[:10]]; sys.exit(1)
with open(os.path.join(EXP,'preds',f'pred__{name}.tsv'),'w') as f:
    f.write('sample_id\tpred_ddg\n'); [f.write(f'{s}\t{rows[s]}\n') for s in want]
log.write(f'{time.strftime("%H:%M:%S")} {name} ACCEPTED {len(rows)} rows\n'); log.close()
print(f'ACCEPTED {name}: {len(rows)} rows')
