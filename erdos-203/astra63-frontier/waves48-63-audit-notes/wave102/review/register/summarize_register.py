import json,pathlib,sys
D=pathlib.Path(__file__).resolve().parent
P=json.loads((D/'register_preflight.json').read_text()); E={r['L']:r for r in P['rows']}
M={}
for f in sorted(D.glob('*results.jsonl')):
    if f.exists():
        for line in f.read_text().splitlines():
            if not line:continue
            r=json.loads(line); L=r['L']
            if L not in E or r['exit_code']!=0 or r['equal'] is not True or r['actual_bits']!=E[L]['product_bits']:raise ValueError(r)
            M[L]=r
out={'status':'PASS' if E.keys()==M.keys() else 'PARTIAL','verified':len(M),'expected':len(E),'pending':sorted(E.keys()-M.keys()),'receipts':sorted(M.values(),key=lambda r:r['L'])}
print(json.dumps(out,indent=2))
