#!/usr/bin/env python3
"""Independent cross-join and direct Counter recomputation on translated tight grids."""
from math import prod,isqrt
from collections import Counter
from itertools import product
from pathlib import Path
import json,sys
def check(ok,label):
    if not ok: raise ValueError(label)
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]
packet=next((root/'input').glob('*/w102_beyond_ge100_hard_certificates.json'))
rows=json.loads(packet.read_text())['certificates']
gcd_rows=[json.loads(l) for l in (root/'review/gcd/gcd_results.jsonl').read_text().splitlines()]
fan_rows=json.loads((root/'review/fan/independent_fan_results.json').read_text())['rows']
def by_id(rs):
    idx={r['L']:r for r in rs}
    check(len(idx)==len(rs), "duplicate period")
    return idx
D,G,F=map(by_id,[rows,gcd_rows,fan_rows])
check(D.keys()==G.keys()==F.keys() and len(D)==32, 'non-bijective cohort')
for L,r in D.items():
    g,f=G[L],F[L]
    factors=r['factors']
    ps={x['p'] for x in factors}
    check(L>11000000 and type(L) is int, 'out of scope')
    check(len(ps)==len(factors)==r['prime_count']==f['prime_count'], 'factor tally')
    check(len(set(r['centers']))==r['width']==f['width'] and set(r['centers'])<=ps,'center mismatch')
    check(prod(x['p']**x['v'] for x in factors).bit_length()==g['bit_length']==r['gcd_bit_length'] and g['full_equality'] is True,'GCD mismatch')
    check(r['n']==f['n'] and r['margin']==f['margin']==r['n']-r['B_direct']>0,'margin mismatch')
    check(r['B_direct']==f['B_direct']==r['B_from_dp']==f['H']-r['min_cost_dp'],'bound mismatch')
    check(r['strict_ok'] is True and f['min_cost_dp']==r['min_cost_dp'],'DP mismatch')
tight=sorted(rows,key=lambda r:r['margin'])[:2]
out=[]
for row in tight:
    n=row['n'];side=isqrt(n)+1; ps=[x['p'] for x in row['factors']]; C=row['centers']
    coords=[(i//side+1,i%side+1) for i in range(n)]
    residues={p:[pow(2,a,p)*pow(3,b,p)%p for a,b in coords] for p in ps}
    choices=[sorted(set(residues[p]))+[0] for p in C] # 0 absent as all residues are units
    H=sum(max(Counter(v).values()) for v in residues.values())
    best=-1;states=0
    for cs in product(*choices):
        tail=[i for i in range(n) if all(residues[p][i]!=c for p,c in zip(C,cs))]
        score=n-len(tail)
        for p in ps:
            if p not in C:
                score+=max(Counter(residues[p][i] for i in tail).values(),default=0)
        best=max(best,score);states+=1
    check(best==row['B_direct'] and n-best==row['margin'],'direct Counter mismatch')
    out.append(dict(L=row['L'],n=n,H=H,B=best,margin=n-best,states=states))
print(json.dumps(dict(status='PASS_SCOPED',joined_ids=len(D),positive_margins=[min(r['margin'] for r in rows),max(r['margin'] for r in rows)],tight_checks=out),indent=2))
