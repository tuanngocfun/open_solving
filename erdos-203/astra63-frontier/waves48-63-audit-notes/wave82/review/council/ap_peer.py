"""Independent direct witness and enumeration-ledger accounting; no source solver import."""
import json
from pathlib import Path
from itertools import product
from math import comb
here=Path(__file__).resolve().parent
p=json.loads((here.parent/'ap'/'independent_symbolic.json').read_text())
expected={(q,k,r) for q in (13,17,19) for k in range(1,5) if q>max(11,19-2*k,2*k+1) for r in (1,2)}
rows=p['rows']; keys=[(row['q'],row['k'],row['nr']) for row in rows]
if set(keys)!=expected or len(keys)!=len(expected):raise ValueError('configuration groups')
for row in rows:
    q,k,r=(row[v] for v in ('q','k','nr'))
    if row['configs']!=comb(2*q-20,r)*(q-1):raise ValueError('wrong config count')
    wanted=[[['C',9],['C',10],t] for t in range(1,19)] if (q,k,r)==(19,1,2) else []
    if row['sats']!=wanted or row['covers']!=len(wanted):raise ValueError('SAT witness mismatch')
summary={str(r):[sum(row[f] for row in rows if row['nr']==r) for f in ('configs','necessary','covers')] for r in (1,2)}
if summary!={'1':[2040,92,0],'2':[15564,1102,18]}:raise ValueError('summary mismatch')
# Directly construct every claimed residue configuration and test all A x B pairs.
cases=0
for q,r in product((19,23,29,31,101),range(1,4)):
    N=q**r
    slopes={-1+q*i for i in (0,1,2,q-1,q,q+1,q**(r-1)-1)}
    if q==19 and r==2: slopes.update(-1+q*i for i in range(19))
    for m in slopes:
        A=B=set(range(-5,6)); C=set(range(-8,11)); D={-5-5*m,-5-4*m,-4-5*m}
        Am={a%N for a in A};Bm={b%N for b in B};Cm={c%N for c in C};Dm={d%N for d in D}
        if tuple(map(len,(Am,Bm,Cm,Dm))) != (11,11,19,3):raise ValueError('cardinality')
        if {d%q for d in D}!={0,1,q-1}:raise ValueError('D projections')
        if any((a+b)%N not in Cm and (a+m*b)%N not in Dm for a,b in product(Am,Bm)):raise ValueError('cover')
        cases+=1
out={'status':'PASS','ledger_counts':summary,'direct_witness_instances':cases,'all_18_q19_nontrivial_digits_verified':True}
(here/'ap_peer.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
