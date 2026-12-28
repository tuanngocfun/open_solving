#!/usr/bin/env python3
"""Recompute exact cardinality bounds and deficits from the full GMP census."""
from fractions import Fraction as F
from pathlib import Path
import sys,json

def need(c,msg):
    if not c:raise ValueError(msg)

qs=(5,7,11,13,17,19)
ts=(13,18,25,59,42,41)
# Exactly the previously independently verified low-order sets (see independent-512.log).
low={5:[],7:[],11:[],13:[2,42,47],17:[11,24],19:[]}
data={}
for l in Path(sys.argv[1]).read_text().splitlines():
    q,k,c,nz=map(int,l.split())
    need((q,k) not in data and c>=0 and nz in (0,1) and (nz or c==0),l)
    data[q,k]=c,nz
W=1024
need(set(data)=={(q,k) for q,t in zip(qs,ts) for k in range(t,t+W)},"exact row universe")
orig=json.loads(Path(sys.argv[2]).read_text())
for w in (256,512,1024):
    bounds=[]
    for q,t in zip(qs,ts):
        caps=[data[q,k][0] for k in range(t,t+w)]
        weights=low[q]+[k for k,c in enumerate(caps,t) for _ in range(c)]
        s=sum((F(1,k) for k in weights),F(0))
        T=F(q-1);need(s<T,"finite slots sufficient, not expected")
        r=(T-s)*(t+w);n=(r.numerator+r.denominator-1)//r.denominator
        K=len(weights)+n; gap=T-s-F(n-1,t+w)
        need(0<gap<=F(1,t+w),"strict deficit")
        if w<=512:
            need(K==orig[f'w{w}_gp_prime_bounds'][str(q)] and gap==F(orig[f'w{w}_gp_prime_margins'][str(q)]),"previous width mismatch")
            stats=orig['w512_stats'][str(q)]
            need(sum(caps)==stats[f'total_cap_{w}'] and sum(data[q,k][1] for k in range(t,t+w))==stats[f'prim_gt1_{w}'],"previous stats mismatch")
        print("q",q,"width",w,"K",K,"deficit",gap,"cap",sum(caps),"primitive>1",sum(data[q,k][1] for k in range(t,t+w)),flush=True)
        bounds.append(K)
    print("WIDTH",w,"BOUNDS",bounds)
print("PASS exact 6144 GMP capacity rows; widths 256/512 exact margins match; width 1024 extension")
