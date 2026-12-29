#!/usr/bin/env python3
'''Independent width128 verification: exact best bound, descending raw-mass pruning.'''
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import math,sys,json
base=Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
rows=[tuple(map(int,x.split())) for x in (base/'wave77/review/tail/capacity-1024.tsv').read_text().splitlines()]
ks=sorted([2,42,47]+[k for q,k,c,nz in rows if q==13 and 59<=k<187 and c])
if len(ks)!=18 or any(c!=1 for q,k,c,nz in rows if q==13 and 59<=k<187 and c):
    raise ValueError('unexpected size/low cap')
C=187
primes=[p for p in range(2,C) if all(p%d for d in range(2,math.isqrt(p)+1))]
atom={}
for p in primes:
    d=p
    while d<C:
        b=sum(1<<i for i,k in enumerate(ks) if k%d==0)
        if b:atom[d]=(p,b)
        d*=p
@lru_cache(None)
def h(d):return F(1,C)-F(1,((C+d-1)//d)*d)
@lru_cache(None)
def safe(J):
    return all(h(math.prod(sub))>=sum(map(h,sub)) for r in range(2,len(J)+1) for sub in combinations(J,r))
u=[F(1,k)-F(1,C) for k in ks]
scale=math.lcm(*(x.denominator for x in u),*(h(d).denominator for d in atom))
weights=[int(scale*x) for x in u]
debits={d:int(scale*h(d)) for d in atom}
raw=[0]*(1<<len(ks))
for mask in range(1,len(raw)):
    lsb=mask&-mask
    raw[mask]=raw[mask^lsb]+weights[lsb.bit_length()-1]
best=-1
bestmask=0
bestJ=()
evaluated=0
for mask in sorted(range(len(raw)),key=raw.__getitem__,reverse=True):
    if raw[mask]<=best: break
    evaluated+=1
    mx={}
    for d,(p,b) in atom.items():
        if mask&b: mx[p]=max(mx.get(p,0),d)
    demand={d:max(0,p-(mask&atom[d][1]).bit_count())*debits[d] for p,d in mx.items()}
    active=tuple(d for d in sorted(demand) if demand[d])
    # Recursive top-weight search independently selects compatible subsets.
    best_debit=0
    use=()
    def search(pos,J,score):
        global best_debit,use
        if score>best_debit:best_debit,use=score,J
        if score+sum(demand[d] for d in active[pos:])<=best_debit:return
        for i in range(pos,len(active)):
            K=J+(active[i],)
            if safe(K):search(i+1,K,score+demand[active[i]])
    search(0,(),0)
    val=raw[mask]-best_debit
    if val>best:best,bestmask,bestJ=val,mask,use
off=F(best,scale)
gap=12-off-F(2135,C)
out=dict(choices=len(raw),evaluated=evaluated,low_slots=ks,safe_atoms_at_max=bestJ,maximizing_low=[k for i,k in enumerate(ks) if bestmask>>i&1],offset=str(off),deficit_at_2135=str(gap),K_min=math.ceil((12-off)*C))
print(json.dumps(out,indent=2))
if off!=F(7932978877,13676562900) or gap!=F(38921423,13676562900):raise ValueError('mismatch')
