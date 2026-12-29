"""Independent exact verification of M6 primitive width-64 abstract optimum."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from functools import cache
from math import lcm
import os, json
from pathlib import Path
repo=Path(os.environ['ERDOS_REPO_DIR'])
cap_path=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave77/review/tail/capacity-1024.tsv'
cut=123
cap={2:1,42:1,47:1}
for line in cap_path.read_text().splitlines():
    q,k,c,_=map(int,line.split())
    if q==13 and 59<=k<cut and c: cap[k]=c
def need(ok,msg):
    if not ok: raise ValueError(msg)
need(len(cap)==13 and set(cap.values())=={1},'cap universe')
def factors(k):
    out={}; d=2
    while d*d<=k:
        while k%d==0:
            out[d]=out.get(d,1)*d
            k//=d
        d+=1
    if k>1: out[k]=k
    return out
@cache
def loss(d):return F(1,cut)-F(1,((cut+d-1)//d)*d)
@cache
def admissible(atoms):
    good=[]
    for n in range(len(atoms)+1):
        for group in combinations(atoms,n):
            if all(loss(lcm(*s)) >= sum(map(loss,s),F(0))
                   for r in range(2,n+1) for s in combinations(group,r)):
                good.append(group)
    return good
powers={k:factors(k) for k in cap}
best_safe=None;best_all=None
for bits in product((0,1),repeat=len(cap)):
    low=tuple(k for k,b in zip(cap,bits) if b)
    pp={}
    for k in low:
        for p,d in powers[k].items():pp[p]=max(d,pp.get(p,0))
    demands={d:max(0,p-sum(k%d==0 for k in low))*loss(d) for p,d in pp.items()}
    demands={d:s for d,s in demands.items() if s>0}
    raw=sum((F(1,k)-F(1,cut) for k in low),F(0))
    safe=max(sum((demands[d] for d in group),F(0)) for group in admissible(tuple(sorted(demands))))
    full=sum(demands.values(),F(0))
    for item in [(raw-safe,low,safe)]:
        if best_safe is None or item[0]>best_safe[0]:best_safe=item
    for item in [(raw-full,low,full)]:
        if best_all is None or item[0]>best_all[0]:best_all=item
gaps=[12-F(1411,cut)-x[0] for x in (best_safe,best_all)]
need(gaps==[F(16741,16789500),F(16537,12592125)],'lower/ceiling')
# Explicit equality-at-K witness for abstract relaxation, independent of debit.
w=Counter({2:1,42:1,60:1,72:1,78:1,82:1,100:1,104:1,123:1382,125:5,126:6,130:11})
need(sum(w.values())==1412,'K')
need(all(w[k]<=cap.get(k,0) for k in w if k<cut),'low caps')
pp={}
for k in w:
    for p,d in factors(k).items(): pp[p]=max(pp.get(p,0),d)
rows=[dict(p=p,power=d,count=sum(n for k,n in w.items() if k%d==0)) for p,d in sorted(pp.items())]
need(all(r['count']>=r['p'] for r in rows),'cofactor')
mass=sum((F(n,k) for k,n in w.items()),F(0))
need(mass==F(8063663,671580)>12,'mass')
print(json.dumps(dict(caps=cap,choices=2**len(cap),safe_offset=str(best_safe[0]),full_offset=str(best_all[0]),safe_gap=str(gaps[0]),full_gap=str(gaps[1]),witness=w,cofactor_rows=rows,mass=str(mass),surplus=str(mass-12)),sort_keys=True,indent=2))
