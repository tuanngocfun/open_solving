from pathlib import Path
from itertools import combinations,product
from functools import cache
from fractions import Fraction
from math import lcm
from sympy import factorint
import os
cut=123
repo=Path(os.environ['ERDOS_REPO_DIR'])
path=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave77/review/tail/capacity-1024.tsv'
caps={2:1,42:1,47:1}
for line in path.read_text().splitlines():
 q,k,c,_=map(int,line.split())
 if q==13 and 59<=k<cut and c:caps[k]=c
assert len(caps)==13 and set(caps.values())=={1}
F=Fraction
@cache
def h(d):return F(1,cut)-F(1,((cut+d-1)//d)*d)
@cache
def safe(atoms):
 # all subcollections, independent direct enumeration
 return all(h(lcm(*s))>=sum(map(h,s),F(0)) for n in range(2,len(atoms)+1) for s in combinations(atoms,n))
@cache
def feasible(atoms):
 return tuple(s for n in range(len(atoms)+1) for s in combinations(atoms,n) if safe(s))
fp={k:factorint(k) for k in caps}
best=None
for flags in product((0,1),repeat=len(caps)):
 low=tuple(k for k,f in zip(caps,flags) if f)
 power={}
 for k in low:
  for p,e in fp[k].items():power[p]=max(power.get(p,0),e)
 demand={}
 for p,e in power.items():
  d=int(p**e); count=sum(k%d==0 for k in low)
  if count<p and h(d)>0:demand[d]=(int(p)-count)*h(d)
 debit=max(sum((demand[d] for d in s),F(0)) for s in feasible(tuple(sorted(demand))))
 offset=sum((F(1,k)-F(1,cut) for k in low), F(0))-debit
 if best is None or offset>best[0]:best=(offset,low,debit)
gap=12-F(1411,cut)-best[0]
print(caps,best,gap)
assert gap==F(16741,16789500)
