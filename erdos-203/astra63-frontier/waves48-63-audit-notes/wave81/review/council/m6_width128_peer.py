from fractions import Fraction as F
from pathlib import Path
from math import lcm
from functools import reduce
from itertools import combinations
import json, os
p=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave77/review/tail/capacity-1024.tsv'
cut=187
cap={2:1,42:1,47:1}
for line in p.read_text().splitlines():
 q,k,c,_=map(int,line.split())
 if q==13 and 59<=k<cut and c:cap[k]=c
if not all(c==1 for c in cap.values()):raise ValueError('not singleton caps')
ks=sorted(cap)
def powers(k):
 r={}
 for p in range(2,k+1):
  if k%p:continue
  n=1
  while k%p==0:k//=p;n*=p
  r[p]=n
  if k==1:break
 return r
ps=[powers(k) for k in ks]
ds=sorted(set((p,d) for pp in ps for p,d in pp.items()))
unit={d:F(1,cut)-F(1,((cut+d-1)//d)*d) for p,d in ds}
scale=lcm(cut,*ks,*(v.denominator for v in unit.values()))
weights=[int(scale*(F(1,k)-F(1,cut))) for k in ks]
atoms=[(p,d,sum(1<<i for i,k in enumerate(ks) if k%d==0),int(scale*unit[d])) for p,d in ds]
best=-1; bestmask=0
for mask in range(1<<len(ks)):
 raw=sum(w for i,w in enumerate(weights) if mask>>i&1)
 seen=set();penalty=0
 for p,d,dm,u in reversed(atoms):
  if p in seen or not mask&dm: continue
  seen.add(p)
  penalty=max(penalty,max(0,p-(mask&dm).bit_count())*u)
 off=raw-penalty
 if off>best:best=off;bestmask=mask
f=F(best,scale)
k=(12-f)*cut
lower=-(-k.numerator//k.denominator)
gap=12-F(lower-1,cut)-f
print(json.dumps(dict(cut=cut,low_caps=ks,cases=1<<len(ks),offset=str(f),K_min=lower,deficit=str(gap),maximizing_low=[k for i,k in enumerate(ks) if bestmask>>i&1]),indent=2))
