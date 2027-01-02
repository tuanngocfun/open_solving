"""Independent Python full bitmask fan check. Each case has a complete explicit pool.
For singleton or empty residuals, all fibre sizes evaluated by bit intersection,
with safe descending whole-fibre-size pruning.
"""
from pathlib import Path
import itertools,json,collections,time
here=Path(__file__).parent; start=time.monotonic()
Lset=[]; bs={}
for line in (here/'basepool_prior.txt').read_text().splitlines():
 L,n,*p=map(int,line.split());Lset.append(L);bs[L]=set(p)
census=dict(json.loads((here.parent/'k_order/exact_joint_order.json').read_text())['support'])
cases=[(10004400,1000,934),(10004400,1000,935),(10208880,1000,1100),(10462320,500,695),(10462320,500,696),(10462320,1000,1100)]
pools=[bs[L]|{p for p,e in census.items() if p>q and e<=M} for L,q,M in cases]
ps=set.union(*pools); centers=(5,7,11,13); full=(1<<2000)-1
fi={}
# Direct integer powers rather than incremental residue table used by scan.
pts=[2**a*3**b for a in range(40) for b in range(50)]
for p in sorted(ps):
 groups=collections.defaultdict(int)
 for i,x in enumerate(pts):groups[x%p]|=1<<i
 fi[p]=sorted(((m.bit_count(),m) for m in groups.values()),reverse=True)
phase_masks={p:[sum(1<<i for i,x in enumerate(pts) if x%p==r) for r in range(p)] for p in centers}
best=[-1]*len(cases); witness=[None]*len(cases); n=0
leaves=sorted(ps-set(centers))
for rr in itertools.product(*[range(p) for p in centers]):
 # recompute exact phase masks, including unattainable residues
 U=0
 for p,r in zip(centers,rr):
  U|=phase_masks[p][r]
 R=full^U; n+=1; v=[U.bit_count()]*len(cases)
 for p in leaves:
  w=0
  for k,m in fi[p]:
   if k<=w:break
   w=max(w,(m&R).bit_count())
  for j,pool in enumerate(pools):
   if p in pool:v[j]+=w
 for j,z in enumerate(v):
  if z>best[j]:best[j]=z;witness[j]=rr
expected=[1998,2001,1990,1998,2002,1987]
if n!=5005 or best!=expected:raise RuntimeError((n,best,expected))
print(json.dumps({'status':'PASS','center_count':n,'cases':[{'L':L,'qmin':q,'M':M,'B':b,'phase':w,'prime_count':len(P)} for (L,q,M),b,w,P in zip(cases,best,witness,pools)],'seconds':round(time.monotonic()-start,3)},indent=2))
