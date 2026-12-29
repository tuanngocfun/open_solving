from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
from math import gcd,lcm
from pathlib import Path
import json,os
repo=Path(os.environ['ERDOS_REPO_DIR'])
tsv=next(repo.glob('erdos-203/astra63-frontier/waves48-63-audit-notes/wave77/review/tail/capacity-1024.tsv'))
data={(int(q),int(k)):(int(c),int(nz)) for q,k,c,nz in map(str.split,tsv.read_text().splitlines())}
def divisors_prime(n):
 out=[];p=2
 while p*p<=n:
  if n%p==0:
   j=1
   while n%p==0:n//=p;j*=p
   out.append((p,j))
  p+=1
 if n>1:out.append((n,n))
 return out
def prime(n):return n>1 and all(n%d for d in range(2,1+__import__('math').isqrt(n)))
def cap(e,prim):
 g=gcd(2**e-1,3**e-1)
 if prim:
  bad=1
  for p,_ in divisors_prime(e):bad=lcm(bad,gcd(g,gcd(2**(e//p)-1,3**(e//p)-1)))
  while (h:=gcd(g,bad))!=1:g//=h
 step=lcm(2,e);i=1;n=0
 while 1+step*i<=g:
  p=1+step*i
  if not prim or prime(p):g//=p;n+=1
  i+=1
 return n
def penalty(cut,d):return F(1,cut)-F(1,((cut+d-1)//d)*d)
def bound(cut,off):
 x=(12-off)*cut; k=-(-x.numerator//x.denominator)
 return dict(K=k,margin=str(12-off-F(k-1,cut)))
def valid_set(cut,atoms):
 for i in range(2,len(atoms)+1):
  for s in combinations(atoms,i):
   if penalty(cut,lcm(*s)) < sum(map(lambda d:penalty(cut,d),s),F(0)):return False
 return True
def maximize(cut,caps,atoms):
 # Each distinct atom divides disjoint low slots except small shared primes;
 # optimize connected groups independently when possible.
 if not valid_set(cut,atoms):raise ValueError((cut,atoms))
 var=[k for k in caps if any(k%d==0 for d in atoms)]
 fixed=sum((caps[k]*(F(1,k)-F(1,cut)) for k in caps if k not in var),F(0))
 if all(sum(k%d==0 for d in atoms)<=1 for k in var):
  best=fixed
  for d in atoms:
   ks=[k for k in var if k%d==0]
   best+=max(sum((c*(F(1,k)-F(1,cut)) for k,c in zip(ks,cs)),F(0))- (max(d-sum(cs),0) if sum(cs) else 0)*penalty(cut,d) for cs in product(*(range(caps[k]+1) for k in ks)))
  return bound(cut,best)
 best=None
 for cs in product(*(range(caps[k]+1) for k in var)):
  counts=dict(zip(var,cs)); raw=fixed+sum((c*(F(1,k)-F(1,cut)) for k,c in counts.items()),F(0))
  pens=0
  for d in atoms:
   n=sum(c for k,c in counts.items() if k%d==0)
   if n:pens+=max(d-n,0)*penalty(cut,d)
  off=raw-pens
  if best is None or off>best:best=off
 return bound(cut,best)
@lru_cache(None)
def compatible_subsets(cut,atoms):
 # downward-closed enumeration, check exact costs of every subset
 valid=[()]
 for d in atoms:
  extra=[]
  for s in valid:
   t=s+(d,)
   if valid_set(cut,t):extra.append(t)
  valid+=extra
 return valid
def extended(cut,caps):
 best=None
 for cc in product(*(range(c+1) for c in caps.values())):
  lc={k:c for k,c in zip(caps,cc) if c}
  powers={}
  for k in lc:
   for p,d in divisors_prime(k):powers[p]=max(d,powers.get(p,1))
  req={}
  for p,d in powers.items():
   n=sum(c for k,c in lc.items() if k%d==0)
   # maximal power at least d: at least p tail-or-low slots divisible by d,
   # even if actual global maximal power increases.
   if n<p and penalty(cut,d):req[d]=(p-n)*penalty(cut,d)
  pbest=max(sum((req[d] for d in s),F(0)) for s in compatible_subsets(cut,tuple(sorted(req))))
  off=sum((c*(F(1,k)-F(1,cut)) for k,c in lc.items()),F(0))-pbest
  if best is None or off>best[0]:best=(off,lc,pbest)
 return bound(cut,best[0])|{'best_low':best[1],'penalty':str(best[2]),'choices':__import__('math').prod(c+1 for c in caps.values())}
result={}
for cut,prim,atoms in [(91,False,(11,17,19,23,41,43,47)),(91,True,(5,11,41,47)),(123,False,(13,17,19,23,29,43,47,53)),(123,True,(11,13,17,19,47))]:
 caps={2:1,42:1,47:1}
 for k in range(59,cut):
  c=cap(169*k,prim)
  if prim and c!=data[(13,k)][0]:raise ValueError((k,c,data[(13,k)]))
  if c:caps[k]=c
 result[f'{cut}_{prim}']=maximize(cut,caps,atoms)
 if prim:result[f'{cut}_{prim}_power_extension']=extended(cut,caps)
w=Counter({int(k):v for k,v in json.loads(Path(__file__).with_name('live.json').read_text())['w32_summary']['unfilt']['w80_witness_at_k_minus_1'].items()})
power={}
for k in w:
 for p,d in divisors_prime(k):power[p]=max(d,power.get(p,1))
for p,d in power.items():
 if sum(c for k,c in w.items() if k%d==0)<p:raise ValueError('witness')
mass=sum((F(c,k) for k,c in w.items()),F(0))
result['width32_witness']={'slots':sum(w.values()),'mass':str(mass),'gap':str(12-mass),'next_mass':str(mass+F(1,91)),'power_defects':0}
print(json.dumps(result,sort_keys=True))
