#!/usr/bin/env python3
"""Independent direct-power-map replay of target-specific overlap and forest arithmetic."""
import math,itertools,json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
D=Path(__file__).resolve().parent
def need(c,msg):
 if not c:raise RuntimeError(msg)
def fac(n):
 out=[]
 k=2
 while k*k<=n:
  if n%k==0:
   out.append(k)
   while n%k==0:n//=k
  k+=1
 if n>1:out.append(n)
 return out
@lru_cache(None)
def values(p,M,a,b):
 return tuple((pow(2,a*x,p)*pow(3,b*y,p))%p for x in range(M) for y in range(M))
def indep(p,e,q,f):
 for r in fac(math.gcd(e,f)):
  # Direct order-r level map: joint image r² iff no common kernel among nonzero points.
  a,b=pow(2,e//r,p),pow(3,e//r,p)
  c,d=pow(2,f//r,q),pow(3,f//r,q)
  # Compare projective kernels by slope, using powers not discrete logs.
  if a==1 and c==1:return False
  if a!=1 and c!=1:
   for j in range(r):
    if pow(a,j,p)==b:break
   need(pow(a,j,p)==b,'kernel slope')
   if pow(c,j,q)==d:return False
 return True
@lru_cache(None)
def extreme(core,M,H,target_mode):
 # H tuple of integer indices computed directly; masks only over its points
 masks=[]
 for p,e in core:
  v=values(p,M,1,1)
  d={}
  for i,j in enumerate(H):
   d[v[j]]=d.get(v[j],0)|(1<<i)
  if len(d)!=e:
   need(target_mode=='min','full core missing value')
   continue
  masks.append(tuple(d.values()))
 if not masks:return F(0)
 masks.sort(key=len)
 first=masks[0][0]
 fix=None
 for i,ms in enumerate(masks[1:],1):
  if all(first&x for x in ms):fix=i;break
 if fix is not None:first|=masks[fix][0]
 others=[m for i,m in enumerate(masks) if i and i!=fix]
 best=len(H) if target_mode=='min' else 0
 for seq in itertools.product(*others):
  v=first
  for x in seq:v|=x
  best=(min if target_mode=='min' else max)(best,v.bit_count())
 return F(best,len(H))
def components(core):
 co=[]
 for z in core:
  row=[z];remain=[]
  for c in co:
   if any(math.gcd(z[1],t[1])>1 for t in c):row+=c
   else:remain.append(c)
  co=remain+[row]
 return [(tuple(c),math.lcm(*(e for p,e in c))) for c in co]
for line in (D/'replay.jsonl').read_text().splitlines()+[(D/'repair7207200.json').read_text()]:
 x=json.loads(line); L=x['L'];core=tuple(tuple(t) for t in x['core'])
 co=components(core); cv=1-math.prod(1-extreme(c,M,tuple(range(M*M)),'max') for c,M in co)
 need(cv==F(x['core_cv']),'cv')
 weights={}; rows=dict(core)
 for p,e,mass,w,profiles in x['profiles']:
  parts=[]
  for c,M in co:
   g=math.gcd(e,M); vals=values(p,M,e//g,e//g)
   H=tuple(i for i,v in enumerate(vals) if v==1)
   need(len(H)*g==M*M,'H size')
   parts.append(extreme(c,M,H,'min'))
  mi=1-math.prod(1-a for a in parts)
  need(mi==F(mass) and mi/e==F(w),'target overlap')
  weights[p]=F(w);rows[p]=e
 # Reconcile with fully audited pool inventory, not arbitrary omitted rows.
 if L==720720:
  z=next(json.loads(r) for r in (D.parent/'anchor/census.jsonl').read_text().splitlines() if json.loads(r)['L']==L)
  pool={p:e for e,p,a,b in z['census']}
 elif L==7207200:
  z=next(json.loads(r) for r in (D.parent/'factorfree/pilot_extra.jsonl').read_text().splitlines() if json.loads(r)['L']==L)
  pool=dict(z['known_rows'])
 else:
  z=next(json.loads(r) for r in (D.parent/'scan_larger/results.jsonl').read_text().splitlines() if json.loads(r)['L']==L)
  pool=dict(z['rows'])
 need(pool==rows,'pool inventory')
 parents={p:p for p in weights};parents['CORE']='CORE'
 def root(p):
  while parents[p]!=p:p=parents[p]
  return p
 gain=F(0)
 for p,q,w in x['edges']:
  need(p in weights and q in parents,'edge endpoint')
  need(root(p)!=root(q),'cycle')
  v=weights[p] if q=='CORE' else F(1,rows[p]*rows[q]) if indep(p,rows[p],q,rows[q]) else F(0)
  need(v==F(w),'edge value')
  parents[root(p)]=root(q);gain+=v
 need(gain==F(x['forest_gain']),'forest gain')
 upper=cv+sum(F(1,rows[p]) for p in weights)-gain
 need(upper==F(x['upper']) and 1-upper==F(x['deficit']) and upper<1,'final')
 if L==7207200:
  resid=F(z['upper'])-F(z['known_upper'])
  need(resid==F(x['residual_upper']) and upper+resid==F(x['combined_upper']) and 1-upper-resid==F(x['combined_deficit']) and upper+resid<1,'combined residual cap')
 print('PASS',L,tuple(p for p,e in core),'targets',len(weights),'bound',upper,'deficit',1-upper,flush=True)
