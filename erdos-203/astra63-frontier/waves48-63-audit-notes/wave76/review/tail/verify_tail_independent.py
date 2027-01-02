#!/usr/bin/env python3
"""Direct integer-power GCD, trial-prime, independent primitive stripping/capacity."""
from math import gcd, isqrt, lcm, prod
from fractions import Fraction as F
from functools import lru_cache
import json, sys
from pathlib import Path

def check(x,msg):
 if not x: raise ValueError(msg)
@lru_cache(None)
def prime(n):
 return n==2 or n>2 and n%2 and all(n%r for r in range(3,isqrt(n)+1,2))
def prdiv(n):
 return [r for r in range(2,n+1) if n%r==0 and prime(r)]
@lru_cache(None)
def G(e): return gcd((1<<e)-1,3**e-1)
def joint(p,e):
 j=e
 for r in prdiv(e):
  while j%r==0 and pow(2,j//r,p)==pow(3,j//r,p)==1: j//=r
 return j
def Gp(e):
 g=G(e)
 # Different implementation: a single gcd against a full valuation saturated product.
 b=prod(G(e//r) for r in prdiv(e))
 return g//gcd(g,pow(b,g.bit_length(),g)) if g>1 else 1

def capacity(e,g,j0=0):
 c=0; v=1; step=1+(e%2)
 j=((j0//step)+1)*step
 while v*(1+e*j)<=g:
  p=1+e*j
  if prime(p):v*=p;c+=1
  j+=step
 return c

def cap_filtered(e,g,limit=128):
 # Strip all prime powers of actual divisors at p=1+e*j, j<=limit.
 # Treat unknown divisors beyond limit conservatively using smallest next prime candidates.
 c=0; step=1+(e%2)
 for j in range(step,limit+1,step):
  p=1+e*j
  if p>g:break
  if g%p==0 and prime(p):
   c+=1
   while g%p==0:g//=p
 return c+capacity(e,g,limit)

def bound(q,low,t,caps):
 w=len(caps); weights=sorted(low+[k for k,c in enumerate(caps,t) for _ in range(c)])
 target=F(q-1); s=F(0); n=0
 for k in weights:
  if s>=target:break
  s+=F(1,k);n+=1
 if s>=target:return n,target-(s-F(1,weights[n-1]))
 N=(target-s)*(t+w)
 n_extra=(N.numerator+N.denominator-1)//N.denominator
 n+=n_extra; gap=target-s-F(n_extra-1,t+w)
 check(gap>0 and target<=s+F(n_extra,t+w),'invalid lower bound')
 return n,gap

def main():
 rows=json.loads(Path(sys.argv[1]).read_text()); W=int(sys.argv[2]) if len(sys.argv)>2 else 128
 exp_cfg=[(5,311),(7,879),(11,2923),(13,9933),(17,12026),(19,14772)]
 check([(r['q'],r['cutoff']) for r in rows]==exp_cfg,'cfg')
 total=0; nprimes=0
 print('Independent replay: full power gcd, trial division, simultaneous order reduction, saturated product primitive part')
 for row in rows:
  q,X=row['q'],row['cutoff'];Q=q*q;t=(X+Q-1)//Q; seen={}
  check([e for e,f in row['orders']]==list(range(Q,X,Q)),'order census')
  for e,fs in row['orders']:
   check(G(e)==prod(p**a for p,a in fs) and len(set(p for p,_ in fs))==len(fs),'factorization')
   check(all(prime(p) and isinstance(a,int) and a>0 for p,a in fs),'prime factor');nprimes+=len(fs)
   check(Gp(e)==prod(p**a for p,a in fs if joint(p,e)==e),'primitive')
   total+=1
   for p,a in fs:
    j=joint(p,e)
    if j%Q:continue
    k=j//Q;a2=pow(2,k*q,p);a3=pow(3,k*q,p)
    # a2 has order q iff nontrivial. slope mod q equals 0 or 1 iff a3 = 1 or a2.
    if a2!=1 and a3 in (1,a2):
     check(seen.get(p,k)==k,'order conflict');seen[p]=k
  low=sorted(seen.values()); plain=[]; pc=[]; filtered=[]; nz=0
  for k in range(t,t+W):
   e=Q*k;g=G(e);gp=Gp(e);nz+=gp>1
   check(g%gp==0,'primitive divides')
   plain.append(capacity(e,g));pc.append(capacity(e,gp));filtered.append(cap_filtered(e,gp))
   check(filtered[-1]<=pc[-1]<=plain[-1],'capacity monotonic')
  for w in [w for w in (32,64,128,256) if w<=W]:
   a,ga=bound(q,low,t,plain[:w]);b,gb=bound(q,low,t,pc[:w]);c,gc=bound(q,low,t,filtered[:w]);print(f'q={q} w={w} G:prime {a} gap={ga}; Gp:prime {b} gap={gb}; Gp:divisor-filtered-{128} {c} gap={gc}',flush=True)
  print(f'  low={sorted(seen.items())} primitive>1={nz}/{W} caps={sum(pc)} filtered={sum(filtered)}',flush=True)
 check(total==192,'192 rows')
 print(f'PASS exact 192/192 factorizations; {nprimes} factor incidences trial-prime',flush=True)
if __name__=='__main__':main()
