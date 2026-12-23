#!/usr/bin/env python3
"""Independent checked exact certificates: no residual factors needed."""
from math import gcd,lcm,isqrt
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import json,random
H=Path(__file__).resolve().parent; BASE=H.parent
def req(b,m):
 if not b: raise RuntimeError(m)
@lru_cache(None)
def divisors(n):
 return tuple(sorted({z for d in range(1,isqrt(n)+1) if n%d==0 for z in (d,n//d)}))
@lru_cache(None)
def isprime(n): return n>1 and all(n%d for d in range(2,isqrt(n)+1))
@lru_cache(None)
def primef(n): return tuple(d for d in divisors(n) if isprime(d))
@lru_cache(None)
def nullvec(p,f,q):
 a,b=pow(2,f//q,p),pow(3,f//q,p)
 req(a!=1 or b!=1,'primitive anchor')
 for u,v in [(1,v) for v in range(q)]+[(0,1)]:
  if pow(a,u,p)*pow(b,v,p)%p==1:return u,v
 raise RuntimeError('kernel vector')
def independent(p,e,s,f):
 for q in primef(gcd(e,f)):
  u,v=nullvec(s,f,q)
  if pow(2,u*e//q,p)*pow(3,v*e//q,p)%p==1:return False
 return True
def saturate(n,b):return gcd(n,pow(b,n.bit_length(),n))
def split(n,e,s,f):
 z=1
 for q in primef(gcd(e,f)):
  u,v=nullvec(s,f,q)
  a=pow(2,u*(e//q),n)*pow(3,v*(e//q),n)%n
  z*=gcd(n,a-1)
 bad=saturate(n,z);good=n//bad
 req(gcd(good,bad)==1 and good*bad==n,'partition')
 return good,bad
def cap(n,e,C):
 d=lcm(2,e); i=(C-1)//d+1; k=0; prod_n=1
 while prod_n*(1+d*i)<=n:prod_n*=1+d*i;i+=1;k+=1
 return k
@lru_cache(None)
def core_max(core):
 rows=dict(core);M=lcm(*(e for p,e in core if p!=23))
 req(rows[23]==11 and gcd(M,11)==1,'core 23 disjoint')
 req(independent(5,rows[5],7,rows[7]),'translation')
 masks={}
 for p,e in core:
  if p==23:continue
  # Enumerate affine character using multiplicative generator of its image.
  g=next((pow(2,i,p)*pow(3,j,p)%p for i in range(e) for j in range(e)
     if all(pow(pow(2,i,p)*pow(3,j,p)%p,e//r,p)!=1 for r in primef(e))),None)
  req(g is not None,'generator')
  vals=[1]
  for j in range(e-1):vals.append(vals[-1]*g%p)
  a,b=vals.index(2),vals.index(3)
  arr=[bytearray((M*M+7)//8) for _ in range(e)]
  for x in range(M):
   for y in range(M):
    t=(a*x+b*y)%e;k=x*M+y;arr[t][k//8]|=1<<(k%8)
  masks[p]=[int.from_bytes(u,'little') for u in arr]
 base=masks[5][0]|masks[7][0];best=0;cnt=0
 for others in product(*(masks[p] for p,e in core if p not in (5,7,23))):
  v=base
  for b in others:v|=b
  best=max(best,v.bit_count());cnt+=1
 return 1-(1-F(best,M*M))*F(10,11),M,best,cnt
def check(R,G,C=1000):
 L=R['L'];rows=dict(R['known_rows']);core=tuple((p,rows[p]) for p in R['core'])
 actual={p for p in range(5,C+1) if isprime(p) and G%p==0}
 req(set(rows)==actual,'known primes')
 for p,e in rows.items():
  req(L%e==0 and pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in primef(e)),'order')
 cu,M,best,cnt=core_max(core);done=set(R['core'])
 for p,r,w in R['known_edges']:
  req(p in done and r in rows and r not in done,'single attach')
  z=F(1,rows[p]*rows[r]) if independent(p,rows[p],r,rows[r]) else F(0)
  req(z==F(w),'known intersection');cu+=F(1,rows[r])-z;done.add(r)
 req(done==set(rows) and cu==F(R['known_upper']),'known cover cap')
 # Compute primitive supports sequentially: remove full supports already assigned to proper divisor e'.
 Gs={e:gcd(gcd(G,pow(2,e,G)-1),pow(3,e,G)-1) for e in divisors(L)}
 pri={};unknown={}
 for e,full in Gs.items():
  n=full
  for z,s in pri.items():
   if e%z==0:n//=saturate(n,s)
  pri[e]=n
  for p in rows:n//=saturate(n,p)
  if n>1:unknown[e]=n
 product_support=1
 for n in pri.values(): req(gcd(n,product_support)==1,'primitive disjoint');product_support*=n
 req(saturate(G,product_support)==G,'primitive completeness')
 res={x['e']:x for x in R['residual']};req(set(res)==set(unknown),'unknown orders')
 ub=cu
 for e,n in unknown.items():
  z=res[e];req(int(z['primitive_residue_hex'],16)==n,'residual n')
  remaining=n;charge=F(0);weights=[]
  for s in sorted(rows,key=lambda p:(rows[p],p)):
   good,remaining=split(remaining,e,s,rows[s]);k=cap(good,e,C)
   if k:
    w=F(rows[s]-1,rows[s]*e);charge+=k*w;weights.append([s,k,str(w),str(good)])
   if remaining==1:break
  k=cap(remaining,e,C)
  if k:
   charge+=F(k,e);weights.append([0,k,str(F(1,e)),str(remaining)])
  req(weights==z['weights'],'direction/cap partition exact')
  raw=F(cap(n,e,C),e)
  charge=min(raw,charge)
  req(raw==F(z['raw']) and charge==F(z['upper']),'residual debit')
  ub+=charge
 req(ub==F(R['upper']) and 1-ub==F(R['deficit']) and (ub<1)==R['excluded'],'final upper')
 print(json.dumps(dict(L=L,known=len(rows),residual=len(unknown),core=[M,best,cnt],upper=str(ub),excluded=ub<1)),flush=True)
def stress():
 # Deliberately repeat powers of genuine primes and check distinct-prime upper bound.
 rng=random.Random(8830);count=0;power_partial=0
 pool=[p for p in range(5,2000) if isprime(p)]
 orders={}
 for p in pool:
  e=p-1
  for r in primef(e):
   while e%r==0 and pow(2,e//r,p)==pow(3,e//r,p)==1:e//=r
  orders.setdefault(e,[]).append(p)
 for e,ps in orders.items():
  for _ in range(5):
   chosen=rng.sample(ps,rng.randint(1,len(ps)));vals={p:rng.randint(1,6) for p in chosen}
   n=1
   for p,k in vals.items():n*=p**k
   req(cap(n,e,3)>=len(chosen),'prime power cap')
   s=rng.choice(pool[:20]);f=next(x for x,v in orders.items() if s in v)
   a,b=split(n,e,s,f)
   good=1
   for p,k in vals.items():
    if independent(p,e,s,f):good*=p**k
    else:
     # Raw relation may only divide p once, but saturate must extract full prime power.
     for q in primef(gcd(e,f)):
      u,v=nullvec(s,f,q);w=pow(2,u*(e//q),p**k)*pow(3,v*(e//q),p**k)%(p**k)
      z=gcd(w-1,p**k)
      if 1<z<p**k:power_partial+=1
   req(a==good and a*b==n,'power support')
   count+=1
 print('prime-power stress',count,'full support extraction; partial raw valuations',power_partial,'PASS',flush=True)
if __name__=='__main__':
 stress()
 cached={int(l):int(v,16) for p in ('gcds.txt','gcds_extra.txt') for l,v in (z.split() for z in (BASE/p).read_text().splitlines())}
 records={r['L']:r for p in ('pilot1000.jsonl','pilot_extra.jsonl') for r in map(json.loads,(BASE/p).read_text().splitlines())}
 for line in (H/'fresh_gcd.txt').read_text().splitlines():
  L,v=line.split();L=int(L);g=int(v,16)
  req(g==cached[L],'fresh exact GCD')
  check(records[L],g)
