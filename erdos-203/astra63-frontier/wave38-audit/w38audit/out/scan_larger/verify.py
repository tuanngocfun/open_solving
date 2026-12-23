#!/usr/bin/env python3
"""Independent exact consumer. gcds_verified.txt must be freshly produced by gcd_batch.cpp."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd,lcm,isqrt,prod
import json,sys
P=Path(__file__).resolve().parent
need=lambda c,m:None if c else (_ for _ in ()).throw(RuntimeError(m))
@lru_cache(None)
def prime(p):
 return p>=2 and all(p%k for k in range(2,isqrt(p)+1))
@lru_cache(None)
def fac(n):
 z=[];k=2
 while k*k<=n:
  if n%k==0:
   z.append(k)
   while n%k==0:n//=k
  k+=1
 if n>1:z.append(n)
 return tuple(z)
@lru_cache(None)
def projection(p,e,r):
 a,b=pow(2,e//r,p),pow(3,e//r,p)
 return {(pow(a,x,p)*pow(b,y,p)%p) for x in range(r) for y in range(r)}
@lru_cache(None)
def independent(p,e,q,f):
 # Direct image size over F_r^2, no choice of primitive gradient.
 for r in fac(gcd(e,f)):
  a,b=pow(2,e//r,p),pow(3,e//r,p)
  c,d=pow(2,f//r,q),pow(3,f//r,q)
  images={(pow(a,x,p)*pow(b,y,p)%p,pow(c,x,q)*pow(d,y,q)%q) for x in range(r) for y in range(r)}
  if len(images)!=r*r:return False
 return True
@lru_cache(None)
def core_max(core):
 M=lcm(*(e for p,e in core if p!=23));need(gcd(11,M)==1,'core CRT')
 need(dict(core)[23]==11 and independent(5,4,7,6),'core root')
 # Compute by independent integer bit construction and translation-normalized masks.
 D={}
 for p,e in core:
  if p==23:continue
  twos=[pow(2,x,p) for x in range(M)];threes=[pow(3,y,p) for y in range(M)]
  vv={}
  for x,a in enumerate(twos):
   for y,b in enumerate(threes):
    v=a*b%p
    if v not in vv:vv[v]=[]
    vv[v].append(x*M+y)
  need(len(vv)==e,'exact selected cosets')
  # sum bits using mutable byte buffer to avoid quadratic big-int overhead.
  zs={}
  for v,ixs in vv.items():
   bb=bytearray((M*M+7)//8)
   for ix in ixs:bb[ix>>3]|=1<<(ix&7)
   zs[v]=int.from_bytes(bb,'little')
  D[p]=zs
 known=D[5][1]|D[7][1];mx=0;n=0
 for masks in product(*(tuple(D[p].values()) for p,e in core if p not in (5,7,23))):
  c=known
  for x in masks:c|=x
  mx=max(mx,c.bit_count());n+=1
 return 1-(1-F(mx,M*M))*F(10,11),(M,mx,n)
def main():
 targets=[int(x) for x in (P/'targets.txt').read_text().splitlines()]
 expected={360360*k for k in range(4,12)}|{166320*k for k in (7,8,9,10,11,12,14,15,16,18,21,24)}|{277200*k for k in (4,5,6,7,8,9,10,12,14)}
 need(targets==sorted(expected) and len(targets)==27,'target schedule')
 gs={int(l.split()[0]):int(l.split()[1],16) for l in (P/'gcds_verified.txt').read_text().splitlines()}
 need(set(gs)==expected,'gcd target bijection')
 cert=[json.loads(x) for x in (P/'results.jsonl').read_text().splitlines()];need([d['L'] for d in cert]==targets,'result bijection')
 for d in cert:
  L=d['L'];g=gs[L];need(g==int(d['gcd_hex'],16),'complete GCD mismatch');fs={int(k):v for k,v in d['factorization'].items()}
  need(prod(p**k for p,k in fs.items())==g and all(k>=1 and prime(p) for p,k in fs.items()) and d['cofactor']==1,'prime census')
  rows=dict(d['rows']);need(set(rows)==set(fs)-{2,3} and len(d['rows'])==len(rows)==d['n'],'prime row bijection')
  for p,e in rows.items():
   need(L%e==0 and pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in fac(e)),'joint order')
  need(max(rows.values())==d['max_order'] and max(rows)==d['max_prime'],'max facts')
  raw=sum(F(1,e) for e in rows.values());need(raw==F(d['raw']),'raw charge')
  core=tuple(tuple(x) for x in d['core']);need(all(rows[p]==e for p,e in core),'core membership');C={p for p,e in core};need(len(C)==len(core),'core duplicates')
  cv,info=core_max(core);need(cv==F(d['core_cv']) and info==(d['core_info']['M'],d['core_info']['best'],d['core_info']['n_offsets']),'core max')
  # Union bound after exact core: contract core as one forest component, each edge adds a valid single overlap debit.
  parent={p:(min(C) if p in C else p) for p in rows}
  def find(p):
   while parent[p]!=p:p=parent[p]
   return p
  gain=F(0)
  for p,q,w in d['edges']:
   w=F(w);need(p in rows and q in rows and independent(p,rows[p],q,rows[q]) and w==F(1,rows[p]*rows[q]),'pair surjectivity')
   a,b=find(p),find(q);need(a!=b,'cycle/double debit');parent[a]=b;gain+=w
  upper=raw-sum(F(1,e) for p,e in core)+cv-gain;need(gain==F(d['attach_gain']) and upper==F(d['upper']) and 1-upper==F(d['deficit']) and upper<1 and d['status']=='EXCLUDED','final')
  print(json.dumps(dict(L=L,n=len(rows),max_order=max(rows.values()),max_prime=max(rows),upper=str(upper),deficit=str(1-upper),status='PASS')),flush=True)
 print('PASS: 27 independent all-index pure finite-period certificates',flush=True)
if __name__=='__main__':main()
