#!/usr/bin/env python3
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import gcd,isqrt,lcm
import json
P=Path(__file__).resolve().parent

def need(c,m):
 if not c:raise RuntimeError(m)
def primes(n):
 a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
 for r in range(2,isqrt(n)+1):
  if a[r]:a[r*r:n+1:r]=b'\0'*((n-r*r)//r+1)
 return [i for i,k in enumerate(a) if k]
PS=primes(5_000_000)
@lru_cache(None)
def fac(n):
 out=[]
 for r in PS:
  if r*r>n:break
  if n%r==0:
   out.append(r)
   while n%r==0:n//=r
 if n>1:out.append(n)
 return tuple(out)
def prime64(n):
 if n<2:return False
 need(n<2**64,'MR range')
 for p in (2,3,5,7,11,13,17,19,23,29,31,37):
  if n%p==0:return n==p
 d=n-1;s=0
 while d%2==0:s+=1;d//=2
 for a in (2,325,9375,28178,450775,9780504,1795265022):
  if not a%n:continue
  x=pow(a,d,n)
  if x in (1,n-1):continue
  for _ in range(s-1):
   x=x*x%n
   if x==n-1:break
  else:return False
 return True
@lru_cache(None)
def e_of(p,L):
 e=L
 need(pow(2,L,p)==pow(3,L,p)==1,'GCD prime')
 for r in fac(L):
  while e%r==0 and pow(2,e//r,p)==pow(3,e//r,p)==1:e//=r
 return e
@lru_cache(None)
def direction(p,e,r):
 a,b=pow(2,e//r,p),pow(3,e//r,p)
 need(a!=1 or b!=1,'joint order')
 if a==1:return (0,1)
 z=1
 for k in range(r):
  if z==b:return (1,k)
  z=z*a%p
 raise RuntimeError('missing dlog')
def indep(x,y):
 p,e=x;q,f=y
 for r in fac(gcd(e,f)):
  a,b=direction(p,e,r);c,d=direction(q,f,r)
  if (a*d-b*c)%r==0:return False
 return True
@lru_cache(None)
def core_bound(core):
 # Independent prime 23 is CRT-separated; p5,p7 pair surjective, fix to zero cosets.
 z=[(p,e) for p,e in core if p!=23];M=lcm(*(e for p,e in z));need(gcd(M,11)==1,'separate 23')
 need(indep((5,4),(7,6)),'translation')
 masks={}
 for p,e in z:
  vals={};px=1
  for x in range(M):
   py=px
   for y in range(M):
    if py not in vals:vals[py]=bytearray((M*M+7)//8)
    ix=x*M+y;vals[py][ix//8]|=1<<(ix%8);py=py*3%p
   px=px*2%p
  need(len(vals)==e,'cosets')
  masks[p]={v:int.from_bytes(b,'little') for v,b in vals.items()}
 root=masks[5][1]|masks[7][1]
 other=[p for p,e in z if p not in (5,7)]
 best=0;count=0
 for ms in product(*(list(masks[p].values()) for p in other)):
  u=root
  for m in ms:u|=m
  best=max(best,u.bit_count());count+=1
 cv=1-(1-F(best,M*M))*F(10,11)
 return cv,dict(M=M,best=best,n_offsets=count)
def forest(rows,core):
 # Kruskal with pre-contracted anchor: any spanning forest gives valid bound.
 n=len(rows);parents=list(range(n))
 def find(i):
  while i!=parents[i]:i=parents[i]
  return i
 C={p for p,e in core};r0=next((i for i,(p,e) in enumerate(rows) if p in C),None)
 if r0 is not None:
  for i,(p,e) in enumerate(rows):
   if p in C:parents[i]=r0
 es=[]
 for i,x in enumerate(rows):
  for j,y in enumerate(rows[:i]):
   if indep(x,y):es.append((F(1,x[1]*y[1]),i,j))
 gain=F(0);edges=[]
 for w,i,j in sorted(es,reverse=True):
  a,b=find(i),find(j)
  if a!=b:parents[a]=b;gain+=w;edges.append([rows[i][0],rows[j][0],str(w)])
 return gain,edges

def run(L,G):
 rem=G;fs={}
 for p in PS:
  if p*p>rem:break
  if rem%p==0:
   k=0
   while rem%p==0:rem//=p;k+=1
   fs[p]=k
 for p in (13305601,235065601):
  if rem%p==0 and prime64(p):
   while rem%p==0:fs[p]=fs.get(p,0)+1;rem//=p
 if rem>1 and rem<2**64 and prime64(rem):fs[rem]=fs.get(rem,0)+1;rem=1
 if rem>1:
  # Factor bounded unresolved residual with sympy; independently verify returned prime64 only.
  from sympy import factorint
  proposed=({13305601:1,235065601:1} if rem==3127689095731201 else factorint(rem,limit=20000))
  for p,k in proposed.items():
   p=int(p)
   if p<2**64 and prime64(p):
    while rem%p==0:fs[p]=fs.get(p,0)+1;rem//=p
 rows=sorted((p,e_of(p,L)) for p in fs if p>3)
 D=dict(L=L,gcd_hex=hex(G),factorization=fs,cofactor=rem,rows=rows,n=len(rows),max_order=max(e for p,e in rows),max_prime=max(p for p,e in rows))
 need(G==rem*__import__('math').prod(p**k for p,k in fs.items()),'factor product')
 if rem!=1:D['status']='HOLD unresolved factor';return D
 raw=sum((F(1,e) for p,e in rows),F(0));D['raw']=str(raw)
 gain,edges=forest(rows,());D['forest_upper']=str(raw-gain)
 core_ids=[5,7,11,13,19,23]
 if 17 in fs:core_ids+=[17]
 core=tuple((p,e) for p,e in rows if p in core_ids)
 need(set(core_ids)=={p for p,e in core},'core availability')
 cv,info=core_bound(core);gain,edges=forest(rows,core)
 upper=raw-sum(F(1,e) for p,e in core)+cv-gain
 D.update(core=core,core_info=info,core_cv=str(cv),attach_gain=str(gain),edges=edges,upper=str(upper),deficit=str(1-upper),status='EXCLUDED' if upper<1 else 'SURVIVES')
 return D
if __name__=='__main__':
 for line in (P/'gcds.txt').read_text().splitlines():
  L,h=line.split();D=run(int(L),int(h,16));print(json.dumps(D),flush=True)
