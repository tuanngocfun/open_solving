#!/usr/bin/env python3
"""Exact residual-cofactor cover upper bounds. No residual prime factorization."""
from math import gcd,lcm,isqrt
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json,sys,argparse

def need(b,m):
 if not b:raise ValueError(m)
@lru_cache(None)
def divs(n):
 ds=[d for d in range(1,isqrt(n)+1) if n%d==0];return sorted(set(ds+[n//d for d in ds]))
@lru_cache(None)
def pf(n):
 return [d for d in divs(n)[1:] if len(divs(d))==2]
def strip(n,b):
 while (g:=gcd(n,b))>1:n//=g
 return n

def sieve(n):
 a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
 for p in range(2,isqrt(n)+1):
  if a[p]:a[p*p::p]=b'\0'*(((n-p*p)//p)+1)
 return [p for p in range(5,n+1) if a[p]]
def order(p,L):
 e=L
 for q in pf(e):
  while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
 return e
@lru_cache(None)
def norm(p,e,q):
 a,b=pow(2,e//q,p),pow(3,e//q,p)
 need(a!=1 or b!=1,'minimal order')
 if a==1:return q
 z=1
 for m in range(q):
  if z==b:return m
  z=z*a%p
 raise ValueError('dlog not found')
def dep(p,e,r,f):
 return any(norm(p,e,q)==norm(r,f,q) for q in pf(gcd(e,f)))

def partition_independent(n,e,p,f):
 # Determine prime support of the set of unknown rows NOT independent of anchor p.
 bad=1
 for q in pf(gcd(e,f)):
  m=norm(p,f,q);a,b=pow(2,e//q,n),pow(3,e//q,n)
  d=gcd(a-1,n) if m==q else gcd(pow(a,m,n)-b,n)
  bad=lcm(bad,d)
 # Strip ALL powers of the bad prime supports (not merely d's own valuations).
 good=strip(n,bad)
 return good,n//good

def capacity(n,e,cut):
 # Distinct genuine p are congruent to 1 mod lcm(2,e), and >cut.
 d=lcm(2,e);p=1+d*max(1,(cut+d-1)//d);k=0
 while n>=p:n//=p;k+=1;p+=d
 return k

def known_union(rows):
 active=set(rows);total=sum((F(1,e) for e in rows.values()),F(0));loss=F(0);edges=[]
 for core,ls in (({5,7,11,13,17,19,23},F(0)),({5,7,11,13,19,23},F(0))):
  # exact core maximum from independent finite-grid proof in anchor/PROOF.md
  if core<=active:
   base=F(294900,518400) if 17 in core else F(17220,32400)
   cu=1-(1-base)*F(10,11)
   loss=sum(F(1,rows[p]) for p in core)-cu;done=core.copy();break
 else:
  core={5,7,13,19,23}
  if core<=active:loss=F(145,1188);done=core.copy()
  else:core={5,7,13,23}
  if core<=active and not loss:loss=F(43,396);done=core.copy()
  elif not loss:core={min(active)} if active else set();done=core.copy()
 while len(done)<len(active):
  z,p,r=max((F(0) if dep(p,rows[p],r,rows[r]) else F(1,rows[p]*rows[r]),p,r) for p in done for r in active-done)
  done.add(r);loss+=z;edges.append([p,r,str(z)])
 return total-loss,core,edges

def run(L,G,ps,cut):
 # Full G_L exact is only trusted input; no factoring is necessary.
 es=divs(L); gs={e:gcd(gcd(G,pow(2,e,G)-1),pow(3,e,G)-1) for e in es}
 need(gs[L]==G,'G not valid')
 prim={e:gs[e] for e in es}
 for e in es:
  for q in pf(e):prim[e]=strip(prim[e],gs[e//q])
 rows={p:order(p,L) for p in ps if G%p==0}
 upper_known, core, edges=known_union(rows)
 for p,e in rows.items():
  need(prim[e]%p==0,'known order missing');prim[e]=strip(prim[e],p)
 residual=[];upper=F(upper_known)
 known_sorted=sorted(rows,key=lambda p:(rows[p],p))
 for e,r in prim.items():
  if r==1:continue
  n0=r;caps=0;weights=[]
  # Each unknown prime may attach to easiest known anchor. Full support disjoint.
  for p in known_sorted:
   good,r=partition_independent(r,e,p,rows[p]);n=capacity(good,e,cut)
   if n:weights.append([p,n,str(F(1,e)-F(1,e*rows[p])),str(good)])
   if r==1:break
  n=capacity(r,e,cut)
  if n:weights.append([0,n,str(F(1,e)),str(r)])
  ub=sum((n*F(w) for p,n,w,g in weights),F(0));raw=F(capacity(n0,e,cut),e)
  # choose smaller of valid total estimates, including optional no-attachment
  ub=min(ub,raw);upper+=ub
  residual.append(dict(e=e,primitive_residue_hex=hex(n0),weights=weights,raw=str(raw),upper=str(ub)))
 return dict(L=L,known_rows=sorted(rows.items()),known_upper=str(upper_known),core=sorted(core),known_edges=edges,residual=residual,residual_orders=len(residual),upper=str(upper),deficit=str(1-upper),excluded=upper<1)

def main():
 p=argparse.ArgumentParser();p.add_argument('--gcd-file',required=True);p.add_argument('--cut',type=int,default=1000);p.add_argument('--L',type=int,nargs='*');a=p.parse_args();ps=sieve(a.cut)
 for l,v in (line.split() for line in Path(a.gcd_file).read_text().splitlines()):
  L=int(l)
  if a.L and L not in a.L:continue
  G=int(v,16)
  print(json.dumps(run(L,G,ps,a.cut)),flush=True)
if __name__=='__main__':main()
