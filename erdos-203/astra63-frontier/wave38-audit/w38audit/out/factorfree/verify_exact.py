#!/usr/bin/env python3
"""Independent exact consumer: direct core enumeration, separate GCD support and product arithmetic.
G_Ls must be direct exact GMP replay (gcd_batch); optional --stdlib for independent full GCD.
"""
from math import gcd,lcm,isqrt
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse,json
HERE=Path(__file__).resolve().parent

def need(b,m):
 if not b:raise ValueError(m)
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
@lru_cache(None)
def ds(n):return sorted({x for d in range(1,isqrt(n)+1) if n%d==0 for x in (d,n//d)})
@lru_cache(None)
def pf(n):return [p for p in ds(n) if prime(p)]
def sat(n,b):
 # exact full prime-power support of b inside n; exponent bit_length >= any valuation.
 return gcd(n,pow(b,n.bit_length(),n))
@lru_cache(None)
def vec(p,e,q):
 a,b=pow(2,e//q,p),pow(3,e//q,p)
 if a==1:
  need(b!=1,'nonminimal');return (0,1)
 for m in range(q):
  if pow(a,m,p)==b:return (1,m)
 raise ValueError('direction')
def rank2(a,b,ea,eb):
 return all((vec(a,ea,q)[0]*vec(b,eb,q)[1]-vec(a,ea,q)[1]*vec(b,eb,q)[0])%q for q in pf(gcd(ea,eb)))
@lru_cache(None)
def core_exact(row):
 rows=dict(row);M=lcm(*(rows[p] for p in rows if p!=23));need(rows[23]==11 and gcd(M,11)==1,'CRT core')
 need(rank2(5,7,rows[5],rows[7]),'joint translation')
 masks={}
 for p,e in rows.items():
  if p==23:continue
  powers2=[pow(2,x,p) for x in range(M)]; powers3=[pow(3,y,p) for y in range(M)]
  keys={};buf=[]
  for i,x in enumerate(powers2):
   for j,y in enumerate(powers3):
    v=x*y%p
    if v not in keys:keys[v]=len(buf);buf.append(bytearray((M*M+7)//8))
    n=i*M+j;buf[keys[v]][n>>3]|=1<<(n&7)
  need(len(buf)==e,'core map range')
  masks[p]=[int.from_bytes(z,'little') for z in buf]
 u=masks[5][0]|masks[7][0];best=0;count=0
 for z in product(*(masks[p] for p in rows if p not in (5,7,23))):
  v=u
  for zz in z:v|=zz
  best=max(best,v.bit_count());count+=1
 return 1-(1-F(best,M*M))*F(10,11),M,best,count

def cap(n,e,cut):
 d=lcm(2,e);P=1;j=(cut-1)//d+1;k=0
 while P*(1+d*j)<=n:P*=1+d*j;k+=1;j+=1
 return k

def check_record(R,G,cut):
 L=R['L'];rows=dict(R['known_rows']);need(len(rows)==len(R['known_rows']),'duplicate p')
 need(set(rows)=={p for p in range(5,cut+1) if G%p==0 and prime(p)},'known census mismatch')
 for p,e in rows.items():need(L%e==0 and pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in pf(e)),'minimal order')
 core=set(R['core']);need(core<=rows.keys() and {5,7,23}<=core,'core')
 cu,M,best,count=core_exact(tuple(sorted((p,rows[p]) for p in core)))
 done=set(core);ku=cu
 for p,r,w in R['known_edges']:
  need(p in done and r not in done and r in rows,'oriented edge')
  q=F(1,rows[p]*rows[r]) if rank2(p,r,rows[p],rows[r]) else F(0)
  need(q==F(w),'edge charge');ku+=F(1,rows[r])-q;done.add(r)
 need(done==rows.keys() and ku==F(R['known_upper']),'known upper')
 # Directly remove lower joint-order prime supports using all proper divisors.
 allg={e:gcd(G,gcd(pow(2,e,G)-1,pow(3,e,G)-1)) for e in ds(L)}
 allp={}
 for e,g in allg.items():
  for t in ds(e)[:-1]:g//=sat(g,allg[t])
  for p in rows:g//=sat(g,p)
  if g>1:allp[e]=g
 actual={r['e']:r for r in R['residual']};need(len(actual)==len(R['residual'])==R['residual_orders'] and actual.keys()==allp.keys(),'residual census')
 upper=ku
 for e,n in allp.items():
  a=actual[e];need(int(a['primitive_residue_hex'],16)==n,'primitive support')
  r=n;weights=[]
  for p in sorted(rows,key=lambda p:(rows[p],p)):
   bad=1
   for q in pf(gcd(e,rows[p])):
    c,d=vec(p,rows[p],q);u=pow(2,e//q,r);v=pow(3,e//q,r)
    # determinant zero iff u^d=v^c in each cyclic group of order q.
    # (c,d)=(0,1) means u=1, correct.
    bad*=gcd(pow(u,d,r)-pow(v,c,r),r)
   b=sat(r,bad);g=r//b;r=b;k=cap(g,e,cut)
   if k:weights.append([p,k,str(F(rows[p]-1,e*rows[p])),str(g)])
   if r==1:break
  k=cap(r,e,cut)
  if k:weights.append([0,k,str(F(1,e)),str(r)])
  need(weights==a['weights'],'grouped capacities')
  raw=F(cap(n,e,cut),e);u=min(raw,sum((k*F(w) for p,k,w,g in weights),F(0)))
  need(str(raw)==a['raw'] and str(u)==a['upper'],'residual charge');upper+=u
 need(upper==F(R['upper']) and 1-upper==F(R['deficit']) and R['excluded']==(upper<1),'final upper')
 return dict(L=L,known=len(rows),residual_orders=len(actual),upper=str(upper),deficit=str(1-upper),core_max=[M,best,count],excluded=upper<1)

def main():
 p=argparse.ArgumentParser();p.add_argument('--stdlib',action='store_true');p.add_argument('--extra',action='store_true');a=p.parse_args()
 Gs={int(l):int(v,16) for l,v in (z.split() for z in (HERE/('gcds_extra.txt' if a.extra else 'gcds.txt')).read_text().splitlines())}
 RR=[json.loads(l) for l in (HERE/('pilot_extra.jsonl' if a.extra else 'pilot1000.jsonl')).read_text().splitlines()]
 need(sorted(Gs)==sorted(r['L'] for r in RR),'period universe')
 for R in RR:
  L=R['L'];G=Gs[L]
  if a.stdlib:need(G==gcd((1<<L)-1,3**L-1),'direct gcd')
  print(json.dumps(check_record(R,G,1000)),flush=True)
 print('PASS: all exact residual-cofactor certificates; G_L input must be direct exact GCD',flush=True)
if __name__=='__main__':main()
