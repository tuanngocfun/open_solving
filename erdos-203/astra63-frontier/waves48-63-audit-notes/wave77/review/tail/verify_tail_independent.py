#!/usr/bin/env python3
"""Independent width-512/1024 council cross-check using modular GCD and full divisor enumeration."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, prod, lcm
from pathlib import Path
import sys,json

def need(c,msg):
 if not c: raise ValueError(msg)
@lru_cache(None)
def divisors(n):return tuple(sorted({x for d in range(1,isqrt(n)+1) if n%d==0 for x in (d,n//d)}))
@lru_cache(None)
def isp(n):return n>=2 and (n==2 or n%2==1 and all(n%d for d in range(3,isqrt(n)+1,2)))
@lru_cache(None)
def G(e):
 a=(1<<e)-1
 return gcd(a,pow(3,e,a)-1)
def primitive(e):
 g=G(e)
 for d in reversed(divisors(e)[:-1]):
  if g==1:break
  # G(d) mod g, without reconstructing the full G(d).
  common=gcd(g,gcd(pow(2,d,g)-1,pow(3,d,g)-1))
  while common>1:g//=common;common=gcd(g,common)
 return g

def cap(e,g):
 s=lcm(e,2); j=1; c=0; v=1
 while v*(1+s*j)<=g:
  p=1+s*j
  if isp(p):v*=p;c+=1
  j+=1
 need(v<=g < v*(1+s*j),'cap bracket')
 return c

def derive(data,w):
 result=[]; margins=[]; checked=0
 for r in data:
  q,x=r['q'],r['cutoff'];Q=q*q;t=(x+Q-1)//Q; seen={}
  need([e for e,fs in r['orders']]==list(range(Q,x,Q)),'low order census')
  for e,fs in r['orders']:
   need(len({p for p,a in fs})==len(fs) and all(isp(p) and a>0 for p,a in fs),'factor prime/unique')
   need(prod(p**a for p,a in fs)==G(e),'full gcd')
   factors=[]
   for p,a in fs:
    e2=next(d for d in divisors(e) if pow(2,d,p)==1)
    e3=next(d for d in divisors(e) if pow(3,d,p)==1)
    j=lcm(e2,e3)
    if j==e:factors.append(p**a)
    if j%Q==0:
     k=j//Q; a0=pow(2,k*q,p); b0=pow(3,k*q,p)
     if a0!=1 and b0 in (1,a0):seen[p]=k
   need(prod(factors)==primitive(e),'primitive proof check');checked+=1
  caps=[cap(k*Q,primitive(k*Q)) for k in range(t,t+w)]
  weights=sorted(list(seen.values())+[k for k,c in enumerate(caps,t) for _ in range(c)])
  s=sum(map(lambda k:F(1,k),weights),F(0));need(s<q-1,'finite slots cover target: not expected')
  R=(F(q-1)-s)*(t+w);z=(R.numerator+R.denominator-1)//R.denominator
  n=len(weights)+z; gap=F(q-1)-s-F(z-1,t+w)
  need(gap>0 and gap<=F(1,t+w),'strict margin');result.append(n);margins.append(gap)
  print(q,w,n,gap,"cap",sum(caps),flush=True)
 need(checked==192,'exact low count');return result,margins
if __name__=='__main__':
 rows=json.loads(Path(sys.argv[1]).read_text());w=int(sys.argv[2]);res,ms=derive(rows,w)
 if w==512:need(res==[1740,2828,5145,6428,8658,9789],'width512 mismatch')
 print('PASS independently checked exact 192 low orders and width',w, 'bounds',res)
