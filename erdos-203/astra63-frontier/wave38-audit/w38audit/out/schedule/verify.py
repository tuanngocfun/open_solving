#!/usr/bin/env python3
"""Exact replay of all selected per-prime deltas; no discovery or float."""
import json,runpy
from math import isqrt, factorial, comb
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
x=runpy.run_path(str(HERE/'prior_reprice.py'))
globals().update({k:v for k,v in x.items() if not k.startswith('__')})
X=50_000_000
def eq(a,b,k):
 if a!=b:raise ValueError(f'{k}: {a}!={b}')
def up(n,d):return -(-n//d)
j=json.loads((HERE/'perprime_ledger.json').read_text())
rows=j['rows']; dmap={r['q']:F(r['delta']) for r in rows}
data=load_mid_rows(load_rows())
SIEVE=bytearray(b'\1')*(X+1); SIEVE[:2]=b'\0\0'
for q in range(2,isqrt(X)+1):
 if SIEVE[q]:SIEVE[q*q::q]=b'\0'*((X-q*q)//q+1)
Q=[q for q in range(211,END) if SIEVE[q]]
eq(len(dmap),1726,'distinct stages');eq([r['q'] for r in rows],Q,'prime bijection')
eq(sum(SIEVE),3001134,'complete prime count')
oldlo=newhi=S;oldsum=newsum=incsum=0;i=0;raw=0
ds=F(37,100);Ds=1/(1-ds);k=5
if not k>=3*Ds or comb(k,2)<2*Ds:raise ValueError('binomial majorant')
for q in range(5,X+1):
 if not SIEVE[q]:continue
 p2=(q-1)**2
 if q<END:
  d=dmap.get(q,DOLD)
  if q>=211:
   r=rows[i];i+=1
   eq(F(r['delta']),d,'delta');eq(r['q'],q,'q')
   if not DOLD<=d<F(1,2):raise ValueError('delta domain')
   eq(r['old_product_lower_S'],oldlo,'old product')
   eq(r['new_product_upper_S'],newhi,'new product')
   rc=CEFF*WHEEL101*F(1,p2)
   inc=ceil((newhi-oldlo)*rc)
   eq(r['positive_increment_S'],inc,'increment')
   m,old=data[q];eq(r['old_stage_S'],old,'old charge')
   eq(r['old_moment_S'],m,'old moment')
   # Independent local coefficient enumeration on all n=2..2q+2.
   if q<500:
    C=max((F(n)-q*d)*q/(2*(1-d)*comb(n,2)) for n in range(2,2*q+3))
   else:C=1/(4*d*(1-d))
   eq(C,F(r['new_charge']),'new local coefficient')
   new=ceil((m+inc)*C);eq(new,r['new_stage_S'],'new charge')
   oldsum+=old;newsum+=new;incsum+=inc
  oldlo=floor(oldlo*(1+F(20,17)*F(3*q-1,p2)))
  newhi=ceil(newhi*(1+F(3*q-1,p2)/(1-d)))
 else:
  raw+=up(newhi,p2)
  n,d=Ds.numerator,Ds.denominator; den=d*p2
  newhi=up(newhi*(den+n*(3*q-1)),den)
if not 11**17<X*4**17:raise ValueError('log X lower bound')
integral=sum(F(factorial(k)//factorial(k-t),17**t) for t in range(k+1))/X
rem=ceil(newhi*F(579,577)**k*F(X,X-1)**2*integral)
suffix=ceil(CEFF*WHEEL101*R*F(raw+rem)/(4*ds*(1-ds)))
glob=GLOBAL-oldsum-OLD_SUFFIX+newsum+suffix
eq(i,1726,'row count')
eq(oldsum,j['oldstage'],'old sum')
eq(newsum,j['finite'],'finite')
eq(incsum,j['inc'],'increment sum')
eq(raw,j['suffix']['raw'],'raw')
eq(rem,j['suffix']['remainder'],'infinite remainder')
eq(newhi,j['suffix']['product_end'],'final product')
eq(suffix,j['suffix']['charge'],'suffix')
eq(glob,j['global_conditional'],'global')
eq(glob,2100755294792011574053623,'W35 reported global')
print(json.dumps(dict(status='PASS conditional arithmetic under inherited positive envelope',stages=i,primes=sum(SIEVE),old=oldsum,finite=newsum,inc=incsum,raw=raw,remainder=rem,suffix=suffix,global_conditional=glob,delta_suffix=str(ds),k=k)))
