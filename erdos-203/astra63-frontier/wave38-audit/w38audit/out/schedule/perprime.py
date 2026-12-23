#!/usr/bin/env python3
import json,runpy,sys
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,factorial,comb
HERE=Path(__file__).resolve().parent
x=runpy.run_path(str(HERE/'prior_reprice.py'))
globals().update({k:v for k,v in x.items() if not k.startswith('__')})
X=50_000_000
Q0=211
Q=[q for q in primes(END-1) if q>=Q0]
R0=load_mid_rows(load_rows())
req(sum(R0[q][1] for q in Q)==980757559243053220517312,'oldsum')
PR={};OLDLO=S;OLDHI=S
for q in primes(END-1):
 if q<5:continue
 if q>=Q0:PR[q]=(OLDLO,OLDHI)
 OLDLO=floor(OLDLO*factor(q,D0));OLDHI=ceil(OLDHI*factor(q,D0))
PSTART=PR[Q0][1]
RC={q:CEFF*WHEEL101/(q-1)**2 for q in Q}
GRID=[F(j,200) for j in range(30,100)]
COL={}
for q in Q:
 for d in GRID:
  f=factor(q,1/(1-d));c=new_charge(q,d)
  COL[q,d]=(f.numerator,f.denominator,c.numerator,c.denominator)
# For any integer k>=max(3,ceil(3D)), F(p,D) <= (1-1/p)^(-k).
# Put z=1/(p-1), F=1+3Dz+2Dz², binomial gap >= (k-3D)z+(C(k,2)-2D)z².
# With W30's inherited explicit RS bound, tail after 50M bounded by:
# P(X)*[(579/577)^k]*[X/(X-1)]²/X * sum (k)_j/17^j (falling factorial).
def suffix(P,ds,ps):
 D=1/(1-ds);k=max(3,ceil(3*D))
 req(k>=3*D and comb(k,2)>=2*D,'binomial')
 dn,dd=D.numerator,D.denominator
 raw=0
 for q in ps:
  p2=(q-1)**2;den=dd*p2
  raw+=(P+p2-1)//p2
  P=(P*(den+dn*(3*q-1))+den-1)//den
 req(11**17<X*4**17,'log X>17')
 integ=sum(F(factorial(k)//factorial(k-j),17**j) for j in range(k+1))/X
 remain=ceil(P*F(579,577)**k*F(X,X-1)**2*integ)
 charge=ceil(CEFF*WHEEL101*R*F(raw+remain)/(4*ds*(1-ds)))
 return dict(charge=charge,raw=raw,remainder=remain,product_end=P,k=k,delta=str(ds))
def stages(ds,detail=False):
 P=PSTART;cost=0;inc_sum=0;rr=[]
 for q in Q:
  d=ds[0 if q<500 else 1 if q<2000 else 2]
  n,dn,cn,cd=COL[q,d]
  rc=RC[q];inc=((P-PR[q][0])*rc.numerator+rc.denominator-1)//rc.denominator
  m,old=R0[q];cost+=((m+inc)*cn+cd-1)//cd
  inc_sum+=inc
  if detail:rr.append(dict(q=q,old_stage_S=old,old_moment_S=m,new_charge=str(F(cn,cd)),old_product_lower_S=PR[q][0],new_product_upper_S=P,positive_increment_S=inc,new_stage_S=((m+inc)*cn+cd-1)//cd))
  P=(P*n+dn-1)//dn
 return cost,P,inc_sum,rr
BASE=GLOBAL-OLD_SUFFIX-sum(R0[q][1] for q in Q)
# Numerical coordinate descent is discovery only. Exact positive increment and 50M
# suffix recurrence verify the selected finite-prime schedule.
d_s=F(37,100)
norm_coef=F(163984993081757135922,S)
n=len(Q)
r=[float(RC[q]) for q in Q]
m=[float(F(R0[q][0],S)-RC[q]*F(PR[q][0],S)) for q in Q]
gf=[[float(F(COL[q,d][0],COL[q,d][1])) for d in GRID] for q in Q]
gc=[[float(F(COL[q,d][2],COL[q,d][3])) for d in GRID] for q in Q]
idx={d:i for i,d in enumerate(GRID)}
start=[idx[F(11,50)] if q<500 else idx[F(57,200)] if q<2000 else idx[F(33,100)] for q in Q]
def discovery(start):
 z=start[:]
 for it in range(25):
  P=float(F(PSTART,S));before=z[:]
  Pj=[]
  for j in range(n):
   Pj.append(P);P*=gf[j][z[j]]
  # reverse sweep: all prefixes unchanged when later positions updated first.
  # Future slope depends only on updated suffix choices.
  a=float(norm_coef)
  for j in range(n-1,-1,-1):
   p=Pj[j]
   z[j]=min(range(len(GRID)),key=lambda t:gc[j][t]*(m[j]+r[j]*p)+a*gf[j][t]*p)
   t=z[j]
   a=gc[j][t]*r[j]+a*gf[j][t]
  # forward sweep: suffix old choices fixed while prefixes are updated.
  aa=[0.0]*(n+1);aa[n]=float(norm_coef)
  for j in range(n-1,-1,-1):
   t=z[j]
   aa[j]=gc[j][t]*r[j]+aa[j+1]*gf[j][t]
  p=float(F(PSTART,S))
  for j in range(n):
   a=aa[j+1]
   z[j]=min(range(len(GRID)),key=lambda t:gc[j][t]*(m[j]+r[j]*p)+a*gf[j][t]*p)
   t=z[j];p*=gf[j][t]
  if z==before:break
 return [GRID[t] for t in z]
def exact(ds):
 P=PSTART;cost=incsum=0;rows=[]
 for q,d in zip(Q,ds):
  n,dn,cn,cd=COL[q,d]
  rc=RC[q];inc=((P-PR[q][0])*rc.numerator+rc.denominator-1)//rc.denominator
  m,old=R0[q];u=((m+inc)*cn+cd-1)//cd
  cost+=u;incsum+=inc
  rows.append(dict(q=q,delta=str(d),old_stage_S=old,old_moment_S=m,new_charge=str(F(cn,cd)),old_product_lower_S=PR[q][0],new_product_upper_S=P,positive_increment_S=inc,new_stage_S=u))
  P=(P*n+dn-1)//dn
 return dict(finite=cost,initial_suffix_product=P,inc=incsum,rows=rows,normalized=BASE+cost+ceil(P*norm_coef))
ds=discovery(start)
res=exact(ds)
print('discovery exact normalized',res['normalized'], 'd_min',min(ds),'d_max',max(ds),flush=True)
ps=[q for q in primes(X) if q>=END]
ss=suffix(res['initial_suffix_product'],d_s,ps)
res.update(suffix=ss,global_conditional=BASE+res['finite']+ss['charge'],oldstage=sum(R0[q][1] for q in Q),old_suffix=OLD_SUFFIX,base=BASE)
(HERE/'perprime_ledger.json').write_text(json.dumps(res,indent=2)+'\n')
print('fresh perprime',json.dumps({k:v for k,v in res.items() if k!='rows'}),flush=True)
