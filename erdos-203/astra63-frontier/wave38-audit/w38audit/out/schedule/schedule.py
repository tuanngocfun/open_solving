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
ps=[q for q in primes(X) if q>=END]
print(json.dumps(dict(sieved=len(ps),Q0=Q0,base=BASE)),flush=True)
# normalized charge is ceiled, multiplying by P/S is an upper bound; all P>=S.
suffix_opts=[F(37,100),F(1,3),F(35,100),F(36,100),F(38,100),F(39,100),F(2,5),F(41,100),F(42,100)]
norm=[]
for ds in suffix_opts:
 r=suffix(S,ds,ps);norm.append(r)
 print('normalized',json.dumps(r),flush=True)
# each finite schedule can select smallest normalized coefficient.
norm.sort(key=lambda a:a['charge'])
coef=F(norm[0]['charge'],S)
d_s=F(norm[0]['delta'])
def objective(ds):
 c,P,inc,_=stages(ds)
 return BASE+c+ceil(P*coef)
def optimize(start):
 cur=tuple(start)
 for itr in range(6):
  before=cur
  for i in range(3):
   opts=[]
   for d in GRID:
    q=list(cur);q[i]=d;q=tuple(q)
    opts.append((objective(q),q))
   cur=min(opts)[1]
  if cur==before:break
 return cur
best=min((objective(ds),ds) for ds in [optimize([F(9,40),F(11,40),F(13,40)]),optimize([F(1,4)]*3)])
print('best_normalized',best[0],list(map(str,best[1])),d_s,flush=True)
c,P,inc,rr=stages(best[1],True)
ss=suffix(P,d_s,ps)
g=BASE+c+ss['charge']
res=dict(delta=list(map(str,best[1])),delta_suffix=str(d_s),k=ss['k'],oldstage=sum(R0[q][1] for q in Q),newstage=c,positive_increment=inc,old_suffix=OLD_SUFFIX,new_suffix=ss['charge'],global_conditional=g,raw_suffix=ss['raw'],remainder=ss['remainder'],product_end=ss['product_end'],rows=rr)
(HERE/'fresh_ledger.json').write_text(json.dumps(res,indent=2)+'\n')
print('fresh_direct',json.dumps({k:v for k,v in res.items() if k!='rows'}),flush=True)
print('W35 claimed',2100755294792011574053623,'difference',g-2100755294792011574053623,flush=True)
