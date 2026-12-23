#!/usr/bin/env python3
"""Grid search on the positive-increment conditional envelope.
Independent linear suffix factor from fixed initial product S, outward rounding.
No actual equality of optimized schedule with true moment is claimed.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy,json
x=runpy.run_path(str(Path(__file__).with_name('reprice.py')))
globals().update({k:v for k,v in x.items() if not k.startswith('__')})
from math import isqrt
SCALE=S
qs=list(primes(END-1))
rs=load_mid_rows(load_rows())
grid=[F(k,40) for k in range(6,17)]
Plo=S
Phi=S
prior={}
for q in qs:
    if q<5:continue
    if q>=211:prior[q]=(Plo,Phi)
    Plo=floor(Plo*factor(q,D0))
    Phi=ceil(Phi*factor(q,D0))

# suffix factor with normalized P(END)=1*S, for d_suf=1/4.
ds=F(1,4);Dn=1/(1-ds)
P=S;raw=0
for q in primes(50_000_000):
    if q<END: continue
    p2=(q-1)**2;den=Dn.denominator*p2
    raw+=(P+p2-1)//p2
    P=(P*(den+Dn.numerator*(3*q-1))+den-1)//den
X=50_000_000
integral=sum(F(i,17**k) for k,i in enumerate((1,4,12,24,24)))/X
rem=ceil(P*F(579,577)**4*F(X,X-1)**2*integral)
suffix_coef=CEFF*WHEEL101*R/(4*ds*(1-ds))*F(raw+rem,S)
print('normalized suffix coefficient computed',ceil(suffix_coef*S),flush=True)
Q=sorted(prior)
Pstart=prior[211][1]
# precompute integer arithmetic coefficients for speed
# delta raw increment coefficients and stages as exact rational
rawcoef={q:CEFF*WHEEL101/(q-1)**2 for q in Q}
cols={}
for q in Q:
    for d in grid:
        f=factor(q,1/(1-d))
        c=new_charge(q,d)
        cols[q,d]=(f.numerator,f.denominator,c.numerator,c.denominator)

def calc(ds3):
    P=Pstart;cost=0
    for q in Q:
        d=ds3[0 if q<500 else 1 if q<2000 else 2]
        n,dn,cn,cd=cols[q,d]
        rc=rawcoef[q];inc=((P-prior[q][0])*rc.numerator+rc.denominator-1)//rc.denominator
        m,old=rs[q];cost+=((m+inc)*cn+cd-1)//cd
        P=(P*n+dn-1)//dn
    suffix=ceil(P*suffix_coef)
    tot=GLOBAL-OLD_SUFFIX-sum(rs[q][1] for q in Q)+cost+suffix
    return tot,cost,suffix,P
out=[]
for ds3 in product(grid,repeat=3):
    out.append((calc(ds3),tuple(map(str,ds3))))
out.sort()
print('grid schedules',len(out),flush=True)
for ((tot,finite,suffix,P), ds3) in out[:10]:
    print(json.dumps(dict(delta=ds3,suffix_delta=str(ds),global_conditional=tot,newfinite=finite,newsuffix=suffix,product_ceil_at_END=P)),flush=True)
