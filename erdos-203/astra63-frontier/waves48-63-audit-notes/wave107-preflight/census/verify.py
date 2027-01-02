from pathlib import Path
from math import gcd,isqrt
from fractions import Fraction
import json
pairs=[tuple(map(int,l.split())) for l in Path('pool.txt').read_text().splitlines()]
if len(pairs)!=9299 or len(set(p for p,e in pairs))!=len(pairs): raise RuntimeError('not complete or duplicate')
for p,e in pairs:
    if p<=3 or any(p%d==0 for d in range(2,isqrt(p)+1)): raise RuntimeError(('not prime',p))
    if pow(2,e,p)!=1 or pow(3,e,p)!=1: raise RuntimeError(('power',p,e))
    t=e
    for q in range(2,isqrt(e)+1):
        if t%q==0:
            if pow(2,e//q,p)==pow(3,e//q,p)==1: raise RuntimeError(('not minimal',p,e,q))
            while t%q==0:t//=q
    if t>1 and pow(2,e//t,p)==pow(3,e//t,p)==1: raise RuntimeError(('not minimal',p,e,t))
r={}
for cap in [35000,40000,45000,50000,55000,60000]:
 subset=[(p,e) for p,e in pairs if e<=cap]
 r[cap]=dict(count=len(subset),max_p=max(p for p,e in subset))
tail=[(p,e) for p,e in pairs if 35000<e<=50000]
v=sum((Fraction(gcd(e,36),e) for p,e in tail),Fraction(0))
w=sum((Fraction(gcd(e,36),e) for p,e in tail if gcd(e,36) in (12,18,36)),Fraction(0))
print(json.dumps(dict(checks=r,density_exact=str(w/v),density_pct=round(float(w/v)*100,9)),indent=2))
by={}
for p,e in pairs:
    q=p
    while pow(2,e,q*p)==1 and pow(3,e,q*p)==1:q*=p
    by[e]=by.get(e,1)*q
bits=max(x.bit_length() for e,x in by.items() if 20001<=e<=35000)
print(json.dumps({'slice_max_pre_new_bits':bits,'at':[e for e,x in sorted(by.items()) if 20001<=e<=35000 and x.bit_length()==bits]}))
