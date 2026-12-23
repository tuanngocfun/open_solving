#!/usr/bin/env python3
"""Independent integer suffix schedule check; inherited CEFF and WHEEL assumptions."""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import json
S=10**24
X=50_000_000; Q0=15187
R=F(1700544250009601808535929289507735377530934642848018843574751505131,1726207104121829035978029298918159537654372180562819544805529615884)
CEFF=F(11770945995591419762,420616723037386655)
WHEEL=F(483746185419315208017331,S)
OLD_SUFFIX=93516988932662953481898; GLOBAL=2323833265210098180870209
def need(c,m):
    if not c: raise ValueError(m)
def ceil(f):
    n,d=f.numerator,f.denominator
    return (n+d-1)//d
def sieve(n):
    # Full integer sieve, independent from producer odd-only sieve.
    ss=bytearray(b'\1')*(n+1); ss[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if ss[p]:ss[p*p::p]=b'\0'*((n-p*p)//p+1)
    return ss
def main():
    se=sieve(X)
    n=se.count(1);need(n==3_001_134,'prime count')
    vals=[S,S,S]; sums=[0,0,0]
    p=se.find(1,5)
    while p>=0:
        pp=(p-1)**2; num=3*p-1
        for i in range(3):
            if p>=Q0:sums[i]+=(vals[i]+pp-1)//pp
            a,b=(20,17) if i==0 or (i==1 and p<Q0) or p<2003 else ((10,7) if p<Q0 else (4,3))
            den=b*pp
            vals[i]=(vals[i]*(den+a*num)+den-1)//den
        p=se.find(1,p+1)
    need(11**17<X*4**17,'log X bound')
    common=F(579,577)**4*F(X,X-1)**2*sum(F(v,17**k) for k,v in enumerate([1,4,12,24,24]))/X
    rem=[ceil(v*common) for v in vals]
    old=ceil(F(sums[0]+rem[0])*CEFF*WHEEL*R/F(51,100))
    new=ceil(F(sums[1]+rem[1])*CEFF*WHEEL*R/F(3,4))
    need(old==OLD_SUFFIX,'old suffix mismatch')
    print(json.dumps(dict(prime_count=n, product_S=vals, raw_sum_S=sums, remainder_S=rem, old_suffix_S=old, new_suffix_S=new, expanded_suffix_S=ceil(F(sums[2]+rem[2])*CEFF*WHEEL*R/F(3,4)), saving_S=old-new, conditional_global_S=GLOBAL-old+new),indent=2))
if __name__=='__main__': main()
