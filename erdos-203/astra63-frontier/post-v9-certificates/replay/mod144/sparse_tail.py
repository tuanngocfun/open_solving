#!/usr/bin/env python3
"""Sparse off-table census: price expensive integer orders exactly, not all orders."""
from fractions import Fraction as F
from math import gcd, isqrt

from tail144 import exact_tail


def orders_above(caps, cutoff, thresholds, base=144, height=600000, exponent=7):
    """Exact integer e>D whose loose weight exceeds their supplied threshold."""
    if any(f**exponent > q for q,f in caps.items()) or F(25,24)**exponent > 5:
        raise ValueError("invalid local factor powers")
    if any(g*(height+1)**(exponent-1)*z.numerator**exponent < z.denominator**exponent
           for (b,g), z in thresholds.items() if b):
        raise ValueError("insufficient search height")
    if any((height+1)*z < 1 for (b,g), z in thresholds.items() if b==0):
        raise ValueError("insufficient smooth search height")
    spf=list(range(height+1))
    for q in range(2,isqrt(height)+1):
        if spf[q]==q:
            for e in range(q*q,height+1,q):
                if spf[e]==e:spf[e]=q
    for e in range(cutoff+1,height+1):
        g=gcd(e,base)
        m=e
        while m % 2==0:m//=2
        while m % 3==0:m//=3
        b=0 if m==1 else 1 if g==1 else 2
        assert (b,g) in thresholds
        z=thresholds[b,g]
        num,den=1,e
        while m>1:
            q=spf[m]; f=caps.get(q)
            if f is None:
                num*=q*q;den*=q*q-1
            else:
                num*=f.numerator;den*=f.denominator
            while m%q==0:m//=q
        if num*z.denominator > den*z.numerator:
            yield e,b,g


def genuine(f,e):
    r=f.gc(e)
    for q in f.fac(e):
        while (z:=gcd(r,f.gc(e//q)))>1:r//=z
    step=e*(1+e%2)
    p=step+1
    while p*p<=r:
        if r%p==0:
            yield p
            while r%p==0:r//=p
        p+=step
    if r>1:
        assert (r-1)%step==0
        yield r


def sparse_data(f, ratio=F(9,10)):
    E=40000
    upper,_,_=exact_tail(f.fl,E)
    thresholds={k:ratio*v for k,v in upper.items()}
    large=list(orders_above(f.fl,E,thresholds))
    extra=tuple(sorted((p,e) for e,b,g in large for p in genuine(f,e)))
    assert len({p for p,e in extra})==len(extra)
    for p,e in extra:
        assert p not in f.rows and p not in f.known_extra
        assert pow(2,e,p)==pow(3,e,p)==1
        assert all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in f.fac(e))
    if ratio==F(9,10):
        assert (len(large),len(extra))==(162,41)
        assert (84961,42480) in extra
    return f.tails_for(thresholds),extra,len(large)
