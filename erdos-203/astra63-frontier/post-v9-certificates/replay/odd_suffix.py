"""Scalar suffix for the fixed post-997 threshold 3/10; no float arithmetic."""
from fractions import Fraction as F
from math import isqrt

S = 10**16
N = 2**24

def up(n, d):
    return (n + d - 1) // d

def bound(envelope):
    sieve = bytearray(b'\x01') * (N+1)
    for p in range(2, isqrt(N)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((N-p*p)//p+1)
    prod, finite, count = S, 0, 0
    for q in range(5, N+1, 2):
        if not sieve[q]:
            continue
        count += 1
        if q <= 997:
            continue
        m = (q-1)**2
        # 1/(4 delta(1-delta))=25/21, lambda=10/7.
        finite += up(25*envelope*prod, 21*S*m)
        prod = up(prod*(7*m+10*(3*q-1)), 7*m)
    if count != 1077869:
        raise ValueError("suffix sieve")
    x = (3+F(2,N))*F(10,7)*F(2,24)
    g = F(36,25)
    if not (0 < x < 3 and 1+x+x*x/(2*(1-x/3)) <= g < 2):
        raise ValueError("dyadic majorant")
    c = F(25,21)*F(2,24*N)*g/(1-g/2)
    return finite, up(envelope*prod*c.numerator, S*c.denominator)
