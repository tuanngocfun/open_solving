"""Compute a complete prime pool and the published 5--7 cut, exactly."""
from fractions import Fraction
from math import gcd, lcm
from gmpy2 import mpz, gcd as big_gcd
from sympy import primerange
from collections import Counter

def order(a, p, period):
    e = period
    for q in (2, 3, 5, 7, 11, 13, 17):
        while e % q == 0 and pow(a, e//q, p) == 1:
            e //= q
    return e

def analyze(N):
    residual = big_gcd((mpz(1)<<N)-1, mpz(3)**N-1)
    primes = []
    for p in primerange(5, 8_200_000):
        if residual % p == 0:
            primes.append(p)
            while residual % p == 0:
                residual //= p
        if residual == 1:
            break
    print('period', N, 'found', len(primes), 'residual', residual, flush=True)
    lines = [u for u in range(60) if u%4 and u%3]
    bound = Fraction(0)
    for p in primes:
        if p in (5, 7): continue
        e = lcm(order(2,p,N), order(3,p,N))
        h = gcd(e//order(6,p,N),60)
        count = max(Counter(u%h for u in lines).values())
        bound += Fraction(h*count, len(lines)*e)
    print('known-prime bound', bound, float(bound), flush=True)
    return primes,residual,bound

if __name__ == '__main__':
    for period in (720720,12252240):
        analyze(period)
