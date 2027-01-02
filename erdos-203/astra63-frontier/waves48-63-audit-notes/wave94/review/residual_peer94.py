"""Independent factor-free exact order-bin checker; not a complete period gate.

Usage: python -BO residual_peer94.py W92_DIRECTION_JSON
"""
import sys
import json
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from pathlib import Path


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def prime_divisors_small(n):
    # Only d (a divisor of a bounded period), not the composite H.
    result = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            result.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        result.append(n)
    return result


def support_gcd(H, d):
    return gcd(H, pow(2, d, H) - 1, pow(3, d, H) - 1)


def check_exact_order_support(H, d, L):
    require(type(H) is int and H > 1 and type(d) is int and d > 0
            and type(L) is int and L > 0 and L % d == 0, 'bin domain')
    support = support_gcd(H, d)
    rem = H
    # Every prime factor of H must divide support. Repeated stripping permits
    # higher prime powers in H than in the joint GCD at d.
    while rem > 1:
        g = gcd(rem, support)
        require(g > 1, 'factor without order dividing d')
        rem //= g
    for r in prime_divisors_small(d):
        require(support_gcd(H, d // r) == 1, 'factor with smaller order')


def sieve_primes(P):
    require(type(P) is int and 3 <= P <= 22000000, 'cutoff domain')
    sieve = bytearray(b'\1') * (P + 1)
    sieve[:2] = b'\0\0'
    for p in range(2, isqrt(P) + 1):
        if sieve[p]:
            sieve[p*p:P+1:p] = b'\0' * ((P-p*p)//p + 1)
    return (p for p in range(2, P + 1) if sieve[p])


def reject_all_small_factors(H, P):
    # Block products avoid constructing the whole primorial in one go.
    block = []
    for p in sieve_primes(P):
        block.append(p)
        if len(block) == 128:
            require(gcd(H, prod(block)) == 1, 'factor at/below cutoff')
            block.clear()
    require(gcd(H, prod(block)) == 1, 'factor at/below cutoff')


def check_capacity(H, d, L, P, c, first, step):
    require(type(c) is int and 1 <= c <= H.bit_length(), 'capacity range')
    check_exact_order_support(H, d, L)
    require(all(type(x) is int for x in (step, first, P)) and P >= 3 and
            step == lcm(d, 2) and first % step == 1 and first-step <= P < first,
            'AP start or step')
    lo = prod(first + i*step for i in range(c))
    require(lo <= H < lo*(first+c*step), 'AP capacity')


def verify_real_rows(path):
    doc = json.loads(Path(path).read_text())
    P = 22000000
    allH = 1
    bin_total = 0
    for row in doc['rows']:
        L, q, k = row['L'], row['q'], row['k']
        bs = row['bins']
        R = int(row['residual_hex'],16)
        hs = [int(b['bin_hex'],16) for b in bs]
        require(prod(hs)==R, 'residual product')
        require(all(gcd(h1,h2)==1 for i,h1 in enumerate(hs) for h2 in hs[:i]),'bin overlap')
        allH *= R
        tail = Fraction()
        for b,h in zip(bs,hs):
            d,c=b['d'], b['c']
            check_capacity(h,d,L,P,c,b['first'],b['step'])
            tail += Fraction(c,d)*(Fraction(q,q-k) if d%q == 0 else 1)
            bin_total += 1
            print('order support PASS', L, h, d, c)
        require(tail == Fraction(row['tail']), 'tail mismatch')
    reject_all_small_factors(allH,P)
    print('cutoff sieve passed, verified bins:',bin_total)
    require(bin_total==6, 'unexpected fixture count')


def expect_reject(fn, label):
    try:
        fn()
    except ValueError as exc:
        print('REJECT',label,str(exc))
        return
    raise RuntimeError('mutation accepted: '+label)


def test_controls():
    # All factors 37,73 have exact joint order 36, even if H carries powers.
    H=37**2*73**3
    check_exact_order_support(H,36,36)
    reject_all_small_factors(H,31)
    print('composite support PASS',H)
    expect_reject(lambda: check_exact_order_support(91,12,12),'L12 mixed orders')
    expect_reject(lambda: check_exact_order_support(258367201,10701600,10701600),
                  'forged real bin order')
    expect_reject(lambda: check_exact_order_support(37*71,36,36),'wrong support')
    expect_reject(lambda: reject_all_small_factors(37*73,37),'cutoff equality')
    p=258367201
    # Independent elementary trial division and order reduction for this literal.
    require(all(p%i for i in range(2,isqrt(p)+1)), 'real p not prime')
    d=254800
    require(pow(2,d,p)==pow(3,d,p)==1, 'order not dividing d')
    for r in prime_divisors_small(d):
        a,b=pow(2,d//r,p),pow(3,d//r,p)
        require((a,b)!=(1,1),'not minimal')
        print('real bin minimal order residue',r,a,b)
    print('p modulo forged d',p%10701600)
    masses=[]
    for p in (5,7,13):
        e=next(e for e in range(1,p) if pow(2,e,p)==pow(3,e,p)==1)
        masses.append(Fraction(1,e))
        print('L12',p,e)
    require(gcd(2**12-1,3**12-1)==455 and sum(masses)==Fraction(1,2),'L12 oracle')
    print('L12 exact mass',sum(masses),'false reported mass',Fraction(1,3))


if __name__=='__main__':
    test_controls()
    verify_real_rows(sys.argv[1])
