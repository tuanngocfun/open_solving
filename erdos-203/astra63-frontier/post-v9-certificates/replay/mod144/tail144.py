"""Exact upper envelope for unseen joint orders, in the fixed odd-coordinate law.

Dictionary keys (block, gcd(order, base)), where block 0 is {2,3}-smooth,
block 1 is coprime to 6, and block 2 is the mixed block. Values are exact
maxima over integer orders of product_{q|order, q>=5} cap(q)/order.
This maximizes a majorant, not a density asserted attained by a prime.
"""
from fractions import Fraction as F
from math import gcd, isqrt


def valuation(n, p):
    if n < 1:
        raise ValueError("valuation requires a positive integer")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def _prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def exact_tail(caps, cutoff, base=144, height=600000, exponent=7):
    """Return (envelopes, maximizing orders, proof exponent).

    caps may contain either just the anchored coordinates or every tabulated
    odd prime; all absent coordinates get the safe arbitrary-puncture cap.
    Fail closed if the given scan height does not prove the infinite tail.
    """
    aa, bb = valuation(base, 2), valuation(base, 3)
    if base != 2**aa * 3**bb or min(aa, bb) < 1:
        raise ValueError("base must have exactly prime factors {2,3}")
    if not base <= cutoff < height or exponent < 2:
        raise ValueError("invalid cutoff, scan height or proof exponent")
    caps = dict(caps)
    if any(k < 5 or not _prime(k) or f < 1 or not isinstance(f, F)
           for k, f in caps.items()):
        raise ValueError("special factors must be exact, on primes q>=5, and >=1")
    # For unlisted q the fallback is decreasing; check its worst value at 5.
    if F(25, 24)**exponent > 5 or any(f**exponent > q for q, f in caps.items()):
        raise ValueError("factor-power envelope does not hold")
    divs = [2**a * 3**b for a in range(aa+1) for b in range(bb+1)]
    need = {(1 if g == 1 else 2, g) for g in divs}
    need |= {(0, g) for g in divs if g % 2**aa == 0 or g % 3**bb == 0}
    spf = list(range(height + 1))
    for q in range(2, isqrt(height) + 1):
        if spf[q] == q:
            for e in range(q*q, height+1, q):
                if spf[e] == e:
                    spf[e] = q
    result, witness = {}, {}
    for e in range(cutoff + 1, height + 1):
        g = gcd(e, base)
        m = e
        while m % 2 == 0:
            m //= 2
        while m % 3 == 0:
            m //= 3
        b = 0 if m == 1 else 1 if g == 1 else 2
        # The A score 1/e strictly decreases; first matching e is exact.
        key = b, g
        if b == 0 and key in result:
            continue
        num, den = 1, e
        while m > 1:
            q = spf[m]
            a = caps.get(q)
            if a is None:
                num *= q*q
                den *= q*q-1
            else:
                num *= a.numerator
                den *= a.denominator
            while m % q == 0:
                m //= q
        best = result.get(key)
        if best is None or num*best.denominator > den*best.numerator:
            result[key], witness[key] = F(num, den), e
    if set(result) != need:
        raise ValueError("scan missed a feasible block/quotient")
    for (b,g), ans in result.items():
        # For e>height, (prod cap(q)/e)^k <= 1/(g e^(k-1)).
        if b and g * (height+1)**(exponent-1) * ans.numerator**exponent < ans.denominator**exponent:
            raise ValueError(f"scan height {height} does not certify block/quotient {(b,g)}")
    return result, witness, exponent


if __name__ == "__main__":
    synthetic = {5:F(5,4), 7:F(7,6), 11:F(11,10), 97:F(97,75)}
    vals, orders, proof = exact_tail(synthetic, 40000)
    assert vals[(0,16)] == F(1,65536)
    assert orders[(0,9)] == 59049
    assert 2 <= proof <= 7
    assert all(40000 < e <= 600000 for e in orders.values())
    for corrupt in ({5:F(4)}, synthetic):
        try:
            exact_tail(corrupt, 40000, height=40001)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid envelope passed")
    print("tail controls passed")

