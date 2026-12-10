"""Exact second-moment tail for two full-order stage-gap exclusions."""
from fractions import Fraction
from math import isqrt

S = 10**16
K = 24
N = 2**K
# Wheel mode 4 (mod 840), T=16,000,000. The stage-97 bound is
# the corresponding intermediate head plus the fixed base bound.
CASES = ((97, 24_000, 9082397180516675),
         (127, 100_000, 9664118319554161))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def ceil(n, d):
    require(n >= 0 and d > 0, "invalid upward division")
    return (n+d-1)//d


def primes(n):
    flags = bytearray(b'\1')*(n+1)
    flags[:2] = b'\0\0'
    for r in range(2, isqrt(n)+1):
        if flags[r]:
            flags[r*r::r] = b'\0'*(1+(n-r*r)//r)
    return (r for r in range(5, n+1, 2) if flags[r])


def tail_growth():
    # At r>n>=N with n=2^j, the log factor is <= (3+2/n)/(0.7 n).
    # At most 2n/j primes lie in (n,2n], via the central binomial coefficient.
    x = (Fraction(3) + Fraction(2,N))*Fraction(10,7)*Fraction(2,K)
    require(x <= Fraction(9,25), "dyadic exponent too large")
    t = Fraction(9,25)
    exp_upper = 1 + t + t*t/(2*(1-t/3))
    growth = Fraction(36,25)
    require(exp_upper < growth < 2, "invalid dyadic geometric growth")
    return growth


def tail_certificate(table, head, gap_top, head_upper, gap_uniform=True):
    require(5 <= head < gap_top <= N, "unsupported stage gap")
    # Represent an upper bound on the Euler prefix product by s/S.
    s, finite = S, 0
    for r in table:
        m = r-1
        if r > gap_top:
            # Active tail delta=3/10, so lambda=10/7 and charge=25/21 M2.
            finite += ceil(150*s, 21*m*m)
            a,b = 10,7
        elif r <= head or not gap_uniform:
            a,b = 2,1   # half-threshold or counterfactual extra distortion
        else:
            a,b = 1,1   # empty stage: leave this coordinate uniform
        den = b*m*m
        s = ceil(s*(den + a*(3*r-1)), den)
    # L_q <= 6 * Euler prefix / (q-1)^2. For the first dyadic block
    # use the full block growth, then ratio <= growth/2.
    growth = tail_growth()
    beyond = Fraction(150,21)*Fraction(2,K*N)*growth/(1-growth/2)
    infinite = ceil(s*beyond.numerator, beyond.denominator)
    return finite, infinite, head_upper + finite + infinite


def main():
    table = tuple(primes(N))
    require(len(table)==1_077_869, "unexpected sieve census")
    for head, gap_top, bound in CASES:
        finite,infinite,total = tail_certificate(table,head,gap_top,bound)
        wrong = tail_certificate(table,head,gap_top,bound,False)[2]
        print(f"head {head}; greatest-prime gap ({head},{gap_top}]")
        print(f"head {bound}; finite {finite}; analytic {infinite}; total {total} / {S}")
        print(f"counterfactual without uniform gap: {wrong} / {S}")
        require(total<S, "no strict stage-gap obstruction")
        require(wrong>=S, "uniform-gap control did not distinguish the proof")


if __name__ == "__main__":
    main()
