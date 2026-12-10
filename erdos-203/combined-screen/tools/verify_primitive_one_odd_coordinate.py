"""Exact certificate for primitive joint orders with at most one odd q >= 5."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm

ORDER_CUTOFF = 1_000_000
PRIME_CUTOFF = 10_000
SCALE = 10**12


def require(cond, message):
    if not cond:
        raise ValueError(message)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def orders(q):
    """Even {2,3}-smooth orders (q=None), or 2^a 3^b q^r, r>=1."""
    a = 2
    while a <= ORDER_CUTOFF:
        g = a
        while g <= ORDER_CUTOFF:
            if q is None:
                yield g, g, 1
            else:
                r = q
                while g * r <= ORDER_CUTOFF:
                    yield g*r, g, r
                    r *= q
            g *= 3
        a *= 2


def census(q):
    raw = list(orders(q))
    require(len(raw) == len({e for e, _, _ in raw}), 'duplicate exponent tuple')
    factors = (2, 3) if q is None else (2, 3, q)
    live = []
    for e, g, r in raw:
        p = e + 1
        if p <= 3 or not prime(p):
            continue
        if any(e % d == 0 and pow(2,e//d,p) == pow(3,e//d,p) == 1
               for d in factors):
            continue
        live.append((e, g, r))
    # Geometric sum over *all* exponent tuples, not just those with e+1 prime.
    full = F(3, 2) if q is None else F(3, 2*(q-1))
    tail = full - sum((F(1,e) for e, _, _ in raw), F(0))
    require(tail > 0, 'negative geometric tail')
    return live, tail


def anchor_overlap(live):
    require({4,6,12} <= {e for e,_,_ in live}, 'overlap anchors missing')
    overlap = F(0)
    for p, size in ((7,6), (13,12)):
        residues = Counter(
            (pow(2,x,5)*pow(3,y,5)%5, pow(2,x,p)*pow(3,y,p)%p)
            for x,y in product(range(36), repeat=2)
        )
        count = 4*size
        require(len(residues) == count and set(residues.values()) == {36**2//count},
                'overlap not uniform in the offsets')
        overlap += F(1,count)
    return overlap


def small_fibre(q):
    live, tail = census(q)
    moment = sum((F(1, r*s*lcm(g,h)) for _,g,r in live for _,h,s in live), F(0))
    return moment + 2*tail, len(live), moment, tail


def pair_positive(q):
    # Sum_{a,b >=1} q^{-max(a,b)}.
    return F(q+1,(q-1)**2)


def large_fibres():
    # For primitive orders e=p-1, 24 cannot divide e: 2 and 3 would
    # both be quadratic residues. Hence the small part is (a>=1,b=0)
    # or (a in {1,2},b>=1).
    u_u = pair_positive(2)
    v_v = (F(1,2)+3*F(1,4))*pair_positive(3)
    u_v_twice = 2*(F(1)+F(3,4))*F(1,2)
    constant = u_u+v_v+u_v_twice
    require(constant == 6, 'incorrect pair-sum factor')
    # Round each term upward, keeping the final check short and exact.
    cap = sum((SCALE+(q-1)**2-1)//((q-1)**2)
              for q in range(11, PRIME_CUTOFF+1, 2) if prime(q))
    k0 = (PRIME_CUTOFF+1)//2
    beyond = F(1,4*(k0-1))  # upper integral on all remaining odd integers
    return constant*(F(cap,SCALE)+beyond)


def main():
    live, tail = census(None)
    base_undiscounted = sum((F(1,e) for e,_,_ in live), F(0)) + tail
    overlap = anchor_overlap(live)
    base = base_undiscounted - overlap
    a,b = (small_fibre(q) for q in (5,7))
    large = large_fibres()
    total = base+a[0]+b[0]+large
    print('2,3-only', len(live), 'bound', float(base), 'overlap', overlap)
    for q,(value,count,moment,rem) in zip((5,7),(a,b)):
        print('q', q, 'count', count, 'known M2', float(moment),
              'reciprocal tail', float(rem), 'bad-fibre bound', float(value))
    print('q >= 11 bound', float(large))
    print('strict upper bound', total, float(total))
    require(total < 1, 'no strict obstruction proved')
    require(total + overlap > 1, 'overlap control did not distinguish the proof')


if __name__ == '__main__':
    main()
