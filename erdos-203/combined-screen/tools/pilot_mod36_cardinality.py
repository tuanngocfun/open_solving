"""One-orbit obstruction to naively extending this certificate to 800 primes."""
import json
from fractions import Fraction as F
from functools import lru_cache
from math import gcd

from verify_mod36_order35000 import CAP, verify_pool
from verify_mod36_smooth53 import (
    CERTIFICATE, D, FIXED, choose_anchors, coefficients, evaluate, labels,
    norm, profile,
)


def pilot(rows):
    # Unrestricted orders: the 35,000-pool peel is NOT permitted here.
    anchors = choose_anchors(rows)
    w = json.loads(CERTIFICATE.read_text())['weights'][0]
    evaluate(coefficients(rows, anchors), (0, 0, 0, 0), w)  # validate the vector

    @lru_cache(None)
    def base(t):
        h = [0]*t[0]
        for c, mass in zip(labels(t), w):
            h[c] += mass
        return F(t[0]*max(h), D)

    inflation = {
        q: F(q, q-len(ps)+1 if len(ps)>1 else q-1)
        for q, ps in anchors.items()
    }
    # Enumerate the exact set of inflated odd primes dividing a tail order.
    # L is a divisor of every order in that class. Using the next multiple
    # of L includes spurious orders, but gives a safe upper bound.
    supports = [(1, F(1))]
    for q, f in inflation.items():
        supports += [(s*q, c*f) for s,c in supports]
    tail = F(0)
    for g in (1, 2, 3, 4, 6, 9, 12, 18, 36):
        upper = max(base((g,a,b)) for a in range(g) for b in range(g)
                    if gcd(g, gcd(a,b)) == 1)
        for s,c in supports:
            L = g*s
            tail = max(tail, upper*c/(L*(CAP//L+1)))

    killed = set(FIXED) | {p for ps in anchors.values() for p in ps}
    bins = [[], [], []]
    for p,e in rows.items():
        if p in killed:
            continue
        c = base(profile(p,e))/e
        for q,ps in anchors.items():
            if e%q==0 and (len(ps)>1 or norm(p,e,q)==norm(ps[0],rows[ps[0]],q)):
                c *= inflation[q]
        d=e
        for q in (2,3):
            while d%q==0:
                d//=q
        bins[0 if d==1 else 1 if gcd(e,6)==1 else 2].append(c)
    allocation = (19, 91, 689)
    if any(len(b)<k for b,k in zip(bins,allocation)):
        raise ValueError('pilot allocation cannot be drawn from the known rows')
    A,B,C = (sum(sorted(b,reverse=True)[:k],F(0)) for b,k in zip(bins,allocation))
    if A>1 or B>1:
        raise ValueError('block bound is not in its monotone range')
    bound = A+B+C-A*B
    print(f'Uniform upper cap for one arbitrary tail order >{CAP}: {tail} ({float(tail):.12f})')
    print('Known-row allocation', allocation, 'already gives', bound, f'({float(bound):.12f})')
    if bound<=1:
        raise ValueError('expected obstruction to this fixed schedule was not reproduced')
    print('This is a failed upper-bound test, not a cover or a cardinality theorem.')


if __name__ == '__main__':
    pilot(verify_pool())
