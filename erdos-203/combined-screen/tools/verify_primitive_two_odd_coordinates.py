"""Exact arithmetic for the full-joint-order two-extra-coordinate exclusion."""
from fractions import Fraction as F
from math import isqrt, lcm

from verify_primitive_one_odd_coordinate import anchor_overlap, census, require

T = 4_000_000
K = 14
Q = 2**(K + 1) - 1
SCALE = 10**18


def sieve(limit):
    flags = bytearray(b'\1') * (limit + 1)
    flags[:2] = b'\0\0'
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = b'\0' * (1 + (limit-p*p)//p)
    return flags


def powers(p, limit, start=1):
    while start <= limit:
        yield start
        start *= p


def ceil_ratio(n, d):
    return (n + d - 1) // d


def base_rows(limit):
    for a, pa in enumerate(powers(2, limit, 2), 1):
        for b, pb in enumerate(powers(3, limit//pa)):
            if a >= 3 and b >= 1:
                break
            # F_g = sum_h 1/lcm(g,h) = numerator/(4*g), g=pa*pb.
            coefficient = 4 if a >= 2 else 3
            yield pa*pb, 4*(a+1) + coefficient*(2*b+1)


def head_census(q, earlier, bases, flags):
    """Enumerate the analytic prefix and keep only actual full-order rows."""
    prefix, live = [], []
    for g, nbase in bases:
        if g*q > T:
            continue
        for u in powers(q, T//g, q):
            cap = T//(g*u)
            for r in earlier:
                if r > cap:
                    break
                for d, v in enumerate(powers(r, cap, r) if r > 1 else (1,), 1):
                    prefix.append((g, nbase, u, r, d, v))
                    e = g*u*v
                    p = e+1
                    if flags[p] and not any(
                        e % f == 0 and pow(2,e//f,p) == pow(3,e//f,p) == 1
                        for f in (2,3,r,q) if f > 1
                    ):
                        live.append((g, u, r, v))
    return prefix, live


def live_pair(g, u, r, v, h, w, s, z):
    """Numerator, denominator of the bound for an ordered pair."""
    common = lcm(g,h)*u*w
    if r == s:
        return (1, common) if r == 1 else (2, common*max(v,z))
    return (1 if r == 1 else 2)*(1 if s == 1 else 2), common*v*z


def live_moment(live):
    units = 0
    for i, row in enumerate(live):
        for j in range(i + 1):
            n, d = live_pair(*row, *live[j])
            units += (1 if i == j else 2)*ceil_ratio(SCALE*n,d)
    return units


def full_moment_ceiling(q, shi):
    # W=1+2S. Round the full all-tuples upper estimate upward.
    w = SCALE+2*shi
    return ceil_ratio(6*(w*w+2*shi*SCALE), SCALE*(q-1)**2)


def prefix_rows_floor(q, prefix, slo):
    # Sum the *all-tuples* row total for each row in the enumerated prefix.
    # Then subtract the result from the all-tuples sum, not from live_moment.
    w = SCALE+2*slo
    units = 0
    for g, nbase, u, r, d, v in prefix:
        denom = 4*g*u*(q-1)
        if r == 1:
            units += nbase*w//denom
        else:
            units += 2*nbase*((w + d*SCALE)*(r-1)-SCALE)//(denom*v*(r-1))
    return units


def large_tail(shi):
    s = F(shi, SCALE)
    h = 2+2*s
    return F(3,2**K)*(h*h+2*h+5+2*s)


def self_checks():
    require(live_pair(2,11,5,5,4,121,5,25) == (2, 4*11*121*25),
            'shared earlier coordinate must use one distortion and max valuation')
    require(live_pair(6,11,5,25,4,11,7,7) == (4,12*121*25*7),
            'different earlier coordinates require two distortions')
    require(live_pair(4,5,1,1,6,5,1,1) == (1,12*25),
            'base intersection must use lcm, not independence')
    for g, n in base_rows(200):
        finite = sum((F(1,lcm(g,h)) for h,_ in base_rows(100_000)), F(0))
        require(0 < F(n,4*g)-finite < F(1,100), 'base row geometric control')


def main():
    self_checks()
    flags = sieve(T+1)
    bases = list(base_rows(T))
    earlier = [1]  # sentinel for no earlier odd coordinate
    slo = shi = good = missing = raw_count = live_count = 0
    for q in range(5,Q+1,2):
        if not flags[q]:
            continue
        raw, live = head_census(q, earlier, bases, flags)
        raw_count += len(raw)
        live_count += len(live)
        good += live_moment(live)
        remainder = full_moment_ceiling(q, shi) - prefix_rows_floor(q, raw, slo)
        require(remainder > 0, 'non-positive all-tuples remainder')
        missing += 2*remainder
        earlier.append(q)
        slo += SCALE//(q-1)
        shi += ceil_ratio(SCALE,q-1)

    require((len(earlier)-1, raw_count, live_count) == (3510, 717236, 82388),
            "census differs from the independent factor-first check")
    live, rem = census(None)
    base = sum((F(1,e) for e,_,_ in live), rem) - anchor_overlap(live)
    tail = large_tail(shi)
    total = base+F(good+missing,SCALE)+tail
    print('head q cutoff',Q,'order cutoff',T,'stage count',len(earlier)-1)
    print('raw prefix',raw_count,'actual rows',live_count)
    print('2,3-only bound',float(base))
    print('head known pair mass',good,'/',SCALE,float(F(good,SCALE)))
    print('head remaining pair mass',missing,'/',SCALE,float(F(missing,SCALE)))
    print('large q tail',tail,float(tail))
    print('strict upper bound',total,float(total))
    require(total < 1, 'no strict obstruction proved')
    require(total+anchor_overlap(live) > 1, 'overlap control failed to distinguish proof')


if __name__ == '__main__':
    main()
