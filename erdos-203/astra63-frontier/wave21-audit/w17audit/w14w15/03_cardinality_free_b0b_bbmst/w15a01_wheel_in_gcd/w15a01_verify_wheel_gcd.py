#!/usr/bin/env python3
"""W15A-01: Exact Wheel-in-GCD under pinned schedule (D_r = 20/17, delta = 3/20).

Pure integer / Fraction arithmetic throughout (floats are display-only).
Combines:
  (a) Exact infinite residue-pair wheel mod W (squarefree odd primes < q)
  (b) Exact finite head removal (primality + exact joint order, e <= P_cut)
      restricted strictly to wheel-admissible rows gcd(i*e+1, W) = 1
      (ZERO double counting, mathematically exact identity!)
  (c) Exact pinned suffix schedule: D_2=D_3=1, D_r=20/17 (r>=5), delta=3/20,
      C_q=1, D0=5184/2257, C_eff=73423/2257.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, gcd, lcm, prod
from time import perf_counter
import argparse
import sys

D_PRIOR = F(20, 17)
DELTA = F(3, 20)
CHARGE_DEN = 4 * DELTA * (1 - DELTA)  # 51/100
D0 = F(5184, 2257)
C_MOD24 = F(63, 4)
C_EFF = 4 + F(15, 16) * D0 * (C_MOD24 - F(5, 2))  # 73423/2257
assert CHARGE_DEN == F(51, 100)
assert C_EFF == F(73423, 2257)


def cap(r):
    return F(1) if r in (2, 3) else D_PRIOR


def primes_upto(N):
    if N < 2:
        return []
    b = bytearray(b'\x01') * (N + 1)
    b[:2] = b'\x00\x00'
    for p in range(2, isqrt(N) + 1):
        if b[p]:
            b[p * p::p] = bytes((N - p * p) // p + 1)
    return [j for j in range(2, N + 1) if b[j]]


@lru_cache(maxsize=None)
def factors(n):
    if n < 1:
        raise ValueError("positive integer required")
    res = []
    for p in (2, 3):
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        if k:
            res.append((p, k))
    p = 5
    while p * p <= n:
        for step in (0, 2):
            d = p + step
            if d * d > n:
                break
            if n % d == 0:
                k = 0
                while n % d == 0:
                    n //= d
                    k += 1
                res.append((d, k))
        p += 6
    if n > 1:
        res.append((n, 1))
    return tuple(res)


def geom(r, k):
    return F(r, (r ** k) * (r - 1))


def branches(a, b):
    return ([1] if a >= 1 and not (a >= 3 and b >= 1) else []) + (
        [2] if ((a >= 2 and b >= 1) or (a == 0 and b == 0)) else []
    )


def allowed(i, a, b):
    return (a >= 1 and not (a >= 3 and b >= 1)) if i == 1 else ((a >= 2 and b >= 1) or (a == b == 0))


@lru_cache(maxsize=None)
def divisor_weights(fac):
    result = [(1, F(1))]
    for r, k in fac:
        D = cap(r)
        local = [(1, F(1))]
        for j in range(1, k + 1):
            hj = F(r, D) - 1 if j == 1 else F(r ** j - r ** (j - 1), D)
            assert hj >= 0
            local.append((r ** j, hj))
        result = [(d * s, h * g) for d, h in result for s, g in local]
    return tuple(result)


def product_bound(q):
    """Exact raw generic pair majorant Q_raw(q) (omitting D0 / C_eff)."""
    ps = primes_upto(q - 1)
    p = F(1)
    for r in ps:
        if r >= 5:
            p *= 1 + cap(r) * (3 * r - 1) / (r - 1) ** 2
    return C_MOD24 * p / (q - 1) ** 2


def progressions(r, M, minimum=0):
    """Exponent classes exact < max(3, minimum) and periodic >= max(3, minimum)."""
    start = max(3, minimum)
    for n in range(minimum, start):
        yield n, F(1, r ** n)
    if M == 1:
        yield start, F(1, r ** start) / (1 - F(1, r))
        return
    u = pow(r, start, M)
    v = (u * r) % M
    period = 1
    while v != u:
        v = (v * r) % M
        period += 1
        if period > M:
            raise ValueError("M must be squarefree and coprime to r")
    den = 1 - F(1, r ** period)
    for n in range(start, start + period):
        yield n, F(1, r ** n) / den


def local_1d(r, M, minimum=0):
    """Exact 1D sum of r^{-n} grouped by r^n mod M."""
    out = defaultdict(F)
    for n, w in progressions(r, M, minimum):
        out[pow(r, n, M)] += w
    return out


def local_1d_min_v(r, M, v):
    """Exact 1D sum of r^{-n} for n >= v grouped by r^n mod M."""
    return local_1d(r, M, v)


def local_pair(r, M, D=F(1), buckets=False):
    """Exact 2D sum of D^[a+b>0] * r^{-max(a,b)} grouped by (r^a mod M, r^b mod M)."""
    out = defaultdict(F)

    def add(a, b, w):
        key = (pow(r, a, M), pow(r, b, M))
        if buckets:
            key += (min(a, 3), min(b, 3))
        out[key] += w * (D if a + b else 1)

    for n, w in progressions(r, M):
        add(n, n, w)
        for d, z in progressions(r, M, 1):
            add(n + d, n, w * z)
            add(n, n + d, w * z)
    return out


def base_pair(M, i, j):
    out = defaultdict(F)
    l2 = local_pair(2, M, buckets=True)
    l3 = local_pair(3, M, buckets=True)
    for (u, v, a, b), w in l2.items():
        for (s, t, c, d), z in l3.items():
            if allowed(i, a, c) and allowed(j, b, d):
                out[(u * s % M, v * t % M)] += w * z
    return out


def base_1d(M, i, a_min, b_min):
    """1D sum of 2^{-a} 3^{-b} over a >= a_min, b >= b_min, allowed(i, a, b), grouped by 2^a 3^b mod M."""
    l2 = defaultdict(F)
    for n, w in progressions(2, M, a_min):
        l2[(pow(2, n, M), min(n, 3))] += w
    l3 = defaultdict(F)
    for n, w in progressions(3, M, b_min):
        l3[(pow(3, n, M), min(n, 1))] += w
    out = defaultdict(F)
    for (u, a), w in l2.items():
        for (s, c), z in l3.items():
            if allowed(i, a, c):
                out[(u * s) % M] += w * z
    return out


def to_int(d):
    if not d:
        return {}, 1
    den = lcm(*(w.denominator for w in d.values()))
    return {k: w.numerator * (den // w.denominator) for k, w in d.items()}, den


def conv_1d(A, B, M):
    a, da = A
    b, db = B
    o = defaultdict(int)
    for u, w in a.items():
        for s, z in b.items():
            o[(u * s) % M] += w * z
    return o, da * db


def conv_2d(A, B, M):
    a, da = A
    b, db = B
    o = defaultdict(int)
    for (u, v), w in a.items():
        for (s, t), z in b.items():
            o[(u * s % M, v * t % M)] += w * z
    return o, da * db


def euler_mass_wheel(q, d, M, prior_ps, base_i_cache, local_r_cache):
    """Exact infinite wheel-admissible mass M_d^(W) for a single divisor d.

    Uses 1D convolution modulo M (exact Fraction / int arithmetic!).
    """
    if M == 1:
        # Closed form (no wheel)
        fac = dict(factors(d))
        a, b = fac.pop(2, 0), fac.pop(3, 0)
        i1 = geom(2, max(a, 1)) * geom(3, b) - geom(2, max(a, 3)) * geom(3, max(b, 1))
        i2 = geom(2, max(a, 2)) * geom(3, max(b, 1)) + int(a == 0 and b == 0)
        out = (i1 + i2) * geom(q, 1)
        for r in prior_ps:
            if r >= 5:
                v = fac.get(r, 0)
                if v == 0:
                    out *= 1 + cap(r) / (r - 1)
                else:
                    out *= cap(r) * geom(r, v)
        return out

    fac = dict(factors(d))
    a_min = fac.pop(2, 0)
    b_min = fac.pop(3, 0)
    # Build odd-prime + q factor ONCE
    rest = ({1: 1}, 1)
    for r in prior_ps:
        if r >= 5:
            v = fac.get(r, 0)
            key = (r, v)
            if key not in local_r_cache:
                lr = local_1d_min_v(r, M, v)
                if v == 0:
                    # Multiply every nonzero exponent by D_r
                    lr_d = defaultdict(F)
                    lr_d[1] += 1  # n=0 term
                    for n, w in progressions(r, M, 1):
                        lr_d[pow(r, n, M)] += cap(r) * w
                    local_r_cache[key] = to_int(lr_d)
                else:
                    # Every term has n >= v >= 1, so multiply by D_r
                    lr_d = {k: cap(r) * w for k, w in lr.items()}
                    local_r_cache[key] = to_int(lr_d)
            rest = conv_1d(rest, local_r_cache[key], M)
    # Stage q: exponent >= 1, no D_q
    q_key = ('q', q)
    if q_key not in local_r_cache:
        local_r_cache[q_key] = to_int(local_1d(q, M, 1))
    rest = conv_1d(rest, local_r_cache[q_key], M)

    total = F(0)
    for i in (1, 2):
        bkey = (i, a_min, b_min)
        if bkey not in base_i_cache:
            base_i_cache[bkey] = to_int(base_1d(M, i, a_min, b_min))
        prod_d, den = conv_1d(base_i_cache[bkey], rest, M)
        total += F(sum(w for x, w in prod_d.items() if gcd(i * x + 1, M) == 1), den)
    return total


def q_wheel_exact(q, M):
    """Exact infinite wheel-admissible pair majorant Q_wheel(q, M)."""
    if M == 1:
        return product_bound(q)
    prior_ps = primes_upto(q - 1)
    rest = ({(1, 1): 1}, 1)
    for r in prior_ps:
        if r >= 5:
            rest = conv_2d(rest, to_int(local_pair(r, M, cap(r))), M)
    curr = defaultdict(F)
    for a, w in progressions(q, M, 1):
        for b, z in progressions(q, M, 1):
            curr[(pow(q, a, M), pow(q, b, M))] += w * z
    rest = conv_2d(rest, to_int(curr), M)
    kept = F(0)
    total = F(0)
    for i in (1, 2):
        for j in (1, 2):
            a, den = conv_2d(to_int(base_pair(M, i, j)), rest, M)
            total += F(sum(a.values()), den)
            kept += F(sum(w for (u, v), w in a.items() if gcd(i * u + 1, M) == 1 and gcd(j * v + 1, M) == 1), den)
    assert total == product_bound(q), f"Unfiltered mismatch: {total} != {product_bound(q)}"
    return kept


def smooth_orders(q, P):
    prior = primes_upto(q - 1)
    limit = P // q
    if limit < 1:
        return
    stack = [(1, 0, ())]
    while stack:
        u, start, fac = stack.pop()
        e = q * u
        while e <= P:
            yield e, fac
            e *= q
        for j in range(start, len(prior)):
            r = prior[j]
            if r > limit // u:
                break
            if fac and fac[-1][0] == r:
                new = fac[:-1] + ((r, fac[-1][1] + 1),)
            else:
                new = fac + ((r, 1),)
            stack.append((u * r, j, new))


def verify_zero_double_counting_toy():
    """Brute-force check on synthetic rows verifying ZERO double counting between wheel and head removal."""
    q = 11
    M = 5
    # Synthetic rows with repeated orders and distinct branches
    rows = [(11, 2), (22, 1), (33, 1), (44, 1), (44, 2), (55, 1), (66, 2), (77, 1), (110, 1), (132, 2)]
    # Wheel admissible: gcd(i*e+1, M) == 1
    wheel_adm = {r for r in rows if gcd(r[1] * r[0] + 1, M) == 1}
    # Pretend these rows are certified composite/wrong-order
    bad_all = {(11, 2), (22, 1), (44, 1), (66, 2), (110, 1)}
    bad_in_wheel = bad_all & wheel_adm
    survivors = wheel_adm - bad_all

    def kern(x, y):
        e, f = x[0], y[0]
        E = dict(factors(e))
        G = dict(factors(f))
        a = E.pop(q)
        b = G.pop(q)
        z = F(1, q ** (a + b))
        for r in E.keys() | G.keys():
            z *= cap(r) / r ** max(E.get(r, 0), G.get(r, 0))
        return z

    brute_raw = sum(kern(x, y) for x in rows for y in rows)
    brute_wheel = sum(kern(x, y) for x in wheel_adm for y in wheel_adm)
    brute_surv = sum(kern(x, y) for x in survivors for y in survivors)

    M_d = defaultdict(F)
    D_d = defaultdict(F)
    h_map = {}
    for row in wheel_adm:
        e, _ = row
        fac = tuple((r, v) for r, v in factors(e) if r != q)
        w = prod((cap(r) for r, _ in fac), start=F(1)) / e
        for d, hd in divisor_weights(fac):
            h_map[d] = hd
            M_d[d] += w
            if row in bad_in_wheel:
                D_d[d] += w
    q_wheel_gcd = sum(h_map[d] * m * m for d, m in M_d.items())
    assert q_wheel_gcd == brute_wheel
    q_comb_gcd = q_wheel_gcd - sum(h_map[d] * x * (2 * M_d[d] - x) for d, x in D_d.items())
    assert q_comb_gcd == brute_surv

    # Also verify what happens if you WRONGLY include bad_all (not intersected with wheel_adm)
    D_d_wrong = defaultdict(F)
    for row in bad_all:
        e, _ = row
        fac = tuple((r, v) for r, v in factors(e) if r != q)
        w = prod((cap(r) for r, _ in fac), start=F(1)) / e
        for d, hd in divisor_weights(fac):
            D_d_wrong[d] += w
    q_wrong = q_wheel_gcd - sum(h_map[d] * x * (2 * M_d[d] - x) for d, x in D_d_wrong.items())
    print(f"[TOY CHECK] q={q} M={M} raw={brute_raw} wheel={brute_wheel} exact_surv={brute_surv}")
    print(f"  wheel+head (ZERO double count) == brute? {q_comb_gcd == brute_surv} ({q_comb_gcd})")
    print(f"  naive double-counted subtraction = {q_wrong} (wrong? {q_wrong != brute_surv}, diff={q_comb_gcd - q_wrong})")
    assert q_comb_gcd == brute_surv


if __name__ == "__main__":
    verify_zero_double_counting_toy()
    print("\nPinned schedule constants:")
    print(f"  D_r = {D_PRIOR} ({float(D_PRIOR):.8f}), delta = {DELTA}, 4*delta*(1-delta) = {CHARGE_DEN}")
    print(f"  D0 = {D0} ({float(D0):.10f}), C_mod24 = {C_MOD24}, C_eff = {C_EFF} ({float(C_EFF):.10f})")
    print(f"  (15/16)*D0 = {F(15,16)*D0} ({float(F(15,16)*D0):.10f})")
    for M in [1, 5, 7, 11, 35]:
        t0 = perf_counter()
        qw = q_wheel_exact(29, M)
        dt = perf_counter() - t0
        raw = product_bound(29)
        print(f"  q=29 M={M:2d}: Q_wheel={float(qw):.10f} ratio={float(qw/raw):.8f} time={dt:.3f}s")
