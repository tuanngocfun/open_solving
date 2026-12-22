#!/usr/bin/env python3
"""W15A-01 Full Benchmark: Raw vs Head-Only vs Wheel-Only vs Combined (Wheel + Head).

All bounds use exact integer arithmetic with directed rounding (S = 10^24) or Fractions.
NO float64 enters any bound. Floats are strictly display-only.

Pinned schedule (matching Codex Wave 14 q >= 50,000 suffix):
  D_2 = D_3 = 1, D_r = 20/17 for all r >= 5,
  delta_q = 3/20 (4*delta*(1-delta) = 51/100), C_q = 1,
  D0 = 5184/2257, C_mod24 = 63/4, C_eff = 73423/2257.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, gcd, lcm, prod
from time import perf_counter
import argparse

S = 10 ** 24  # Fixed-point scale for directed integer arithmetic

D_PRIOR = F(20, 17)
DELTA = F(3, 20)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
C_MOD24 = F(63, 4)
C_EFF = F(73423, 2257)
ANCHOR_PAIR_CAP = F(15, 16) * D0  # 4860/2257, pointwise valid for ANY filtered subset S!


def cdiv(a, b):
    return (a + b - 1) // b


def fdiv(a, b):
    return a // b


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
            local.append((r ** j, hj))
        result = [(d * s, h * g) for d, h in result for s, g in local]
    return tuple(result)


def product_bound(q):
    ps = primes_upto(q - 1)
    p = F(1)
    for r in ps:
        if r >= 5:
            p *= 1 + cap(r) * (3 * r - 1) / (r - 1) ** 2
    return C_MOD24 * p / (q - 1) ** 2


def progressions(r, M, minimum=0):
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
    den = 1 - F(1, r ** period)
    for n in range(start, start + period):
        yield n, F(1, r ** n) / den


def local_pair_scaled(r, M, D, round_up=True):
    """Scaled integer dict representing local_pair(r, M, D) / S."""
    raw = defaultdict(F)
    for n, w in progressions(r, M):
        val = w * (D if n else 1)
        raw[(pow(r, n, M), pow(r, n, M))] += val
        for d, z in progressions(r, M, 1):
            val2 = w * z * D
            raw[(pow(r, n + d, M), pow(r, n, M))] += val2
            raw[(pow(r, n, M), pow(r, n + d, M))] += val2
    out = {}
    for k, v in raw.items():
        num = v.numerator * S
        out[k] = cdiv(num, v.denominator) if round_up else fdiv(num, v.denominator)
    return out


def local_1d_scaled(r, M, D, v_min, round_up=False):
    raw = defaultdict(F)
    if v_min == 0:
        raw[1] += 1
        for n, w in progressions(r, M, 1):
            raw[pow(r, n, M)] += D * w
    else:
        for n, w in progressions(r, M, v_min):
            raw[pow(r, n, M)] += D * w
    out = {}
    for k, v in raw.items():
        num = v.numerator * S
        out[k] = cdiv(num, v.denominator) if round_up else fdiv(num, v.denominator)
    return out


def conv_2d_scaled(a, b, M, round_up=True):
    """Convolve two S-scaled 2D dicts modulo M, returning S-scaled dict with directed rounding."""
    o = defaultdict(int)
    for (u, v), w in a.items():
        for (s, t), z in b.items():
            o[(u * s % M, v * t % M)] += w * z
    return {k: (cdiv(w, S) if round_up else fdiv(w, S)) for k, w in o.items()}


def conv_1d_scaled(a, b, M, round_up=False):
    o = defaultdict(int)
    for u, w in a.items():
        for s, z in b.items():
            o[(u * s) % M] += w * z
    return {k: (cdiv(w, S) if round_up else fdiv(w, S)) for k, w in o.items()}


def base_pair_exact(M, i, j):
    l2 = defaultdict(F)
    for n, w in progressions(2, M):
        l2[(pow(2, n, M), pow(2, n, M), min(n, 3), min(n, 3))] += w
        for d, z in progressions(2, M, 1):
            l2[(pow(2, n + d, M), pow(2, n, M), min(n + d, 3), min(n, 3))] += w * z
            l2[(pow(2, n, M), pow(2, n + d, M), min(n, 3), min(n + d, 3))] += w * z
    l3 = defaultdict(F)
    for n, w in progressions(3, M):
        l3[(pow(3, n, M), pow(3, n, M), min(n, 1), min(n, 1))] += w
        for d, z in progressions(3, M, 1):
            l3[(pow(3, n + d, M), pow(3, n, M), min(n + d, 1), min(n, 1))] += w * z
            l3[(pow(3, n, M), pow(3, n + d, M), min(n, 1), min(n + d, 1))] += w * z
    out = defaultdict(F)
    for (u, v, a, b), w in l2.items():
        for (s, t, c, d), z in l3.items():
            if allowed(i, a, c) and allowed(j, b, d):
                out[(u * s % M, v * t % M)] += w * z
    return {k: cdiv(v.numerator * S, v.denominator) for k, v in out.items()}


def base_1d_scaled(M, i, a_min, b_min):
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
    return {k: fdiv(v.numerator * S, v.denominator) for k, v in out.items()}


def q_wheel_upper_scaled(q, M, prior_ps):
    """Directed UPPER bound on Q_wheel(q, M) as Fraction(num, S)."""
    if M == 1:
        raw = product_bound(q)
        return F(cdiv(raw.numerator * S, raw.denominator), S)
    rest = {(1, 1): S}
    for r in prior_ps:
        if r >= 5:
            rest = conv_2d_scaled(rest, local_pair_scaled(r, M, cap(r), round_up=True), M, round_up=True)
    curr_raw = defaultdict(F)
    for a, w in progressions(q, M, 1):
        for b, z in progressions(q, M, 1):
            curr_raw[(pow(q, a, M), pow(q, b, M))] += w * z
    curr = {k: cdiv(v.numerator * S, v.denominator) for k, v in curr_raw.items()}
    rest = conv_2d_scaled(rest, curr, M, round_up=True)
    kept_sum = 0
    for i in (1, 2):
        for j in (1, 2):
            bp = base_pair_exact(M, i, j)
            prod_ij = conv_2d_scaled(bp, rest, M, round_up=True)
            for (u, v), w in prod_ij.items():
                if gcd(i * u + 1, M) == 1 and gcd(j * v + 1, M) == 1:
                    kept_sum += w
    return F(kept_sum, S)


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


def compute_head_delta(q, M, cutoff, dmax, ps_set):
    """Return delta_d (exact Fraction), h_map, and counts strictly for wheel-admissible rows."""
    delta = defaultdict(F)
    h_map = {}
    n_generic = 0
    n_wheel_adm = 0
    n_removed_in_wheel = 0
    for e, fac in smooth_orders(q, cutoff):
        v = dict(fac)
        bs = branches(v.get(2, 0), v.get(3, 0))
        n_generic += len(bs)
        k_bad = 0
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue  # Already removed by wheel M! ZERO double counting.
            n_wheel_adm += 1
            if p not in ps_set:
                k_bad += 1
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                k_bad += 1
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                k_bad += 1
        n_removed_in_wheel += k_bad
        if not k_bad:
            continue
        w = F(k_bad, e) * prod((cap(r) for r, _ in fac), start=F(1))
        for d, hd in divisor_weights(fac):
            if d <= dmax:
                delta[d] += w
                h_map[d] = hd
    return delta, h_map, n_generic, n_wheel_adm, n_removed_in_wheel


def compute_md_lower(q, M, prior_ps, d_list):
    """Compute rigorous LOWER bound on M_d^(W) as Fraction(num, S) for all d in d_list."""
    if M == 1:
        baseline = prod((1 + cap(r) / (r - 1) for r in prior_ps if r >= 5), start=F(1)) / (q - 1)
        out = {}
        for d in d_list:
            fac = dict(factors(d))
            a, b = fac.pop(2, 0), fac.pop(3, 0)
            i1 = geom(2, max(a, 1)) * geom(3, b) - geom(2, max(a, 3)) * geom(3, max(b, 1))
            i2 = geom(2, max(a, 2)) * geom(3, max(b, 1)) + int(a == 0 and b == 0)
            m = baseline * (i1 + i2)
            for r, v in fac.items():
                m *= cap(r) * geom(r, v) / (1 + cap(r) / (r - 1))
            out[d] = F(fdiv(m.numerator * S, m.denominator), S)
        return out

    # Precompute full odd-prime v=0 1D table once, and divide out r only when r | d
    odd_ps = [r for r in prior_ps if r >= 5]
    # Precompute local_1d_scaled(r, M, D, 0) for each odd prime r
    lr0 = {r: local_1d_scaled(r, M, cap(r), 0, round_up=False) for r in odd_ps}
    q_tab = local_1d_scaled(q, M, F(1), 1, round_up=False)
    # Build prefix/suffix products of lr0? Better: group d by its odd prime factor set!
    by_odd_set = defaultdict(list)
    for d in d_list:
        fac = dict(factors(d))
        a = fac.pop(2, 0)
        b = fac.pop(3, 0)
        odd_items = tuple(sorted(fac.items()))
        by_odd_set[tuple(r for r, _ in odd_items)].append((d, a, b, odd_items))

    # Full product with NO odd prime removed
    full_odd = {1: S}
    for r in odd_ps:
        full_odd = conv_1d_scaled(full_odd, lr0[r], M, round_up=False)
    full_odd_q = conv_1d_scaled(full_odd, q_tab, M, round_up=False)

    # Cache products removing a single prime set (tiny for dmax=200: at most 2 odd primes!)
    rest_cache = {(): full_odd_q}
    lr_v_cache = {}
    base_cache = {}

    out = {}
    for odd_primes, items in by_odd_set.items():
        if odd_primes not in rest_cache:
            # Recompute excluding odd_primes (rare sets; for d<=200 odd_primes has len<=2)
            excl = set(odd_primes)
            tab = {1: S}
            for r in odd_ps:
                if r not in excl:
                    tab = conv_1d_scaled(tab, lr0[r], M, round_up=False)
            rest_cache[odd_primes] = conv_1d_scaled(tab, q_tab, M, round_up=False)
        base_rest = rest_cache[odd_primes]
        for d, a, b, odd_items in items:
            tab = base_rest
            for r, v in odd_items:
                if (r, v) not in lr_v_cache:
                    lr_v_cache[(r, v)] = local_1d_scaled(r, M, cap(r), v, round_up=False)
                tab = conv_1d_scaled(tab, lr_v_cache[(r, v)], M, round_up=False)
            total_lo = 0
            for i in (1, 2):
                bkey = (i, a, b)
                if bkey not in base_cache:
                    base_cache[bkey] = base_1d_scaled(M, i, a, b)
                pi = conv_1d_scaled(base_cache[bkey], tab, M, round_up=False)
                total_lo += sum(w for x, w in pi.items() if gcd(i * x + 1, M) == 1)
            out[d] = F(total_lo, S)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--q', nargs='+', type=int, default=[29, 83, 251, 1009, 5003])
    ap.add_argument('--cutoff', type=int, default=1_000_000)
    ap.add_argument('--dmax', type=int, default=200)
    ap.add_argument('--wheel', type=int, default=35)
    args = ap.parse_args()

    print(f"Pinned Schedule: D_r={D_PRIOR} (r>=5), delta={DELTA}, 4*d*(1-d)={CHARGE_DEN}, D0={D0}, C_eff={C_EFF}, (15/16)*D0={ANCHOR_PAIR_CAP}")
    print(f"Cutoff: e <= {args.cutoff:,}, dmax={args.dmax}, Wheel M={args.wheel}")
    print("All internal bounds use exact integer arithmetic with directed rounding (S=1e24). Floats are display-only.\n")

    ps_set = set(primes_upto(2 * args.cutoff + 1))

    hdr = (
        f"{'q':>5s} | {'Q_raw':>11s} | {'Q_head':>11s} | {'Q_wheel':>11s} | {'Q_comb':>11s} "
        f"| {'head/raw':>8s} | {'whl/raw':>8s} | {'cmb/raw':>8s} | {'cmb/head':>8s} | {'stg_chg_eff':>11s} | {'stg_chg_1516':>12s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for q in args.q:
        t0 = perf_counter()
        prior_ps = primes_upto(q - 1)
        q_raw = product_bound(q)

        # 1) Head-only (M = 1)
        delta1, h1, n_gen, _, n_bad1 = compute_head_delta(q, 1, args.cutoff, args.dmax, ps_set)
        m1 = compute_md_lower(q, 1, prior_ps, delta1.keys())
        corr1 = 0
        for d, x in delta1.items():
            x_lo = F(fdiv(x.numerator * S, x.denominator), S)
            m_lo = m1[d]
            assert 0 <= x_lo <= m_lo, f"Invalid subtraction M=1 q={q} d={d}"
            c = h1[d] * x_lo * (2 * m_lo - x_lo)
            corr1 += fdiv(c.numerator * S, c.denominator)
        q_head = q_raw - F(corr1, S)

        # 2) Wheel-only (M = args.wheel)
        M = args.wheel
        q_wheel = q_wheel_upper_scaled(q, M, prior_ps)

        # 3) Combined (wheel M + head removal strictly in wheel-admissible rows)
        deltaM, hM, _, n_adm, n_badM = compute_head_delta(q, M, args.cutoff, args.dmax, ps_set)
        mM = compute_md_lower(q, M, prior_ps, deltaM.keys())
        corrM = 0
        for d, x in deltaM.items():
            x_lo = F(fdiv(x.numerator * S, x.denominator), S)
            m_lo = mM[d]
            assert 0 <= x_lo <= m_lo, f"Invalid subtraction M={M} q={q} d={d}: {float(x_lo)} > {float(m_lo)}"
            c = hM[d] * x_lo * (2 * m_lo - x_lo)
            corrM += fdiv(c.numerator * S, c.denominator)
        q_comb = q_wheel - F(corrM, S)
        assert 0 <= q_comb <= q_wheel

        # Stage charges:
        #   (a) ratio-applied C_eff: C_eff * (Q_comb / C_mod24) / (51/100)  (exact for unfiltered; reference)
        #   (b) 100% pointwise-rigorous for ANY filtered subset: (15/16) * D0 * Q_comb / (51/100)
        stg_eff = C_EFF * (q_comb / C_MOD24) / CHARGE_DEN
        stg_1516 = ANCHOR_PAIR_CAP * q_comb / CHARGE_DEN
        dt = perf_counter() - t0

        print(
            f"{q:5d} | {float(q_raw):11.8f} | {float(q_head):11.8f} | {float(q_wheel):11.8f} | {float(q_comb):11.8f} "
            f"| {float(q_head/q_raw):8.5f} | {float(q_wheel/q_raw):8.5f} | {float(q_comb/q_raw):8.5f} "
            f"| {float(q_comb/q_head):8.5f} | {float(stg_eff):11.8f} | {float(stg_1516):12.8f}  ({dt:.2f}s, bad={n_bad1}/{n_badM}/{n_gen})",
            flush=True,
        )


if __name__ == "__main__":
    main()
