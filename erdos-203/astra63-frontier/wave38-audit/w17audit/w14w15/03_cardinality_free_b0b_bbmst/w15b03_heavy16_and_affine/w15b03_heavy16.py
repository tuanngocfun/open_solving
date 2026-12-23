#!/usr/bin/env python3
"""W15B-03: Exhaustive certified computation on the heavy 16-prime band 29 <= q <= 97.

All bounds use exact integer arithmetic with directed rounding (S = 10^24) or Fractions.
NO float64 enters any bound. Floats are strictly display-only.

Pinned Codex Wave 14 schedule:
  D_2 = D_3 = 1, D_r = 20/17 (r >= 5),
  delta_q = 3/20 (4*delta*(1-delta) = 51/100), C_q = 1,
  D0 = 5184/2257, C_mod24 = 63/4, C_eff_codex = 73423/2257,
  W15A-02 proved all-8-anchor alpha_exact(A, B) <= 7/8 pointwise => (7/8)*D0 = 4536/2257.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, gcd, prod
from time import perf_counter
import argparse
import json

S = 10 ** 24

D_PRIOR = F(20, 17)
DELTA = F(3, 20)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
C_MOD24 = F(63, 4)
C_EFF_CODEX = F(73423, 2257)
C_EFF_W15A02 = F(65500, 2257)
CAP_W15A01 = F(15, 16) * D0   # 4860/2257
CAP_W15A02 = F(7, 8) * D0     # 4536/2257

Q16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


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


def is_prime_det(n, ps_list, ps_set):
    """Deterministic primality test: lookup for small n, trial division up to sqrt(n) or Miller-Rabin."""
    if n in ps_set:
        return True
    if n < 2:
        return False
    # For n < 10^12, deterministic bases (2, 3, 5, 7, 11) suffice (Jaeschke 1993)
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def compute_head_delta(q, M, cutoff, dmax, ps_set, save_survivors=False):
    delta = defaultdict(F)
    h_map = {}
    n_generic = 0
    n_wheel_adm = 0
    n_removed_in_wheel = 0
    survivors = [] if save_survivors else None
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
            bad = False
            if p not in ps_set:
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            elif save_survivors:
                survivors.append((p, e, i, v.get(2, 0), v.get(3, 0), fac))
        n_removed_in_wheel += k_bad
        if not k_bad:
            continue
        w = F(k_bad, e) * prod((cap(r) for r, _ in fac), start=F(1))
        for d, hd in divisor_weights(fac):
            if d <= dmax:
                delta[d] += w
                h_map[d] = hd
    return delta, h_map, n_generic, n_wheel_adm, n_removed_in_wheel, survivors


def compute_md_lower(q, M, prior_ps, d_list):
    odd_ps = [r for r in prior_ps if r >= 5]
    lr0 = {r: local_1d_scaled(r, M, cap(r), 0, round_up=False) for r in odd_ps}
    q_tab = local_1d_scaled(q, M, F(1), 1, round_up=False)
    by_odd_set = defaultdict(list)
    for d in d_list:
        fac = dict(factors(d))
        a = fac.pop(2, 0)
        b = fac.pop(3, 0)
        odd_items = tuple(sorted(fac.items()))
        by_odd_set[tuple(r for r, _ in odd_items)].append((d, a, b, odd_items))

    full_odd = {1: S}
    for r in odd_ps:
        full_odd = conv_1d_scaled(full_odd, lr0[r], M, round_up=False)
    full_odd_q = conv_1d_scaled(full_odd, q_tab, M, round_up=False)

    rest_cache = {(): full_odd_q}
    lr_v_cache = {}
    base_cache = {}

    # Also cache single-prime exclusions via prefix/suffix products for speed at dmax=1000
    out = {}
    for odd_primes, items in by_odd_set.items():
        if odd_primes not in rest_cache:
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
    ap.add_argument('--q', nargs='+', type=int, default=Q16)
    ap.add_argument('--cutoff', type=int, default=2_000_000)
    ap.add_argument('--dmax', type=int, default=1000)
    ap.add_argument('--wheel', type=int, default=35)
    ap.add_argument('--out-json', type=str, default='')
    args = ap.parse_args()

    t_start = perf_counter()
    print(f"=== W15B-03 Exhaustive Certified Heavy-16-Prime Run ===")
    print(f"Schedule: D_r={D_PRIOR} (r>=5), delta={DELTA}, 4*d*(1-d)={CHARGE_DEN}, C_q=1")
    print(f"D0={D0} ({float(D0):.8f}), C_mod24={C_MOD24}, C_eff_codex={C_EFF_CODEX} ({float(C_EFF_CODEX):.8f})")
    print(f"W15A-02 pointwise cap: (7/8)*D0 = {CAP_W15A02} ({float(CAP_W15A02):.8f}) vs W15A-01 (15/16)*D0 = {CAP_W15A01} ({float(CAP_W15A01):.8f})")
    print(f"Cutoff: e <= {args.cutoff:,}, dmax={args.dmax}, Wheel M={args.wheel}")
    print("Internal bounds: pure integer arithmetic with directed rounding (S=10^24) / Fractions. Floats display-only.\n")

    ps_set = set(primes_upto(2 * args.cutoff + 1))

    hdr = (
        f"{'q':>3s} | {'Q_raw':>10s} | {'Q_wheel':>10s} | {'Q_comb':>10s} | {'cmb/raw':>7s} | "
        f"{'stg_raw_cod':>11s} | {'stg_1516':>10s} | {'stg_78':>10s} | {'surv':>5s} | {'bad/adm/gen':>16s} | {'time':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))

    tot_q_raw = F(0)
    tot_q_wheel = F(0)
    tot_q_comb = F(0)
    tot_stg_raw_cod = F(0)
    tot_stg_raw_w15a02 = F(0)
    tot_stg_1516 = F(0)
    tot_stg_78 = F(0)
    rows_out = []

    for q in args.q:
        t0 = perf_counter()
        prior_ps = primes_upto(q - 1)
        q_raw = product_bound(q)
        q_wheel = q_wheel_upper_scaled(q, args.wheel, prior_ps)
        deltaM, hM, n_gen, n_adm, n_badM, _ = compute_head_delta(q, args.wheel, args.cutoff, args.dmax, ps_set)
        mM = compute_md_lower(q, args.wheel, prior_ps, list(deltaM.keys()))
        corrM = 0
        for d, x in deltaM.items():
            x_lo = F(fdiv(x.numerator * S, x.denominator), S)
            m_lo = mM[d]
            assert 0 <= x_lo <= m_lo, f"Invalid subtraction q={q} d={d}"
            c = hM[d] * x_lo * (2 * m_lo - x_lo)
            corrM += fdiv(c.numerator * S, c.denominator)
        q_comb = q_wheel - F(corrM, S)
        assert 0 <= q_comb <= q_wheel

        # Stage charges (all divided by 4*delta*(1-delta) = 51/100)
        stg_raw_cod = (C_EFF_CODEX * (q_raw / C_MOD24)) / CHARGE_DEN
        stg_raw_w15a02 = (C_EFF_W15A02 * (q_raw / C_MOD24)) / CHARGE_DEN
        stg_1516 = (CAP_W15A01 * q_comb) / CHARGE_DEN
        stg_78 = (CAP_W15A02 * q_comb) / CHARGE_DEN
        n_surv = n_adm - n_badM

        tot_q_raw += q_raw
        tot_q_wheel += q_wheel
        tot_q_comb += q_comb
        tot_stg_raw_cod += stg_raw_cod
        tot_stg_raw_w15a02 += stg_raw_w15a02
        tot_stg_1516 += stg_1516
        tot_stg_78 += stg_78

        dt = perf_counter() - t0
        print(
            f"{q:3d} | {float(q_raw):10.7f} | {float(q_wheel):10.7f} | {float(q_comb):10.7f} | {float(q_comb/q_raw):7.5f} | "
            f"{float(stg_raw_cod):11.7f} | {float(stg_1516):10.7f} | {float(stg_78):10.7f} | {n_surv:5d} | "
            f"{n_badM:5d}/{n_adm:5d}/{n_gen:5d} | {dt:5.2f}s",
            flush=True,
        )
        rows_out.append({
            "q": q,
            "Q_raw": str(q_raw), "Q_raw_f": float(q_raw),
            "Q_wheel": str(q_wheel), "Q_wheel_f": float(q_wheel),
            "Q_comb": str(q_comb), "Q_comb_f": float(q_comb),
            "cmb_over_raw": float(q_comb / q_raw),
            "stg_raw_cod": float(stg_raw_cod),
            "stg_raw_w15a02": float(stg_raw_w15a02),
            "stg_1516": float(stg_1516),
            "stg_78": float(stg_78),
            "n_gen": n_gen, "n_adm": n_adm, "n_bad": n_badM, "n_surv": n_surv,
            "n_d": len(deltaM),
        })

    print("-" * len(hdr))
    print(
        f"SUM | {float(tot_q_raw):10.7f} | {float(tot_q_wheel):10.7f} | {float(tot_q_comb):10.7f} | {float(tot_q_comb/tot_q_raw):7.5f} | "
        f"{float(tot_stg_raw_cod):11.7f} | {float(tot_stg_1516):10.7f} | {float(tot_stg_78):10.7f} |"
    )
    print(f"\nTotal runtime: {perf_counter() - t_start:.2f}s")
    print(f"Summary across {len(args.q)} primes:")
    print(f"  Raw Codex subtotal (C_eff=73423/2257)          = {float(tot_stg_raw_cod):.8f}")
    print(f"  Raw W15A-02 subtotal (C_eff=65500/2257)        = {float(tot_stg_raw_w15a02):.8f}")
    print(f"  M={args.wheel} + head(e<={args.cutoff:,}, d<={args.dmax}) + (15/16)D0  = {float(tot_stg_1516):.8f}  (ratio vs Raw Codex: {float(tot_stg_1516/tot_stg_raw_cod):.5f})")
    print(f"  M={args.wheel} + head(e<={args.cutoff:,}, d<={args.dmax}) + (7/8)D0    = {float(tot_stg_78):.8f}  (ratio vs Raw Codex: {float(tot_stg_78/tot_stg_raw_cod):.5f})")
    print(f"  Q_comb exact sum ratio vs Q_raw                = {float(tot_q_comb/tot_q_raw):.6f}")
    print(f"  Reduction factor (Raw Codex / Certified 7/8D0) = {float(tot_stg_raw_cod/tot_stg_78):.4f}x")

    if args.out_json:
        with open(args.out_json, 'w') as fh:
            json.dump({
                "cutoff": args.cutoff,
                "dmax": args.dmax,
                "wheel": args.wheel,
                "totals": {
                    "Q_raw": float(tot_q_raw),
                    "Q_wheel": float(tot_q_wheel),
                    "Q_comb": float(tot_q_comb),
                    "stg_raw_cod": float(tot_stg_raw_cod),
                    "stg_raw_w15a02": float(tot_stg_raw_w15a02),
                    "stg_1516": float(tot_stg_1516),
                    "stg_78": float(tot_stg_78),
                },
                "rows": rows_out,
            }, fh, indent=2)


if __name__ == "__main__":
    main()
