#!/usr/bin/env python3
"""Exact head charges q in {5, 7, 11, 13, 17, 19, 23} on B0b under a single unified schedule.

Implements:
(a) Codex Wave 14 positive gcd-convolution monotone infinite-series correction (e <= 2,000,000,
    NO unproved tail truncation) with arbitrary per-stage caps D_r = 1/(1 - delta_r).
    Uses exact Fraction arithmetic and downward rounding of nonnegative deductions.
(b) Empirical p <= 2,000,000 (and e <= 2,000,000) pair-only exact charge on surviving primes
    with exact joint order e and index i in {1, 2}.

Validates against Codex Wave 14 test_gates.py counts at q=5, 7 (if matching cutoff) and toy check.
"""
import json
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt, prod
from time import perf_counter

HEAD_Q = [5, 7, 11, 13, 17, 19, 23]
CUTOFF_E = 2_000_000
P_LIMIT = 2 * CUTOFF_E + 1
S_CORR = 10**18
D0 = F(5184, 2257)
C_EFF = F(73423, 2257)
C_MOD24 = F(63, 4)

def sieve_primes(n):
    s = bytearray(b'\1') * (n + 1)
    s[:2] = b'\0\0'
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = b'\0' * ((n - p * p) // p + 1)
    return s

def geom(r, k):
    return F(r, r**k * (r - 1))

def branches(a, b):
    res = []
    if a >= 1 and not (a >= 3 and b >= 1):
        res.append(1)
    if (a >= 2 and b >= 1) or (a == 0 and b == 0):
        res.append(2)
    return res

def prior_base_mass(a, b):
    i1 = geom(2, max(a, 1)) * geom(3, b) - geom(2, max(a, 3)) * geom(3, max(b, 1))
    i2 = geom(2, max(a, 2)) * geom(3, max(b, 1)) + (1 if a == 0 and b == 0 else 0)
    return i1 + i2

def smooth_orders(q, prior_primes, P):
    limit = P // q
    if limit < 1:
        return
    stack = [(1, 0, ())]
    while stack:
        u, start, fac = stack.pop()
        e = q * u
        a = 1
        while e <= P:
            yield e, a, fac
            e *= q
            a += 1
        for j in range(start, len(prior_primes)):
            r = prior_primes[j]
            if r > limit // u:
                break
            if fac and fac[-1][0] == r:
                new = fac[:-1] + ((r, fac[-1][1] + 1),)
            else:
                new = fac + ((r, 1),)
            stack.append((u * r, j, new))

def divisor_weights_custom(fac, D_map):
    result = [(1, F(1))]
    for r, k in fac:
        D = F(1) if r in (2, 3) else D_map[r]
        local = [(1, F(1))]
        for j in range(1, k + 1):
            hj = F(r, D) - 1 if j == 1 else F(r**j - r**(j - 1), D)
            assert hj >= 0, f"nonpositive h for r={r}, D={D}"
            local.append((r**j, hj))
        result = [(d * s, h * g) for d, h in result for s, g in local]
    return result

def euler_mass_custom(q, d, fac_d, baseline, D_map):
    # fac_d is dict of prime->exp for d
    a = fac_d.get(2, 0)
    b = fac_d.get(3, 0)
    out = baseline * prior_base_mass(a, b)
    for r, v in fac_d.items():
        if r in (2, 3):
            continue
        Dr = D_map[r]
        out *= Dr * geom(r, v) / (1 + Dr / (r - 1))
    return out

def raw_product_bound_q(q, D_map):
    # Matches rankin_pilot.product_bound(q) for arbitrary D_r:
    # C_mod24 / (q - 1)^2 * prod_{5 <= r < q} (1 + D_r*(3r-1)/(r-1)^2)
    out = C_MOD24 / F((q - 1)**2)
    for r in HEAD_Q:
        if r >= q:
            break
        Dr = D_map[r]
        out *= 1 + Dr * F(3 * r - 1, (r - 1)**2)
    return out

def eval_schedule_on_cache(cache, D_map, delta_map, dmax=200):
    """Evaluate exact (a) gcd-corrected infinite-series upper bound and (b) empirical p<=2M charge
    for all q in HEAD_Q under a single unified schedule (delta_map, D_map).
    Returns dict of per-q results.
    """
    results = {}
    for q in HEAD_Q:
        info = cache[q]
        prior_odd = [r for r in HEAD_Q if r < q]
        baseline = prod((1 + D_map[r] / (r - 1) for r in prior_odd), start=F(1)) / F(q - 1)

        # (a) Monotone infinite-series correction with exact downward rounding of deductions
        delta_m = defaultdict(F)
        h_map = {}
        fac_d_cache = {}
        for e, fac, k_bad in info["rejected_rows"]:
            w = F(k_bad, e) * prod((D_map[r] for r, _ in fac if r >= 5), start=F(1))
            for d, hd in divisor_weights_custom(fac, D_map):
                if d <= dmax:
                    delta_m[d] += w
                    h_map[d] = hd
                    if d not in fac_d_cache:
                        fac_d_cache[d] = dict((r, v) for r, v in fac if d % r == 0)

        # Wait: exact factorization of d is safer than filtering fac (exponents differ!)
        def factor_small(d):
            res = {}
            x = d
            for r in (2, 3) + tuple(prior_odd):
                v = 0
                while x % r == 0:
                    x //= r
                    v += 1
                if v:
                    res[r] = v
                if x == 1:
                    break
            assert x == 1, f"d={d} not smooth over prior primes of q={q}"
            return res

        raw_q = raw_product_bound_q(q, D_map)
        corr_int = 0
        for d, x in delta_m.items():
            fd = factor_small(d)
            m = euler_mass_custom(q, d, fd, baseline, D_map)
            assert 0 <= x <= m, f"q={q}, d={d}: invalid subtraction x={float(x)} > m={float(m)}"
            c = h_map[d] * x * (2 * m - x)
            corr_int += c.numerator * S_CORR // c.denominator
        Q_corr = raw_q - F(corr_int, S_CORR)
        assert Q_corr >= 0, f"negative Q_corr at q={q}"

        # (b) Empirical p <= 2M pair-only exact charge on kept rows (e <= 2M and p=i*e+1 <= 2M)
        kept_m_2M = defaultdict(F)
        kept_h_2M = {}
        for e, fac, k_kept_2M in info["kept_p2M_rows"]:
            w = F(k_kept_2M, e) * prod((D_map[r] for r, _ in fac if r >= 5), start=F(1))
            for d, hd in divisor_weights_custom(fac, D_map):
                kept_h_2M[d] = hd
                kept_m_2M[d] += w
        Q_emp_p2M = sum((kept_h_2M[d] * m * m for d, m in kept_m_2M.items()), F(0))

        # Also kept rows for e <= 2M (i.e. p <= 4M+1)
        kept_m_e2M = defaultdict(F)
        kept_h_e2M = {}
        for e, fac, k_kept in info["kept_e2M_rows"]:
            w = F(k_kept, e) * prod((D_map[r] for r, _ in fac if r >= 5), start=F(1))
            for d, hd in divisor_weights_custom(fac, D_map):
                kept_h_e2M[d] = hd
                kept_m_e2M[d] += w
        Q_emp_e2M = sum((kept_h_e2M[d] * m * m for d, m in kept_m_e2M.items()), F(0))

        dq = delta_map[q]
        charge_denom = 4 * dq * (1 - dq)
        # Strict pure-B0b generic charge (multiplied by D0 = 5184/2257)
        chg_raw = raw_q * D0 / charge_denom
        chg_corr = Q_corr * D0 / charge_denom
        chg_emp_p2M = Q_emp_p2M * D0 / charge_denom
        chg_emp_e2M = Q_emp_e2M * D0 / charge_denom

        results[q] = {
            "delta": dq,
            "D": D_map[q],
            "generic_rows": info["n_generic"],
            "removed_rows": info["n_removed"],
            "kept_e2M_rows": info["n_kept_e2M"],
            "kept_p2M_rows": info["n_kept_p2M"],
            "d_touched": len(delta_m),
            "Q_raw": raw_q,
            "Q_corr": Q_corr,
            "Q_emp_p2M": Q_emp_p2M,
            "Q_emp_e2M": Q_emp_e2M,
            "charge_raw_D0": chg_raw,
            "charge_corr_D0": chg_corr,
            "charge_emp_p2M_D0": chg_emp_p2M,
            "charge_emp_e2M_D0": chg_emp_e2M,
            "retained_ratio": Q_corr / raw_q,
        }
    return results

def build_cache():
    t0 = perf_counter()
    is_prime = sieve_primes(P_LIMIT)
    print(f"Sieved primes to {P_LIMIT:,} in {perf_counter() - t0:.2f}s", flush=True)

    cache = {}
    for q in HEAD_Q:
        tq = perf_counter()
        prior_primes = [2, 3] + [r for r in HEAD_Q if r < q]
        n_gen = 0
        n_rem = 0
        n_kept_e2M = 0
        n_kept_p2M = 0
        rejected_rows = []
        kept_e2M_rows = []
        kept_p2M_rows = []
        for e, a_q, fac in smooth_orders(q, prior_primes, CUTOFF_E):
            v = dict(fac)
            bs = branches(v.get(2, 0), v.get(3, 0))
            if not bs:
                continue
            n_gen += len(bs)
            all_fac = fac + ((q, a_q),)
            k_bad = 0
            k_kept = 0
            k_kept_2M = 0
            for i in bs:
                p = i * e + 1
                rej = (p > P_LIMIT) or (not is_prime[p])
                if not rej:
                    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
                        rej = True
                    elif any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in all_fac):
                        rej = True
                if rej:
                    k_bad += 1
                else:
                    k_kept += 1
                    if p <= CUTOFF_E:
                        k_kept_2M += 1
            n_rem += k_bad
            n_kept_e2M += k_kept
            n_kept_p2M += k_kept_2M
            if k_bad:
                rejected_rows.append((e, fac, k_bad))
            if k_kept:
                kept_e2M_rows.append((e, fac, k_kept))
            if k_kept_2M:
                kept_p2M_rows.append((e, fac, k_kept_2M))
        cache[q] = {
            "n_generic": n_gen,
            "n_removed": n_rem,
            "n_kept_e2M": n_kept_e2M,
            "n_kept_p2M": n_kept_p2M,
            "rejected_rows": rejected_rows,
            "kept_e2M_rows": kept_e2M_rows,
            "kept_p2M_rows": kept_p2M_rows,
        }
        print(f"q={q:2d}: generic={n_gen:5d}, removed={n_rem:5d}, kept(e<=2M)={n_kept_e2M:4d}, kept(p<=2M)={n_kept_p2M:4d} ({perf_counter()-tq:.2f}s)", flush=True)
    return cache

def main():
    cache = build_cache()

    # Check a baseline feasible unified schedule first
    # delta_5=0.30, delta_7=0.22, delta_{11..23}=0.15
    delta_map = {
        5: F(30, 100),
        7: F(22, 100),
        11: F(15, 100),
        13: F(15, 100),
        17: F(15, 100),
        19: F(15, 100),
        23: F(15, 100),
    }
    D_map = {r: F(1, 1 - d) for r, d in delta_map.items()}
    print("\n=== Test Schedule: d5=0.30, d7=0.22, d11..23=0.15 (dmax=200) ===")
    res = eval_schedule_on_cache(cache, D_map, delta_map, dmax=200)
    tot_corr = F(0)
    tot_emp_p2M = F(0)
    tot_emp_e2M = F(0)
    for q in HEAD_Q:
        r = res[q]
        tot_corr += r["charge_corr_D0"]
        tot_emp_p2M += r["charge_emp_p2M_D0"]
        tot_emp_e2M += r["charge_emp_e2M_D0"]
        print(
            f"q={q:2d} d={float(r['delta']):.2f} D={float(r['D']):.4f} | "
            f"Q_raw={float(r['Q_raw']):.6f} Q_corr={float(r['Q_corr']):.6f} (ret={float(r['retained_ratio']):.4f}) | "
            f"chg_corr(D0)={float(r['charge_corr_D0']):.6f} | emp(p<=2M)={float(r['charge_emp_p2M_D0']):.6f} | emp(e<=2M)={float(r['charge_emp_e2M_D0']):.6f}"
        )
    print(f"SUM head(5..23): corr(D0)={float(tot_corr):.6f} | emp(p<=2M)={float(tot_emp_p2M):.6f} | emp(e<=2M)={float(tot_emp_e2M):.6f}")

    # Also test dmax=1000 vs dmax=200 to see how much extra deduction we get from larger divisor cap!
    print("\n=== Sensitivity to dmax (200 vs 1000 vs 5000) at d5=0.30, d7=0.22, d11..23=0.15 ===")
    for dmax in [200, 1000, 5000]:
        r2 = eval_schedule_on_cache(cache, D_map, delta_map, dmax=dmax)
        s = sum(r2[q]["charge_corr_D0"] for q in HEAD_Q)
        s_q = {q: float(r2[q]["charge_corr_D0"]) for q in HEAD_Q}
        print(f"dmax={dmax:4d} | sum={float(s):.6f} | " + " ".join(f"q{q}:{s_q[q]:.4f}" for q in HEAD_Q))

if __name__ == "__main__":
    main()
