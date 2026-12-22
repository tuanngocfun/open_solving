#!/usr/bin/env python3
"""W15A-01: Exact middle-band raw sum (29 <= q < 50,000) + wheel/head scaling analysis."""
from fractions import Fraction as F
from math import isqrt, log, prod
from w15a01_benchmark import (
    D_PRIOR, DELTA, CHARGE_DEN, D0, C_MOD24, C_EFF, ANCHOR_PAIR_CAP,
    primes_upto, product_bound, q_wheel_upper_scaled, S, cdiv
)

def exact_raw_midband():
    ps = primes_upto(50_000)
    # Use exact integer arithmetic with S = 10^24 upward rounding (like Codex tail_upper.py)
    prod_s = S
    bands = [
        (29, 100),
        (100, 300),
        (300, 1000),
        (1000, 5000),
        (5000, 15000),
        (15000, 50000),
    ]
    band_raw = {b: 0 for b in bands}
    total_raw = 0
    for r in ps:
        if r >= 5:
            den = 17 * (r - 1) ** 2
            if 29 <= r < 50_000:
                term = cdiv(prod_s, (r - 1) ** 2)
                total_raw += term
                for lo, hi in bands:
                    if lo <= r < hi:
                        band_raw[(lo, hi)] += term
                        break
            prod_s = cdiv(prod_s * (den + 20 * (3 * r - 1)), den)
    return bands, band_raw, total_raw, prod_s


def main():
    bands, band_raw, total_raw, _ = exact_raw_midband()
    fac_eff = C_EFF / CHARGE_DEN  # Exact for unfiltered raw sum (anchor-aware)
    fac_1516 = ANCHOR_PAIR_CAP * C_MOD24 / CHARGE_DEN
    fac_gen = D0 * C_MOD24 / CHARGE_DEN

    print("=== EXACT RAW MIDDLE-BAND SUM (29 <= q < 50,000), pinned D_r=20/17, delta=3/20 ===")
    print(f"Factor (anchor-aware C_eff / (51/100)) = {fac_eff} ({float(fac_eff):.6f})")
    print(f"Factor (generic D0*63/4 / (51/100))    = {fac_gen} ({float(fac_gen):.6f})")
    print(f"Factor (pointwise 15/16*D0*63/4 / .51) = {fac_1516} ({float(fac_1516):.6f})\n")

    print(f"{'Band':>14s} | {'raw_sum (C_eff)':>15s} | {'w=35 est (0.56)':>15s} | {'raw_sum (gen)':>13s}")
    print("-" * 66)
    for lo, hi in bands:
        rs = F(band_raw[(lo, hi)], S)
        ce = rs * fac_eff
        cg = rs * fac_gen
        print(f"[{lo:5d}, {hi:5d}) | {float(ce):15.6f} | {float(ce * F(56, 100)):15.6f} | {float(cg):13.6f}")
    tot_eff = F(total_raw, S) * fac_eff
    tot_gen = F(total_raw, S) * fac_gen
    tot_1516 = F(total_raw, S) * fac_1516
    print("-" * 66)
    print(f"{'TOTAL 29..50k':>14s} | {float(tot_eff):15.6f} | {float(tot_eff * F(56, 100)):15.6f} | {float(tot_gen):13.6f}")
    print(f"  (Total pointwise 15/16*D0 raw = {float(tot_1516):.6f})")

    # Benchmark anchor points from w15a01_benchmark.py (pinned D_r=20/17, cutoff=1M, dmax=200, M=35)
    # Exact ratios observed:
    #   q=29:   cmb/raw=0.15553, whl/raw=0.60556, head/raw=0.21243
    #   q=83:   cmb/raw=0.24413, whl/raw=0.58274, head/raw=0.38432
    #   q=251:  cmb/raw=0.34676, whl/raw=0.55327, head/raw=0.58018
    #   q=1009: cmb/raw=0.44124, whl/raw=0.56276, head/raw=0.76894
    #   q=5003: cmb/raw=0.50624, whl/raw=0.55756, head/raw=0.89986
    # Estimate band-by-band combined charge (conservative: use the HIGHER endpoint ratio in each band!)
    band_cmb_hi = {
        (29, 100): 0.24413,    # q=83 ratio (over-estimates 29..83)
        (100, 300): 0.34676,   # q=251 ratio (slightly under for 251..300)
        (300, 1000): 0.44124,  # q=1009 ratio
        (1000, 5000): 0.50624, # q=5003 ratio
        (5000, 15000): 0.558,  # ~wheel-35 only
        (15000, 50000): 0.558, # ~wheel-35 only
    }
    est_cmb = sum(float(F(band_raw[b], S) * fac_eff) * band_cmb_hi[b] for b in bands)
    print(f"\nEstimated midband [29, 50k) with Wheel-35 + Head-1M (C_eff): ~{est_cmb:.4f}")
    print(f"Estimated midband [29, 50k) with Wheel-35 + Head-1M (15/16*D0): ~{est_cmb * float(fac_1516/fac_eff):.4f}")

    # Test single-prime wheel ratios at q=29, 83, 251 for M = 5, 7, 11, 13
    print("\n=== SINGLE-PRIME WHEEL RATIOS (D_r=20/17, exact integer S=1e24) ===")
    for M in [5, 7, 11, 13]:
        row = []
        for q in [29, 83, 251]:
            prior = primes_upto(q - 1)
            raw = product_bound(q)
            qw = q_wheel_upper_scaled(q, M, prior)
            row.append(f"q={q}:{float(qw/raw):.5f}")
        print(f"  M={M:2d} (naive ((M-1)/M)^2={((M-1)/M)**2:.5f}):  " + "  ".join(row))

    # Compare M = 35 vs naive product of M=5 and M=7
    print("\n=== JOINT WHEEL M=35, 55, 77 AT q=29 ===")
    prior29 = primes_upto(28)
    raw29 = product_bound(29)
    for M in [35, 55, 77]:
        qw = q_wheel_upper_scaled(29, M, prior29)
        print(f"  q=29 M={M:2d}: ratio={float(qw/raw29):.6f}")


if __name__ == "__main__":
    main()
