#!/usr/bin/env python3
"""W15B-04: Re-certify Codex Wave 14 analytic suffix (tail_upper.py) with exact rationals.

Parameters identical to Codex Wave 14 tail_upper.py:
  X = 50,000,000
  S = 10^24 (directed ceiling)
  Rosser-Schoenfeld Thm 7: R = (579/577)^4, log X > 17 (since 11^17 < X * 4^17)
  D_r = 20/17, delta = 3/20 => 4*delta*(1-delta) = 51/100

Compares:
  1. Codex Wave 14 anchor-aware C_eff = 73423/2257
  2. W15A-02 decoupled exact     C_eff = 65500/2257
  3. W15B-04 coupled exact       C_eff = 11770945995591419762/420616723037386655

Finds the EXACT smallest prime cutoff q_0 (and exact smallest integer cutoff)
satisfying suffix(>= q_0) < 1/10 for each C_eff. Zero bare asserts, zero float64
in proved certification checks.
"""
import json
import os
import sys
import time
from fractions import Fraction as F
from math import isqrt

CODEX_DIR = "/working_dir/c_05ebc1c45a6b7b9d/artifacts/codex_wave14_research"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, CODEX_DIR)
from tail_verify import require

S = 10 ** 24
X = 50_000_000


def ceil_div(a, b):
    return (a + b - 1) // b


def ceil_1e12(fr):
    return ceil_div(fr.numerator * 10 ** 12, fr.denominator)


def main():
    t0 = time.time()
    # Load W15B-04 coupled C_eff from JSON
    json_path = os.path.join(OUT_DIR, "w15b04_coupled_results.json")
    with open(json_path) as f:
        data = json.load(f)
    C_COUPLED = F(int(data["C_eff_coupled_num"]), int(data["C_eff_coupled_den"]))
    C_W15A = F(65500, 2257)
    C_CODEX = F(73423, 2257)
    C_RAW = F(63, 4) * F(5184, 2257)

    # Sieve primes up to X = 50,000,000 (exact same recurrence as Codex tail_upper.py)
    keep = bytearray(b"\1") * (X + 1)
    keep[:2] = b"\0\0"
    for r in range(2, isqrt(X) + 1):
        if keep[r]:
            keep[r * r :: r] = b"\0" * ((X - r * r) // r + 1)

    # Store suffix contributions for primes r in [1000, 55000] so we can find exact smallest q_0 < 50,000
    prod_val = S
    raw50 = 0
    raw60 = 0
    count = 0
    saved = []  # (r, contrib) for primes r in [1000, 55000)
    r = keep.find(1, 2)
    while r >= 0:
        count += 1
        if r >= 5:
            den = 17 * (r - 1) ** 2
            c_r = ceil_div(prod_val, (r - 1) ** 2)
            if r >= 50_000:
                raw50 += c_r
            if r >= 60_000:
                raw60 += c_r
            if 1000 <= r < 50_000:
                saved.append((r, c_r))
            prod_val = ceil_div(prod_val * (den + 20 * (3 * r - 1)), den)
        r = keep.find(1, r + 1)

    # Exact replay checks against Codex Wave 14 tail_upper.py
    require(count == 3_001_134, f"prime count mismatch: {count}")
    require(prod_val == 3370970502813701229545391214, f"product replay mismatch: {prod_val}")
    require(raw60 == 1191076477121806498973, f"raw60 mismatch: {raw60}")
    require(11 ** 17 < X * 4 ** 17, "log threshold failed")

    # Exact analytic remainder > X (Rosser-Schoenfeld Thm 7)
    R = F(579, 577) ** 4
    I = F(1, X) * sum([F(1), F(4, 17), F(12, 17 ** 2), F(24, 17 ** 3), F(24, 17 ** 4)])
    rem = F(prod_val, S) * R * F(X, X - 1) ** 2 * I
    denom_delta = F(51, 100)  # 4 * (3/20) * (17/20)

    print("=== W15B-04 Analytic Suffix Re-Certification (X=50M, S=10^24, RS Thm 7, D_r=20/17, delta=3/20) ===")
    print(f"Verified prime count={count}, prod={prod_val}, raw60={raw60}, raw50={raw50}")
    print(f"Analytic remainder rem (ceil@1e12) = {ceil_1e12(rem)} / 10^12\n")

    print("--- At q_0 = 50,000 ---")
    print(f"{'Scheme':<28} {'C_eff':>12} | {'finite@1e12':>13} {'rem@1e12':>13} {'total@1e12':>13} | {'< 0.10?'}")
    print("-" * 95)
    for label, ceff in [
        ("Codex raw (63/4)*D0", C_RAW),
        ("Codex anchor 73423/2257", C_CODEX),
        ("W15A-02 exact 65500/2257", C_W15A),
        ("W15B-04 coupled exact", C_COUPLED),
    ]:
        fac = ceff / denom_delta
        fin = fac * F(raw50, S)
        tl = fac * rem
        tot = fin + tl
        ok = tot < F(1, 10)
        print(f"{label:<28} {float(ceff):>12.6f} | {ceil_1e12(fin):>13} {ceil_1e12(tl):>13} {ceil_1e12(tot):>13} | {ok}")

    # Verify Codex exact benchmark at q_0 = 50,000
    codex_50k = (C_CODEX / denom_delta) * (F(raw50, S) + rem)
    require(ceil_1e12(codex_50k) == 93506967501, f"Codex 50k mismatch: {ceil_1e12(codex_50k)}")

    # Walk backwards from 50,000 down to find the EXACT smallest prime cutoff q_0 with suffix(>= q_0) < 1/10!
    print("\n--- EXACT Smallest Certified Prime Cutoff q_0 with suffix(>= q_0) < 0.10 ---")
    print(f"{'Scheme':<28} {'q_0 (prime)':>11} {'prev prime':>11} | {'tot(>=q_0)@1e12':>16} {'tot(>=prev)@1e12':>17} | {'cut vs 50k'}")
    print("-" * 108)
    cutoffs = {}
    for label, ceff in [
        ("Codex anchor 73423/2257", C_CODEX),
        ("W15A-02 exact 65500/2257", C_W15A),
        ("W15B-04 coupled exact", C_COUPLED),
    ]:
        fac = ceff / denom_delta
        # Maximum allowable raw_sum + rem*S such that fac * (raw_sum/S + rem) < 1/10
        # i.e. (raw_sum + rem_scaled) * fac.num * 10 < fac.den * S
        cur_raw = raw50
        last_ok_q = 50_000
        last_ok_tot = fac * (F(raw50, S) + rem)
        first_fail_q = None
        first_fail_tot = None
        for r_p, c_p in reversed(saved):
            nxt_raw = cur_raw + c_p
            nxt_tot = fac * (F(nxt_raw, S) + rem)
            if nxt_tot < F(1, 10):
                cur_raw = nxt_raw
                last_ok_q = r_p
                last_ok_tot = nxt_tot
            else:
                first_fail_q = r_p
                first_fail_tot = nxt_tot
                break
        require(last_ok_tot < F(1, 10) and first_fail_tot >= F(1, 10), "cutoff bracketing failed")
        pct_cut = (1 - last_ok_q / 50_000) * 100
        print(f"{label:<28} {last_ok_q:>11,} {first_fail_q:>11,} | {ceil_1e12(last_ok_tot):>16} {ceil_1e12(first_fail_tot):>17} | {pct_cut:>9.2f}%")
        cutoffs[label] = {
            "q0_prime": last_ok_q,
            "q0_prev_prime": first_fail_q,
            "total_at_q0_ceil_1e12": ceil_1e12(last_ok_tot),
            "total_at_prev_ceil_1e12": ceil_1e12(first_fail_tot),
            "total_at_50k_ceil_1e12": ceil_1e12(fac * (F(raw50, S) + rem)),
        }

    # Save exact JSON summary
    out_summary = {
        "X": X,
        "S": str(S),
        "prime_count": count,
        "prod": str(prod_val),
        "raw50": str(raw50),
        "raw60": str(raw60),
        "rem_ceil_1e12": ceil_1e12(rem),
        "cutoffs": cutoffs,
    }
    sum_path = os.path.join(OUT_DIR, "w15b04_suffix_results.json")
    with open(sum_path, "w") as f:
        json.dump(out_summary, f, indent=2)
    print(f"\nSaved exact suffix certification to {sum_path}")
    print(f"Total runtime: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
