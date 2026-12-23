#!/usr/bin/env python3
"""
Standalone Verifier 2 (Wave 36 Direction 2):
- Exact S = 10^24 Wave 35 [B] ledger decomposition & breakeven thresholds for < 2.0.
- Verifies W36-Council 2's OVERCLAIM catch on single-prime q=23 vs CONDITIONAL GO
  on full-range r in [23, 199] per-prime tight alpha_r^{max} under c = 1 Euler model.
Zero bare asserts; python3 -B -O safe.
"""
import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


def verify_s1024_breakeven():
    S = 10 ** 24
    q57 = 484291564834747544920862
    q11 = 91470185241586449506653
    q13 = 65161066421517072831985
    q17 = 38677164880733094967485
    q19 = 36997964876771778088753
    q23 = 48276032915598039708568
    prefix = 959167631323073301264047
    tail = 1112156574132267947779094
    total_B = 2071324205455341249043141

    check(prefix + tail == total_B, "prefix + tail != total_B")
    q29_97 = prefix - (q57 + q11 + q13 + q17 + q19 + q23)
    check(q29_97 == 194293652152119321239741, f"q29_97 mismatch: {q29_97}")

    q_ge_23 = q23 + q29_97 + tail
    check(q_ge_23 == 1354726259199985308727403, f"q_ge_23 mismatch: {q_ge_23}")

    excess = total_B - 2 * S
    check(excess == 71324205455341249043141, "excess mismatch")
    breakeven_pct = float(Fraction(excess, q_ge_23)) * 100.0
    check(abs(breakeven_pct - 5.264843) < 1e-4, f"breakeven pct unexpected: {breakeven_pct}")

    # Literal c=1 Euler product on 23 <= r <= 199 (38 primes)
    r_primes = [r for r in sieve_primes(210) if r >= 23]
    check(len(r_primes) == 38 and r_primes[0] == 23 and r_primes[-1] == 199, "r_primes [23..199] mismatch")
    ref_prod = 1.0
    for r in r_primes:
        ref_prod *= (1.0 + (3.0 / 17.0) / r)
    check(abs(ref_prod - 1.090842) < 1e-5, f"ref_prod mismatch: {ref_prod}")

    # Single-prime q=23 only under c=1 Euler model (exposes W36-S3 linear overclaim)
    d23_max = 1.0 / (1.0 - 0.086834)
    p23_only = ref_prod / (1.0 + (3.0 / 17.0) / 23.0) * (1.0 + (d23_max - 1.0) / 23.0)
    ratio_23_only = p23_only / ref_prod
    tot_23_only_ge23 = (total_B - q_ge_23 + q_ge_23 * ratio_23_only) / S
    check(tot_23_only_ge23 > 2.06, f"Expected > 2.06 for q=23 only, got {tot_23_only_ge23}")

    # Binary search critical uniform delta_r on [23..199] under c=1 Euler product
    lo, hi = 0.0, 3.0 / 17.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        prod_m = 1.0
        for r in r_primes:
            prod_m *= (1.0 + mid / r)
        new_tot = (total_B - q_ge_23) / S + (q_ge_23 / S) * (prod_m / ref_prod)
        if new_tot < 2.0:
            lo = mid
        else:
            hi = mid
    check(abs(lo - 0.06663040) < 1e-6, f"delta_crit mismatch: {lo}")

    # Full-range per-prime tight alpha_r^{max} ~ 1.35/r check (conservative upper 1.4/r)
    prod_tight = 1.0
    for r in r_primes:
        alpha_r = 0.086834 if r == 23 else min(0.14, 1.40 / r)
        d_r = 1.0 / (1.0 - alpha_r)
        prod_tight *= (1.0 + (d_r - 1.0) / r)
    ratio_full = prod_tight / ref_prod
    tot_full_ge23 = (total_B - q_ge_23) / S + (q_ge_23 / S) * ratio_full
    tot_full_tail = (total_B - tail) / S + (tail / S) * ratio_full
    check(tot_full_ge23 < 2.0 and tot_full_tail < 2.0, "Full-range tight alpha_r failed < 2.0")
    print(
        f"[PASS] BBMST Tail & <2.0 Audit: q>=23 breakeven={breakeven_pct:.4f}% (delta_crit={lo:.8f}); "
        f"q=23 only Euler={tot_23_only_ge23:.6f} (OVERCLAIM confirmed); "
        f"full [23..199] tight alpha_r (1.40/r) => q>=23:{tot_full_ge23:.6f}, tail:{tot_full_tail:.6f} (<2.0 CONDITIONAL GO)."
    )


if __name__ == "__main__":
    verify_s1024_breakeven()
