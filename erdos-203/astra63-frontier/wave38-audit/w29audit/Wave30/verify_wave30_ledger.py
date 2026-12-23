#!/usr/bin/env python3
"""Independent Wave 30 ledger verifier (pure integer, zero floats, python3 -B -O safe)."""
import json
import pathlib
import sys

def fail(msg):
    print(f"WAVE30_LEDGER_VERIFY: FAIL -> {msg}", file=sys.stderr)
    sys.exit(1)

def main():
    here = pathlib.Path(__file__).resolve().parent
    data = json.loads((here.joinpath("wave30_master_ledger.json")).read_text(encoding="utf-8"))
    S = int(data["scale_S"])
    if S != 10**24:
        fail(f"scale_S mismatch: {S}")

    prime_sum = 0
    w29_sum = 0
    w30_sum = 0
    delta_sum = 0
    prefix_w29 = 0
    prefix_w30 = 0
    for b in data["bands"]:
        prime_sum += int(b["prime_count"])
        w29_b = int(b["w29_baseline_S"])
        d_b = int(b["w30_delta_S"])
        w30_b = int(b["w30_value_S"])
        if w29_b + d_b != w30_b:
            fail(f"band arithmetic mismatch for {b['band']}")
        w29_sum += w29_b
        w30_sum += w30_b
        delta_sum += d_b
        if b["band"] in ("[5, 7]", "[11, 23]", "[29, 97]"):
            prefix_w29 += w29_b
            prefix_w30 += w30_b

    tot = data["totals"]
    if prime_sum != int(tot["finite_prime_count"]) or prime_sum != 1770:
        fail(f"prime bijection mismatch: {prime_sum}")
    if prefix_w29 != int(tot["w29_prefix_q_le_97_S"]):
        fail("w29 prefix mismatch")
    if prefix_w30 != int(tot["w30_prefix_q_le_97_S5_plus_S3_S4_S"]):
        fail("w30 prefix mismatch")
    if prefix_w30 >= S:
        fail("w30 prefix is NOT below 1.0")
    if prefix_w30 - S != int(tot["w30_prefix_margin_below_1_S"]):
        fail("w30 prefix margin mismatch")
    if w29_sum != int(tot["w29_finite_1770_S"]):
        fail("w29 finite mismatch")
    if w30_sum != int(tot["w30_finite_1770_S"]):
        fail("w30 finite mismatch")

    w29_suf = int(tot["w29_suffix_15187_inf_S"])
    w30_suf = int(tot["w30_suffix_15187_inf_prefix1009_S"])
    if w29_suf + int(tot["w30_suffix_prefix1009_delta_S"]) != w30_suf:
        fail("suffix prefix=1009 delta mismatch")
    if w29_sum + w29_suf != int(tot["w29_global_S"]):
        fail("w29 global mismatch")
    if w30_sum + w29_suf != int(tot["w30_global_conservative_S"]):
        fail("w30 conservative global mismatch")
    if w30_sum + w30_suf != int(tot["w30_global_tightened_suffix_S"]):
        fail("w30 tightened global mismatch")

    print("WAVE30_LEDGER_VERIFY: PASS")
    print(f"  primes_checked: {prime_sum}/1770")
    print(f"  w30_prefix_q_le_97_S: {prefix_w30} (< S by {S - prefix_w30})")
    print(f"  w30_global_conservative_S: {w30_sum + w29_suf}")
    print(f"  w30_global_tightened_suffix_S: {w30_sum + w30_suf}")

if __name__ == "__main__":
    main()
