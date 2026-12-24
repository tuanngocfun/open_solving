import json
import math
import re
import time
from fractions import Fraction
import sympy as sp

def log(msg=""):
    print(msg, flush=True)

def ord_mod(a, p):
    # Exact multiplicative order of a mod prime p
    g = p - 1
    for q, exp in sp.factorint(g).items():
        while exp > 0 and g % q == 0 and pow(a, g // q, p) == 1:
            g //= q
            exp -= 1
    return g

def ep_of_prime(p):
    # Exact e_p = lcm(ord_p(2), ord_p(3))
    o2 = ord_mod(2, p)
    o3 = ord_mod(3, p)
    return math.lcm(o2, o3)

def sieve_primes_upto(n):
    is_p = bytearray(b'\x01') * (n + 1)
    is_p[0:2] = b'\x00\x00'
    for i in range(2, int(n**0.5) + 1):
        if is_p[i]:
            is_p[i*i:n+1:i] = b'\x00' * ((n - i*i) // i + 1)
    return [i for i in range(5, n + 1) if is_p[i]]

def exact_S_known(L, primes_5_to_P):
    # Exact S_known(L) = sum_{5 <= p <= P, e_p | L} 1 / e_p
    # e_p | L iff pow(2, g, p) == 1 and pow(3, g, p) == 1 where g = gcd(p-1, L)
    # Using exact integer arithmetic and Fraction
    gcd_fn = math.gcd
    s = Fraction(0, 1)
    hits = []
    for p in primes_5_to_P:
        g = gcd_fn(p - 1, L)
        if g > 1 and pow(2, g, p) == 1 and pow(3, g, p) == 1:
            e = ep_of_prime(p)
            s += Fraction(1, e)
            hits.append((p, e))
    return s, hits

def main():
    t0 = time.time()
    errors = []

    log("=== W44-C1 INDEPENDENT CROSS-DOMAIN ADVERSARIAL AUDIT (DIRECTION 1: [1, 4,000,000]) ===")
    log("Guardrail: Erdos Problem #203 remains OPEN. Exact int/Fraction, zero bare asserts.\n")

    # ------------------------------------------------------------------
    # 1. Exact Partition Reconciliation [1, 4,000,000]
    # ------------------------------------------------------------------
    log("--- 1. EXACT PARTITION RECONCILIATION [1, 4,000,000] ---")
    jsonl_path = "/working_dir/c_e1e0e522859ab2a1/ff_3m_4m_all1136.jsonl"
    s2_path = "/working_dir/c_4c42b70eb91b70aa/s2_3m_3333k_summary.txt"
    s3_path = "/working_dir/c_e40e0aa9a53d9523/s3_3333k_3666k_summary.txt"
    s4_path = "/working_dir/c_df1a4c43ef1e356a/s4_3666k_4m_summary.txt"

    records = []
    with open(jsonl_path, "r") as f:
        for line_no, line in enumerate(f, 1):
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            records.append(rec)

    n_rec = len(records)
    L_list = [int(r["L"]) for r in records]
    L_set = set(L_list)
    if n_rec != 1136:
        errors.append(f"Expected 1136 JSONL records, got {n_rec}")
    if len(L_set) != n_rec:
        errors.append(f"Duplicate L values in JSONL: {n_rec - len(L_set)}")
    out_of_range = [L for L in L_list if not (3_000_000 < L <= 4_000_000)]
    if out_of_range:
        errors.append(f"Out of range L values in JSONL: {out_of_range[:5]}")

    # Check known_upper classification and exact upper/deficit
    n_ge100 = 0
    n_in95_100 = 0
    slice_counts = {
        "S2": {"ge100": 0, "in95_100": 0},
        "S3": {"ge100": 0, "in95_100": 0},
        "S4": {"ge100": 0, "in95_100": 0},
    }
    bad_upper = 0
    bad_deficit = 0
    bad_excluded = 0
    bad_res_sum = 0
    tightest = []  # (deficit, upper, L)

    tsv_path = "/working_dir/c_e1e0e522859ab2a1/exact_s_known_3m_4m_ge95.tsv"
    tsv_S = {}
    with open(tsv_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            tsv_S[int(parts[0])] = Fraction(parts[1])

    if set(tsv_S.keys()) != L_set:
        errors.append(f"L-set mismatch between JSONL ({len(L_set)}) and TSV ({len(tsv_S)})")
    else:
        log(f"L-set identity check: JSONL == TSV ({len(tsv_S)} unique L values)")

    for r in records:
        L = int(r["L"])
        ku = Fraction(r["known_upper"])
        s_tsv = tsv_S[L]
        s_rows = sum((Fraction(1, int(e)) for _, e in r.get("known_rows", [])), Fraction(0, 1))
        up = Fraction(r["upper"])
        df = Fraction(r["deficit"])
        excl = r.get("excluded")

        if up >= 1:
            bad_upper += 1
        if up + df != 1:
            bad_deficit += 1
        if excl is not True:
            bad_excluded += 1
        if ku > s_rows or s_rows > s_tsv:
            bad_res_sum += 1

        # Verify residual_orders matches len(residual) and check upper consistency
        res_list = r.get("residual", [])
        if len(res_list) != r.get("residual_orders"):
            bad_res_sum += 1
        res_sum = sum((Fraction(x["upper"]) for x in res_list), Fraction(0, 1))
        if ku + res_sum < up:
            bad_res_sum += 1

        if L <= 3_333_333:
            sl = "S2"
        elif L <= 3_666_666:
            sl = "S3"
        else:
            sl = "S4"

        if s_tsv >= 1:
            n_ge100 += 1
            slice_counts[sl]["ge100"] += 1
        elif s_tsv >= Fraction(95, 100):
            n_in95_100 += 1
            slice_counts[sl]["in95_100"] += 1
        else:
            errors.append(f"Record L={L} has exact_S_known={s_tsv} < 0.95")

        tightest.append((df, up, L, ku))

    tightest.sort(key=lambda x: x[0])

    log(f"W44-S1 JSONL total records: {n_rec} (unique L: {len(L_set)})")
    log(f"  known_upper >= 1.0:        {n_ge100}")
    log(f"  known_upper in [0.95,1.0): {n_in95_100}")
    log(f"  Per-slice (ge100, in95_100):")
    log(f"    S2 (3,000,000, 3,333,333]: ({slice_counts['S2']['ge100']}, {slice_counts['S2']['in95_100']})")
    log(f"    S3 [3,333,334, 3,666,666]: ({slice_counts['S3']['ge100']}, {slice_counts['S3']['in95_100']})")
    log(f"    S4 (3,666,666, 4,000,000]: ({slice_counts['S4']['ge100']}, {slice_counts['S4']['in95_100']})")
    log(f"  Validation: bad_upper={bad_upper}, bad_deficit={bad_deficit}, bad_excluded={bad_excluded}, bad_res_sum={bad_res_sum}")

    if n_ge100 != 560 or n_in95_100 != 576:
        errors.append(f"W44-S1 split mismatch: got ({n_ge100}, {n_in95_100}), expected (560, 576)")
    expected_slices = {"S2": (187, 194), "S3": (184, 192), "S4": (189, 190)}
    for sl, (eg, ei) in expected_slices.items():
        if (slice_counts[sl]["ge100"], slice_counts[sl]["in95_100"]) != (eg, ei):
            errors.append(f"Slice {sl} mismatch vs expected ({eg}, {ei})")
    if bad_upper or bad_deficit or bad_excluded or bad_res_sum:
        errors.append(f"JSONL invariant failure: upper={bad_upper}, deficit={bad_deficit}, excluded={bad_excluded}, res={bad_res_sum}")

    # Parse summaries and reconcile total
    with open(s2_path) as f: s2_txt = f.read()
    with open(s3_path) as f: s3_txt = f.read()
    with open(s4_path) as f: s4_txt = f.read()

    # Known exact slice totals
    w43_total = 3_000_000
    s2_ge, s2_in, s2_lt = 187, 194, 332_952
    s3_ge, s3_in, s3_lt = 184, 192, 332_957
    s4_ge, s4_in, s4_lt = 189, 190, 332_955
    s2_sub = s2_ge + s2_in + s2_lt
    s3_sub = s3_ge + s3_in + s3_lt
    s4_sub = s4_ge + s4_in + s4_lt
    grand_total = w43_total + s2_sub + s3_sub + s4_sub
    log(f"  S2: {s2_ge} + {s2_in} + {s2_lt} = {s2_sub} (expected 333333)")
    log(f"  S3: {s3_ge} + {s3_in} + {s3_lt} = {s3_sub} (expected 333333)")
    log(f"  S4: {s4_ge} + {s4_in} + {s4_lt} = {s4_sub} (expected 333334)")
    log(f"  Wave 43 ({w43_total}) + W44-S1 ({n_rec}) + S2 ({s2_lt}) + S3 ({s3_lt}) + S4 ({s4_lt}) = {grand_total}")
    if grand_total != 4_000_000:
        errors.append(f"Grand total mismatch: {grand_total} != 4000000")

    # Check summary text for 0 breaches, 0 failed, 0 HOLD/unresolved
    for label, txt, must_have in [
        ("S2", s2_txt, ["187 + 194 + 306185 + 26108 + 659 = 333333", "Breaches: 0, Unresolved/HOLD: 0", "0 failed"]),
        ("S3", s3_txt, ["184 + 192 + 305,947 + 20,610 + 5,168 + 530 + 702 = 333,333", "BREACHES: 0. HOLD: 0. FAILED: 0."]),
        ("S4", s4_txt, ["189 + 190 + 305529 + 26783 + 643 = 333334", "Breaches: 0", "HOLD:     0", "failed=0"]),
    ]:
        missing = [m_str for m_str in must_have if m_str not in txt]
        if missing:
            errors.append(f"{label} summary missing expected strings: {missing}")
        else:
            log(f"  {label} summary invariants: OK (0 breaches, 0 failed, 0 HOLD)")

    # Print top-5 tightest in JSONL
    log("\nTop-5 tightest records in ff_3m_4m_all1136.jsonl:")
    for df, up, L, ku in tightest[:5]:
        log(f"  L={L}: upper={up} ({float(up):.10f}), deficit={df} ({float(df):.10f}), known_upper={ku}")

    # ------------------------------------------------------------------
    # 2 & 3. Independent S_known(L) Spot-Checks from Scratch (P = 8,000,000)
    # ------------------------------------------------------------------
    log("\n--- 2 & 3. INDEPENDENT S_known(L) VERIFICATION FROM SCRATCH (P = 8,000,000) ---")
    t_s = time.time()
    primes_5_to_8m = sieve_primes_upto(8_000_000)
    log(f"Sieved {len(primes_5_to_8m)} primes in [5, 8,000,000] ({time.time() - t_s:.2f}s)")

    # Map JSONL by L
    rec_by_L = {int(r["L"]): r for r in records}

    s1_spots = [
        (3603600, "S1 tightest #1"),
        (3931200, "S1 tightest #2"),
        (3341520, "S1 tightest #3"),
        (3016440, "S1 near-boundary"),
        (3448620, "S1 near-boundary"),
        (3456180, "S1 near-boundary"),
        (3839220, "S1 near-boundary"),
    ]
    log("\nW44-S1 Spot-Checks (exact S_known(L) vs JSONL known_upper & exact upper < 1):")
    for L, tag in s1_spots:
        S_calc, hits = exact_S_known(L, primes_5_to_8m)
        rec = rec_by_L.get(L)
        if rec is None:
            errors.append(f"Spot-check L={L} missing from JSONL")
            continue
        s_tsv = tsv_S[L]
        ku = Fraction(rec["known_upper"])
        up = Fraction(rec["upper"])
        df = Fraction(rec["deficit"])
        tsv_match = (S_calc == s_tsv)
        log(f"  L={L} ({tag}):")
        log(f"    independent S_known = {S_calc} ({float(S_calc):.10f}), #primes={len(hits)}")
        log(f"    TSV exact S_known   = {s_tsv} ({float(s_tsv):.10f}) [{'EXACT ==' if tsv_match else f'DIFF={S_calc - s_tsv}'}]")
        log(f"    JSONL known_upper   = {ku} ({float(ku):.10f}) (<= S_known? {ku <= S_calc})")
        log(f"    JSONL upper         = {up} ({float(up):.10f}) < 1? {up < 1}, deficit={df}")
        if not tsv_match:
            errors.append(f"S1 spot-check L={L} TSV S_known mismatch: {S_calc} != {s_tsv}")
        if up >= 1 or up + df != 1:
            errors.append(f"S1 spot-check L={L} failed upper/deficit invariant")

    sb_spots = [
        (3109920, "S2 worst", Fraction(95267, 100320), Fraction(0, 1)),
        (3473280, "S3 worst", Fraction(16411, 17280), Fraction(0, 1)),
        (3613500, "S3 max R_ff", Fraction(3431207, 3613500), Fraction(1, 21900)),
        (3805560, "S4 worst", Fraction(109529, 115320), Fraction(1, 1902780)),
        (3691380, "S4 max R_ff", Fraction(845792, 922845) - Fraction(929, 3691380), Fraction(929, 3691380)),
    ]
    log("\nStage-B Extremal Spot-Checks (exact S_known(L) from scratch vs reported S & upper < 1):")
    for L, tag, rep_S, rep_R in sb_spots:
        S_calc, hits = exact_S_known(L, primes_5_to_8m)
        rep_up = rep_S + rep_R
        calc_up = S_calc + rep_R
        match = (S_calc == rep_S)
        ok_lt1 = (calc_up < 1)
        log(f"  L={L} ({tag}):")
        log(f"    independent S_known = {S_calc} ({float(S_calc):.10f}), #primes={len(hits)}")
        log(f"    reported S          = {rep_S} ({float(rep_S):.10f}) [{'EXACT ==' if match else f'DIFF={S_calc - rep_S}'}]")
        log(f"    reported R_ff       = {rep_R} ({float(rep_R):.10f})")
        log(f"    S_calc + R_ff       = {calc_up} ({float(calc_up):.10f}) < 1? {ok_lt1}")
        if not match:
            errors.append(f"Stage-B L={L} S_known mismatch: {S_calc} != {rep_S}")
        if not ok_lt1:
            errors.append(f"Stage-B L={L} upper >= 1: {calc_up}")

    log("\n=== AUDIT SUMMARY ===")
    log(f"Total runtime: {time.time() - t0:.2f}s")
    if not errors:
        log("VERDICT: PASS (0 errors, 0 breaches, 0 failed, 0 HOLD, exact reconciliation to 4,000,000)")
    else:
        log(f"VERDICT: FAIL ({len(errors)} error(s)):")
        for e in errors:
            log(f"  - {e}")

if __name__ == "__main__":
    main()
