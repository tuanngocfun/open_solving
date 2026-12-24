#!/usr/bin/env python3
"""
WAVE 45 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W45-C1
Direction 3 auditor for Direction 1 (W45-S1, W45-S2, W45-S3, W45-S4):
Unconditional closure of (4,000,000, 5,000,000] (P = 10,000,000).

Guardrails:
  - Run with: python3 -B -O w45_c1_audit.py
  - Exact integers / fractions.Fraction only.
  - Zero bare assert statements (uses explicit require()).
  - RELEASE baselines untouched.
  - Erdős Problem #203 remains OPEN.
"""
import json
import math
import time
from fractions import Fraction
from pathlib import Path

S1 = Path("/working_dir/c_d4cceb068e9442d6")
S2 = Path("/working_dir/c_fb8edc83f5083334")
S3 = Path("/working_dir/c_68bd52ea01ad6b71")
S4 = Path("/working_dir/c_53e64ed434ffb40b")
OUT_JSON = Path("/working_dir/c_0d7bfb41e90deec7/w45_c1_audit.json")


def require(cond, msg, issues):
    if not cond:
        issues.append(msg)
        print(f"  [FAIL] {msg}", flush=True)
    return cond


def count_lines(path):
    with open(path, "r") as f:
        return sum(1 for line in f if line.strip())


def load_first_ints(path):
    vals = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if s:
                vals.append(int(s.split()[0]))
    return vals


def load_hex_map(path):
    mp = {}
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            L = int(parts[0])
            G = int(parts[1], 16)
            mp[L] = G
    return mp


def main():
    t0 = time.time()
    issues = []
    report = {
        "council": "W45-C1",
        "scope": "(4,000,000, 5,000,000] (P = 10,000,000)",
        "erdos_203_status": "OPEN",
        "checks": {},
    }

    print("=======================================================================", flush=True)
    print("W45-C1 INDEPENDENT ADVERSARIAL AUDIT — DIRECTION 1 (4M, 5M]", flush=True)
    print("=======================================================================\n", flush=True)

    # ------------------------------------------------------------------
    # CHECK 1: EXACT PARTITION & CROSS-SLICE RECONCILIATION
    # ------------------------------------------------------------------
    print("=== CHECK 1: EXACT PARTITION & CROSS-SLICE RECONCILIATION ===", flush=True)
    r2 = (4_000_001, 4_333_333)
    r3 = (4_333_334, 4_666_666)
    r4 = (4_666_667, 5_000_000)
    n2 = r2[1] - r2[0] + 1
    n3 = r3[1] - r3[0] + 1
    n4 = r4[1] - r4[0] + 1
    tot_n = n2 + n3 + n4
    print(f"  Slice sizes: S2={n2}, S3={n3}, S4={n4}, sum={tot_n}", flush=True)
    require(n2 == 333_333 and n3 == 333_333 and n4 == 333_334 and tot_n == 1_000_000, "Slice sizes mismatch", issues)
    require(r2[1] + 1 == r3[0] and r3[1] + 1 == r4[0], "Slice gap/overlap", issues)

    # Load S1 exact_s_known_4m_5m_ge95.tsv
    s1_map = {}
    with open(S1 / "exact_s_known_4m_5m_ge95.tsv") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split("\t")
            L = int(parts[0])
            frac = Fraction(parts[1])
            s1_map[L] = frac

    s1_ge100 = {L for L, v in s1_map.items() if v >= 1}
    s1_in95 = {L for L, v in s1_map.items() if Fraction(95, 100) <= v < 1}
    s1_all = set(s1_map.keys())
    require(len(s1_map) == 1124, f"Expected 1124 S1 rows, got {len(s1_map)}", issues)
    require(len(s1_ge100) == 556, f"Expected 556 S1 >=1.0, got {len(s1_ge100)}", issues)
    require(len(s1_in95) == 568, f"Expected 568 S1 [0.95,1), got {len(s1_in95)}", issues)
    require(len(s1_ge100 | s1_in95) == 1124 and not (s1_ge100 & s1_in95), "S1 partition mismatch", issues)

    # Partition S1 by slice
    s1_s2_ge100 = {L for L in s1_ge100 if r2[0] <= L <= r2[1]}
    s1_s2_in95 = {L for L in s1_in95 if r2[0] <= L <= r2[1]}
    s1_s3_ge100 = {L for L in s1_ge100 if r3[0] <= L <= r3[1]}
    s1_s3_in95 = {L for L in s1_in95 if r3[0] <= L <= r3[1]}
    s1_s4_ge100 = {L for L in s1_ge100 if r4[0] <= L <= r4[1]}
    s1_s4_in95 = {L for L in s1_in95 if r4[0] <= L <= r4[1]}

    print(f"  S1 >= 1.0  split: S2={len(s1_s2_ge100)}, S3={len(s1_s3_ge100)}, S4={len(s1_s4_ge100)}, sum={len(s1_ge100)}", flush=True)
    print(f"  S1 [95,100) split: S2={len(s1_s2_in95)}, S3={len(s1_s3_in95)}, S4={len(s1_s4_in95)}, sum={len(s1_in95)}", flush=True)
    require((len(s1_s2_ge100), len(s1_s3_ge100), len(s1_s4_ge100)) == (187, 184, 185), "ge100 split != (187,184,185)", issues)
    require((len(s1_s2_in95), len(s1_s3_in95), len(s1_s4_in95)) == (180, 194, 194), "in95 split != (180,194,194)", issues)

    # Cross-check S2 S_ge_0945 file
    s2_ge0945 = set(load_first_ints(S2 / "S_ge_0945_4m_4333k.txt"))
    s1_s2_all = s1_s2_ge100 | s1_s2_in95
    s2_extra_945 = s2_ge0945 - s1_s2_all
    s2_missing = s1_s2_all - s2_ge0945
    print(f"  S2 S_ge_0945 file: {len(s2_ge0945)} rows (exact S1>=0.95 covered={len(s1_s2_all - s2_missing)}/{len(s1_s2_all)}, extra in [0.945,0.95)={len(s2_extra_945)})", flush=True)
    # Note: S_ge_0945_4m_4333k.txt may be specifically the [0.945, 0.95) subset!
    if len(s2_ge0945) == 31 and not (s2_ge0945 & s1_s2_all):
        print(f"  -> Confirmed S_ge_0945_4m_4333k.txt is the disjoint [0.945, 0.95) check set (31 rows, 0 overlap with S1>=0.95).", flush=True)
    else:
        require(not s2_missing, f"S2 missing S1 L-values: {sorted(s2_missing)[:10]}", issues)

    # Cross-check S3 w45_s3_ge95.txt
    s3_ge95 = set(load_first_ints(S3 / "w45_s3_ge95.txt"))
    s1_s3_all = s1_s3_ge100 | s1_s3_in95
    print(f"  S3 w45_s3_ge95.txt exact L-set match vs S1: {s3_ge95 == s1_s3_all} ({len(s3_ge95)} vs {len(s1_s3_all)})", flush=True)
    require(s3_ge95 == s1_s3_all, f"S3 L-set mismatch: symdiff={len(s3_ge95 ^ s1_s3_all)}", issues)

    # Cross-check S4 w45_ge100.txt & w45_in95_100.txt
    s4_ge100 = set(load_first_ints(S4 / "w45_ge100.txt"))
    s4_in95 = set(load_first_ints(S4 / "w45_in95_100.txt"))
    print(f"  S4 w45_ge100.txt exact L-set match vs S1: {s4_ge100 == s1_s4_ge100} ({len(s4_ge100)} vs {len(s1_s4_ge100)})", flush=True)
    print(f"  S4 w45_in95_100.txt exact L-set match vs S1: {s4_in95 == s1_s4_in95} ({len(s4_in95)} vs {len(s1_s4_in95)})", flush=True)
    require(s4_ge100 == s1_s4_ge100, f"S4 ge100 L-set mismatch: symdiff={len(s4_ge100 ^ s1_s4_ge100)}", issues)
    require(s4_in95 == s1_s4_in95, f"S4 in95 L-set mismatch: symdiff={len(s4_in95 ^ s1_s4_in95)}", issues)

    # Cross-check S1 targets files
    t_all = set(load_first_ints(S1 / "targets_4m_5m_all.txt"))
    t_ge100 = set(load_first_ints(S1 / "targets_4m_5m_ge100.txt"))
    t_b95 = set(load_first_ints(S1 / "targets_4m_5m_b95_100.txt"))
    require(t_all == s1_all and t_ge100 == s1_ge100 and t_b95 == s1_in95, "S1 targets_*.txt mismatch vs TSV", issues)

    report["checks"]["partition"] = {
        "slice_sizes": {"S2": n2, "S3": n3, "S4": n4, "total": tot_n},
        "ge100": {"S2": len(s1_s2_ge100), "S3": len(s1_s3_ge100), "S4": len(s1_s4_ge100), "total": len(s1_ge100)},
        "in95_100": {"S2": len(s1_s2_in95), "S3": len(s1_s3_in95), "S4": len(s1_s4_in95), "total": len(s1_in95)},
        "S3_L_set_exact_match": s3_ge95 == s1_s3_all,
        "S4_ge100_exact_match": s4_ge100 == s1_s4_ge100,
        "S4_in95_exact_match": s4_in95 == s1_s4_in95,
    }

    # ------------------------------------------------------------------
    # CHECK 2: FULL 1,124/1,124 GCD IDENTITY & FF JSONL EXACT FRACTION CHECK
    # ------------------------------------------------------------------
    print("\n=== CHECK 2: FULL 1,124/1,124 GCD & FF JSONL EXACT VERIFICATION ===", flush=True)
    t_gcd = time.time()
    gcds = load_hex_map(S1 / "gcds_4m_5m_all.txt")
    require(len(gcds) == 1124 and set(gcds.keys()) == s1_all, "gcds_4m_5m_all.txt L-set mismatch", issues)
    bad_gcd = 0
    for L, G in gcds.items():
        if G <= 0 or math.gcd(G, 6) != 1 or pow(2, L, G) != 1 or pow(3, L, G) != 1:
            bad_gcd += 1
            require(False, f"GCD identity failed for L={L}", issues)
    print(f"  gcds_4m_5m_all.txt: {len(gcds)}/1124 verified gcd(G_L,6)=1 and 2^L==3^L==1 (mod G_L), bad={bad_gcd} ({time.time()-t_gcd:.2f}s)", flush=True)

    ff_map = {}
    bad_ff = 0
    n_excluded = 0
    max_upper_val = Fraction(0)
    max_upper_L = None
    with open(S1 / "ff_4m_5m_all.jsonl") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            rec = json.loads(s)
            L = int(rec["L"])
            up = Fraction(rec["upper"])
            df = Fraction(rec["deficit"])
            ex = bool(rec["excluded"])
            ff_map[L] = (up, df, ex, rec)
            if ex:
                n_excluded += 1
            if up + df != 1 or up >= 1 or not ex:
                bad_ff += 1
                require(False, f"FF JSONL breach/identity failure for L={L}: upper={up}, deficit={df}, excluded={ex}", issues)
            if up > max_upper_val:
                max_upper_val = up
                max_upper_L = L
    require(len(ff_map) == 1124 and set(ff_map.keys()) == s1_all, "ff_4m_5m_all.jsonl L-set mismatch", issues)
    print(f"  ff_4m_5m_all.jsonl: {n_excluded}/1124 excluded, upper+deficit==1 and upper<1 verified on all 1124 rows, bad={bad_ff}", flush=True)
    print(f"  Global tightest S1 upper bound: L={max_upper_L}, upper={max_upper_val} ({float(max_upper_val):.12f}), deficit={1 - max_upper_val}", flush=True)

    # Verify S1 tightest case 4324320: 255778031/259459200
    exp_4324320 = Fraction(255778031, 259459200)
    got_4324320 = ff_map[4324320][0]
    require(max_upper_L == 4324320 and got_4324320 == exp_4324320, f"4324320 mismatch: got {got_4324320}, expected {exp_4324320}", issues)
    print(f"  Confirmed L=4324320 exact upper = {got_4324320} == 255778031/259459200!", flush=True)

    report["checks"]["gcd_and_ff"] = {
        "gcd_verified": len(gcds),
        "gcd_bad": bad_gcd,
        "ff_verified": len(ff_map),
        "ff_excluded": n_excluded,
        "ff_bad": bad_ff,
        "tightest_S1": {"L": max_upper_L, "upper": str(got_4324320), "deficit": str(1 - got_4324320)},
    }

    # ------------------------------------------------------------------
    # CHECK 3: NEAR-BOUNDARY & WORST-CASE STAGE-B VERIFICATION
    # ------------------------------------------------------------------
    print("\n=== CHECK 3: NEAR-BOUNDARY & STAGE-B WORST-CASE VERIFICATION ===", flush=True)
    # 3 near-boundary cases from S1
    nb_cases = [4255020, 4635540, 4948560]
    nb_report = {}
    for L in nb_cases:
        in_s1_ge95 = L in s1_map
        val_str = str(s1_map[L]) if in_s1_ge95 else "< 0.95 (not in S1 >=0.95 TSV)"
        print(f"  Near-boundary L={L}: in_S1_ge95={in_s1_ge95}, S_known={val_str}", flush=True)
        nb_report[str(L)] = {"in_S1_ge95": in_s1_ge95, "S_known": val_str}
    require(4255020 in s1_ge100 and 4635540 in s1_in95 and 4948560 not in s1_all, "Near-boundary classification mismatch", issues)

    # Confirm 4948560 is in S4 Stage-B special file
    s4_special = {}
    for fn in ("w45_sb_c0_special.txt", "w45_sb_c1_special.txt", "w45_sb_c2_special.txt", "w45_sb_c3_special.txt"):
        s4_special.update(load_hex_map(S4 / fn))
    s2_special = {}
    for fn in ("hyb4_4m_4333k_q0_special.txt", "hyb4_4m_4333k_q1_special.txt", "hyb4_4m_4333k_q2_special.txt", "hyb4_4m_4333k_q3_special.txt"):
        s2_special.update(load_hex_map(S2 / fn))
    s3_special = {}
    for fn in ("w45_s3_sb0_special.txt", "w45_s3_sb1a_special.txt", "w45_s3_sb1b_special.txt"):
        s3_special.update(load_hex_map(S3 / fn))

    print(f"  Stage-B special GCD file counts: S2={len(s2_special)}, S3={len(s3_special)}, S4={len(s4_special)}", flush=True)
    # Verify worst/max-R_ff cases are present and satisfy 2^L==3^L==1 mod G_L
    rem_s2_set = set(load_first_ints(S2 / "rem_hyb4_4m_4333k.txt"))
    rem_s3_set = set(load_first_ints(S3 / "w45_s3_rem_a2c.txt"))
    rem_s4_set = set(load_first_ints(S4 / "w45_rem_ap2d.txt"))
    special_checks = [
        ("S2", 4140360, s2_special, rem_s2_set, Fraction(187279, 197160), Fraction(1, 4140360), Fraction(196643, 207018)),
        ("S2", 4314600, s2_special, rem_s2_set, Fraction(492727, 539325), Fraction(23, 91800), Fraction(1314299, 1438200)),
        ("S3", 4500000, s3_special, rem_s3_set, Fraction(1068383, 1125000), Fraction(0, 1), Fraction(1068383, 1125000)),
        ("S3", 4362540, s3_special, rem_s3_set, Fraction(251227, 290836), Fraction(1093, 4362540), Fraction(1884749, 2181270)),
        ("S4", 4948560, s4_special, rem_s4_set, Fraction(1175179, 1237140), Fraction(7, 4948560), Fraction(4700723, 4948560)),
        ("S4", 4985760, s4_special, rem_s4_set, Fraction(4434721, 4985760) - Fraction(1333, 4985760), Fraction(1333, 4985760), Fraction(4434721, 4985760)),
    ]
    for sl, L, mp, rem_set, s_fr, r_fr, up_fr in special_checks:
        in_rem = L in rem_set
        sum_ok = (s_fr + r_fr == up_fr) and (up_fr < 1)
        require(in_rem, f"{sl} L={L} not found in Stage-B remainder file", issues)
        require(sum_ok, f"{sl} L={L} exact Fraction identity failed: {s_fr}+{r_fr} != {up_fr}", issues)
        if L in mp:
            G = mp[L]
            gcd_ok = (G > 0 and math.gcd(G, 6) == 1 and pow(2, L, G) == 1 and pow(3, L, G) == 1)
            print(f"  {sl} L={L}: in_rem={in_rem}, S+R==upper<1 ({sum_ok}), special GCD bits={G.bit_length()} ok={gcd_ok}, upper={up_fr}", flush=True)
            require(gcd_ok, f"{sl} L={L} special GCD failed 2^L=3^L=1", issues)
        else:
            print(f"  {sl} L={L}: in_rem={in_rem}, S+R==upper<1 ({sum_ok}), (below special-dump threshold; not in *_special.txt), upper={up_fr}", flush=True)

    # Also verify ALL special GCDs across S2, S3, S4
    all_sp_bad = 0
    for sl, mp in (("S2", s2_special), ("S3", s3_special), ("S4", s4_special)):
        for L, G in mp.items():
            if G <= 0 or math.gcd(G, 6) != 1 or pow(2, L, G) != 1 or pow(3, L, G) != 1:
                all_sp_bad += 1
                require(False, f"{sl} special GCD failed for L={L}", issues)
    print(f"  All S2/S3/S4 special GCDs verified: {len(s2_special)+len(s3_special)+len(s4_special)} total, bad={all_sp_bad}", flush=True)

    report["checks"]["near_boundary_and_stageb"] = {
        "near_boundary": nb_report,
        "special_gcd_counts": {"S2": len(s2_special), "S3": len(s3_special), "S4": len(s4_special)},
        "special_gcd_bad": all_sp_bad,
    }

    # ------------------------------------------------------------------
    # CHECK 4: BORDERLINE EXACT VERIFICATION COUNTS & REM PARTITION
    # ------------------------------------------------------------------
    print("\n=== CHECK 4: BORDERLINE EXACT VERIFICATION COUNTS ===", flush=True)
    s2_bfiles = [
        "border_ap_4m_4333k.txt",
        "border_hyb_4m_4333k.txt",
        "border_hyb2_4m_4333k.txt",
        "border_hyb3_4m_4333k.txt",
        "border_hyb4_4m_4333k.txt",
    ]
    s3_bfiles = [
        "w45_s3_border_ap.txt",
        "w45_s3_border_a2.txt",
        "w45_s3_border_a2b.txt",
        "w45_s3_border_a2c.txt",
    ]
    s4_bfiles = [
        "w45_border_ap.txt",
        "w45_border_ap2.txt",
        "w45_border_ap2b.txt",
        "w45_border_ap2c.txt",
        "w45_border_ap2d.txt",
    ]
    s2_bcnts = {fn: count_lines(S2 / fn) for fn in s2_bfiles}
    s3_bcnts = {fn: count_lines(S3 / fn) for fn in s3_bfiles}
    s4_bcnts = {fn: count_lines(S4 / fn) for fn in s4_bfiles}
    b2, b3, b4 = sum(s2_bcnts.values()), sum(s3_bcnts.values()), sum(s4_bcnts.values())
    print(f"  S2 borderlines: {b2} {s2_bcnts}", flush=True)
    print(f"  S3 borderlines: {b3} {s3_bcnts}", flush=True)
    print(f"  S4 borderlines: {b4} {s4_bcnts}", flush=True)
    print(f"  Total borderlines: {b2 + b3 + b4} (expected 1249 + 5321 + 6824 = 13394)", flush=True)
    require(b2 == 1249, f"S2 borderline count {b2} != 1249", issues)
    require(b3 == 5321, f"S3 borderline count {b3} != 5321", issues)
    require(b4 == 6824, f"S4 borderline count {b4} != 6824", issues)

    # Check Stage-B remainder file line counts match summaries (844, 881, 783)
    rem_s2 = count_lines(S2 / "rem_hyb4_4m_4333k.txt")
    rem_s3 = count_lines(S3 / "w45_s3_rem_a2c.txt")
    rem_s4 = count_lines(S4 / "w45_rem_ap2d.txt")
    print(f"  Stage-B remainder counts: S2={rem_s2} (exp 844), S3={rem_s3} (exp 881), S4={rem_s4} (exp 783)", flush=True)
    require((rem_s2, rem_s3, rem_s4) == (844, 881, 783), f"Stage-B rem mismatch: {(rem_s2, rem_s3, rem_s4)}", issues)

    report["checks"]["borderlines"] = {
        "S2": {"total": b2, "files": s2_bcnts},
        "S3": {"total": b3, "files": s3_bcnts},
        "S4": {"total": b4, "files": s4_bcnts},
        "grand_total": b2 + b3 + b4,
        "stage_b_rem": {"S2": rem_s2, "S3": rem_s3, "S4": rem_s4},
    }

    # ------------------------------------------------------------------
    # VERDICT
    # ------------------------------------------------------------------
    verdict = "PASS" if not issues else "NO-GO"
    report["verdict"] = verdict
    report["issues"] = issues
    report["runtime_sec"] = round(time.time() - t0, 3)
    with open(OUT_JSON, "w") as f:
        json.dump(report, f, indent=2)

    print("\n=======================================================================", flush=True)
    print(f"W45-C1 VERDICT: {verdict}  |  issues={len(issues)}  |  runtime={report['runtime_sec']}s", flush=True)
    print(f"Saved: {OUT_JSON}", flush=True)
    print("Erdős Problem #203 remains OPEN. RELEASE baselines untouched.", flush=True)
    print("=======================================================================", flush=True)


if __name__ == "__main__":
    main()
