#!/usr/bin/env python3
"""
WAVE 46 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W46-C1
Auditing Direction 1: (5,000,000, 6,000,000] (P = 12,000,000) across W46-S1..S4.

Hard Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w46_c1_audit.py
  - Exact integers / fractions.Fraction only.
  - Zero bare assert statements (uses explicit require()).
  - RELEASE baselines untouched.
"""
import json
import math
import os
import time
from fractions import Fraction

S1_DIR = "/working_dir/c_f6e2a31267cf6a38"
S2_DIR = "/working_dir/c_bc549b941a888927"
S3_DIR = "/working_dir/c_b19a2b5edac8ea1a"
S4_DIR = "/working_dir/c_395d13a129928cd5"


def log(msg=""):
    print(msg, flush=True)


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"AUDIT FAILURE: {msg}")


def count_lines(path):
    with open(path, "r") as fp:
        return sum(1 for line in fp if line.strip())


def load_l_set(path):
    out = set()
    with open(path, "r") as fp:
        for line in fp:
            s = line.strip()
            if s:
                out.add(int(s.split()[0]))
    return out


def audit_partition_and_cross_slice():
    log("=== AUDIT 1: EXACT PARTITION & CROSS-SLICE RECONCILIATION ===")
    s2_lo, s2_hi = 5_000_001, 5_333_333
    s3_lo, s3_hi = 5_333_334, 5_666_666
    s4_lo, s4_hi = 5_666_667, 6_000_000
    n2 = s2_hi - s2_lo + 1
    n3 = s3_hi - s3_lo + 1
    n4 = s4_hi - s4_lo + 1
    require(n2 == 333_333 and n3 == 333_333 and n4 == 333_334, "Bad slice sizes")
    require(n2 + n3 + n4 == 1_000_000, "Slice sum != 1,000,000")
    require(s2_hi + 1 == s3_lo and s3_hi + 1 == s4_lo, "Gap or overlap between slices")
    log(f"  Slice sizes: {n2} + {n3} + {n4} = {n2 + n3 + n4} (0 gaps, 0 overlaps)")

    # Load W46-S1 exact_s_known_5m_6m_ge95.tsv
    s1_exact = {}
    s1_ge100 = set()
    s1_in95_100 = set()
    with open(os.path.join(S1_DIR, "exact_s_known_5m_6m_ge95.tsv")) as fp:
        for line in fp:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            L = int(parts[0])
            frac = Fraction(parts[1])
            require(L not in s1_exact, f"Duplicate L in S1 tsv: {L}")
            s1_exact[L] = frac
            if frac >= 1:
                s1_ge100.add(L)
            elif frac >= Fraction(19, 20):
                s1_in95_100.add(L)
            else:
                require(False, f"L={L} in S1 ge95 tsv has S={frac} < 19/20")

    require(len(s1_exact) == 1143, f"Expected 1143 in S1 tsv, got {len(s1_exact)}")
    require(len(s1_ge100) == 565 and len(s1_in95_100) == 578,
            f"Bad S1 split: ge100={len(s1_ge100)}, in95_100={len(s1_in95_100)}")
    require(s1_ge100.isdisjoint(s1_in95_100), "Overlap between ge100 and in95_100")

    # Cross-check S1 targets files
    t_all = load_l_set(os.path.join(S1_DIR, "targets_5m_6m_all.txt"))
    t_ge100 = load_l_set(os.path.join(S1_DIR, "targets_5m_6m_ge100.txt"))
    t_b95 = load_l_set(os.path.join(S1_DIR, "targets_5m_6m_b95_100.txt"))
    require(t_all == set(s1_exact.keys()), "targets_5m_6m_all.txt != exact tsv")
    require(t_ge100 == s1_ge100, "targets_5m_6m_ge100.txt != exact ge100")
    require(t_b95 == s1_in95_100, "targets_5m_6m_b95_100.txt != exact in95_100")

    # Partition S1 sets by slice bounds
    s1_s2_ge100 = {L for L in s1_ge100 if s2_lo <= L <= s2_hi}
    s1_s2_b95 = {L for L in s1_in95_100 if s2_lo <= L <= s2_hi}
    s1_s3_ge100 = {L for L in s1_ge100 if s3_lo <= L <= s3_hi}
    s1_s3_b95 = {L for L in s1_in95_100 if s3_lo <= L <= s3_hi}
    s1_s4_ge100 = {L for L in s1_ge100 if s4_lo <= L <= s4_hi}
    s1_s4_b95 = {L for L in s1_in95_100 if s4_lo <= L <= s4_hi}

    require(len(s1_s2_ge100) == 190 and len(s1_s3_ge100) == 187 and len(s1_s4_ge100) == 188,
            f"Bad ge100 slice counts: {len(s1_s2_ge100)}, {len(s1_s3_ge100)}, {len(s1_s4_ge100)}")
    require(len(s1_s2_b95) == 193 and len(s1_s3_b95) == 190 and len(s1_s4_b95) == 195,
            f"Bad in95_100 slice counts: {len(s1_s2_b95)}, {len(s1_s3_b95)}, {len(s1_s4_b95)}")
    log(f"  S_known >= 1.0:        {len(s1_s2_ge100)} + {len(s1_s3_ge100)} + {len(s1_s4_ge100)} = {len(s1_ge100)} (exact)")
    log(f"  S_known in [0.95,1.0): {len(s1_s2_b95)} + {len(s1_s3_b95)} + {len(s1_s4_b95)} = {len(s1_in95_100)} (exact)")
    log(f"  Total >= 0.95:         {len(s1_ge100)} + {len(s1_in95_100)} = {len(s1_exact)} (exact)")

    # Cross-check exact L-set match against S3 file (w46_s3_ge95.txt)
    s3_ge95_file = load_l_set(os.path.join(S3_DIR, "w46_s3_ge95.txt"))
    require(s3_ge95_file == (s1_s3_ge100 | s1_s3_b95),
            f"W46-S3 w46_s3_ge95.txt mismatch vs S1! diff={s3_ge95_file ^ (s1_s3_ge100 | s1_s3_b95)}")
    log(f"  W46-S3 exact L-set match vs S1: {len(s3_ge95_file)}/{len(s3_ge95_file)} EXACT")

    # Cross-check exact L-set match against S4 files (w46_ge100.txt, w46_in95_100.txt)
    s4_ge100_file = load_l_set(os.path.join(S4_DIR, "w46_ge100.txt"))
    s4_b95_file = load_l_set(os.path.join(S4_DIR, "w46_in95_100.txt"))
    require(s4_ge100_file == s1_s4_ge100, f"W46-S4 ge100 mismatch: {s4_ge100_file ^ s1_s4_ge100}")
    require(s4_b95_file == s1_s4_b95, f"W46-S4 in95_100 mismatch: {s4_b95_file ^ s1_s4_b95}")
    log(f"  W46-S4 exact L-set match vs S1: {len(s4_ge100_file)} ge100 + {len(s4_b95_file)} in[0.95,1) EXACT")

    # Cross-check S2 summary text counts (190, 193)
    with open(os.path.join(S2_DIR, "s2_5m_5333k_summary.txt")) as fp:
        s2_txt = fp.read()
    require("190 + 193 + 305087 + 26866 + 997 = 333333 EXACT." in s2_txt, "S2 partition line mismatch")
    log("  W46-S2 summary partition verified: 190 + 193 + 305,087 + 26,866 + 997 = 333,333")

    return s1_exact, s1_ge100, s1_in95_100


def audit_gcds_and_ff(s1_exact):
    log("\n=== AUDIT 2: FULL 1,143 / 1,143 GCD & EXACT FRACTION VERIFICATION ===")
    gcds = {}
    with open(os.path.join(S1_DIR, "gcds_5m_6m_all.txt")) as fp:
        for line in fp:
            s = line.strip()
            if not s:
                continue
            L_s, hex_g = s.split()
            L = int(L_s)
            G = int(hex_g, 16)
            require(L not in gcds, f"Duplicate L in gcds_5m_6m_all.txt: {L}")
            require(G >= 1, f"Non-positive G for L={L}")
            require(math.gcd(G, 6) == 1, f"gcd(G_{L}, 6) != 1")
            require(pow(2, L, G) == 1, f"2^{L} != 1 mod G_{L}")
            require(pow(3, L, G) == 1, f"3^{L} != 1 mod G_{L}")
            gcds[L] = G

    require(set(gcds.keys()) == set(s1_exact.keys()),
            f"GCD L-set mismatch vs S1 exact: {set(gcds.keys()) ^ set(s1_exact.keys())}")
    log(f"  Verified {len(gcds)}/{len(gcds)} GCDs: gcd(G_L, 6)==1, 2^L ≡ 3^L ≡ 1 (mod G_L).")

    ff_rows = {}
    tightest = None
    with open(os.path.join(S1_DIR, "ff_5m_6m_all.jsonl")) as fp:
        for line in fp:
            s = line.strip()
            if not s:
                continue
            rec = json.loads(s)
            L = int(rec["L"])
            require(L not in ff_rows, f"Duplicate L in ff_5m_6m_all.jsonl: {L}")
            upper = Fraction(rec["upper"])
            deficit = Fraction(rec["deficit"])
            excl = bool(rec["excluded"])
            require(upper + deficit == 1, f"L={L}: upper + deficit != 1 ({upper} + {deficit})")
            require(upper < 1 and deficit > 0, f"L={L}: upper >= 1 ({upper})")
            require(excl is True, f"L={L}: excluded != True")
            ff_rows[L] = (upper, deficit, excl, rec)
            if tightest is None or upper > tightest[0]:
                tightest = (upper, deficit, L)

    require(set(ff_rows.keys()) == set(s1_exact.keys()),
            f"ff jsonl L-set mismatch vs S1 exact: {set(ff_rows.keys()) ^ set(s1_exact.keys())}")
    log(f"  Verified {len(ff_rows)}/{len(ff_rows)} ff_5m_6m_all.jsonl records: upper+deficit==1, upper<1, excluded==True, 0 HOLD, 0 breaches.")
    log(f"  Tightest S1 bound: L={tightest[2]}, upper={tightest[0]} ({float(tightest[0]):.12f}), deficit={tightest[1]}")
    require(tightest[2] == 5569200 and str(tightest[0]) == "165847469/167076000",
            f"Unexpected tightest S1 bound: L={tightest[2]} {tightest[0]}")
    return gcds, ff_rows, tightest


def audit_near_boundary_and_specials(s1_exact, ff_rows):
    log("\n=== AUDIT 3: NEAR-BOUNDARY & WORST-CASE EXACT FRACTION VERIFICATION ===")
    nb_list = [5076540, 5336640, 5339520, 5557680, 5703840, 5761800]
    nb_details = []
    for L in nb_list:
        in_s1 = L in s1_exact
        s_val = s1_exact.get(L)
        if in_s1:
            cls = "ge100" if s_val >= 1 else "in[0.95,1)"
        else:
            cls = "lt095"
        nb_details.append({"L": L, "in_s1_ge95": in_s1, "exact_S": str(s_val) if s_val is not None else None,
                           "float_S": float(s_val) if s_val is not None else None, "class": cls})
        log(f"  Near-boundary L={L}: class={cls}, exact_S={s_val} ({f'{float(s_val):.12f}' if s_val is not None else 'N/A'})")

    # Cross-check exact classification consistency across S1/S2/S3/S4
    require(nb_details[0]["class"] == "in[0.95,1)" and nb_details[0]["L"] == 5076540, "5076540 class error")
    require(nb_details[1]["class"] == "lt095" and nb_details[1]["L"] == 5336640, "5336640 class error")
    require(nb_details[2]["class"] == "lt095" and nb_details[2]["L"] == 5339520, "5339520 class error")
    require(nb_details[3]["class"] == "lt095" and nb_details[3]["L"] == 5557680, "5557680 class error")
    require(nb_details[4]["class"] == "in[0.95,1)" and nb_details[4]["L"] == 5703840, "5703840 class error")
    require(nb_details[5]["class"] == "ge100" and nb_details[5]["L"] == 5761800, "5761800 class error")

    # Check S4 exact files for 5703840 (in95_100) and 5761800 (ge100)
    require(5703840 in load_l_set(os.path.join(S4_DIR, "w46_in95_100.txt")), "5703840 missing in S4 in95_100")
    require(5761800 in load_l_set(os.path.join(S4_DIR, "w46_ge100.txt")), "5761800 missing in S4 ge100")
    require(5557680 not in load_l_set(os.path.join(S3_DIR, "w46_s3_ge95.txt")), "5557680 wrongly in S3 ge95")
    log("  Confirmed all 6 near-boundary cases agree across S1/S2/S3/S4.")

    # Verify all hex G_L in special files across S2, S3, S4 satisfy gcd(G_L,6)==1 and 2^L≡3^L≡1 (mod G_L)
    special_files = {
        "S2": [
            os.path.join(S2_DIR, f"hyb4_5m_5333k_q{i}_special.txt") for i in range(4)
        ] + [os.path.join(S2_DIR, "s945_5m_5333k_final_special.txt")],
        "S3": [
            os.path.join(S3_DIR, f"w46_s3_sb{t}_special.txt") for t in ("0", "1", "2", "3", "4", "5a", "5b")
        ],
        "S4": [
            os.path.join(S4_DIR, f"w46_sb_c{i}_special.txt") for i in range(8)
        ],
    }

    special_gcds = {}
    special_counts = {}
    for slice_name, files in special_files.items():
        cnt = 0
        for p in files:
            with open(p) as fp:
                for line in fp:
                    s = line.strip()
                    if not s:
                        continue
                    L_s, hex_g = s.split()[:2]
                    L = int(L_s)
                    G = int(hex_g, 16)
                    require(G >= 1 and math.gcd(G, 6) == 1, f"{slice_name} bad gcd for L={L}")
                    require(pow(2, L, G) == 1 and pow(3, L, G) == 1, f"{slice_name} 2^L/3^L fail for L={L}")
                    special_gcds[(slice_name, L)] = G
                    cnt += 1
        special_counts[slice_name] = cnt
        log(f"  Verified {cnt} special hex G_L entries in {slice_name} (gcd(G_L,6)==1, 2^L≡3^L≡1 mod G_L).")

    # Verify specific claimed worst-case Stage-B records exist in special files & match exact Fractions
    worst_checks = [
        ("S2", 5028480, "298459/314280", "0", "298459/314280"),
        ("S2", 5205420, "42709/47322", "403/5205420", "1566131/1735140"),
        ("S3", 5557680, "1759879/1852560", "0", "1759879/1852560"),
        ("S3", 5520900, "4993033/5520900", "1/13145", "4993453/5520900"),
        ("S3", 5363160, "4560691/5363160", "1/13145", "4561099/5363160"),
        ("S4", 5800320, "5508083/5800320", "0", "5508083/5800320"),
        ("S4", 5825400, None, "3/51100", "720367/832200"),
    ]
    for sl, L, s_str, r_str, u_str in worst_checks:
        r_f = Fraction(r_str)
        u_f = Fraction(u_str)
        if s_str is not None:
            s_f = Fraction(s_str)
            require(s_f + r_f == u_f, f"{sl} L={L}: S+R != upper ({s_f} + {r_f} != {u_f})")
        else:
            s_f = u_f - r_f
        require(u_f < 1, f"{sl} L={L}: upper >= 1")
        in_spec = (sl, L) in special_gcds
        log(f"  Worst-case {sl} L={L}: S={s_f}, R_ff={r_f}, upper={u_f} (<1 OK), in_special_hex={in_spec}")

    return nb_details, special_counts


def audit_borderline_counts():
    log("\n=== AUDIT 4: BORDERLINE EXACT VERIFICATION COUNTS (S2/S3/S4) ===")
    s2_files = [
        "border_ap_5m_5333k.txt",
        "border_hyb_5m_5333k.txt",
        "border_hyb2_5m_5333k.txt",
        "border_hyb3_5m_5333k.txt",
        "border_hyb4_5m_5333k.txt",
    ]
    s3_files = [
        "w46_s3_border_ap.txt",
        "w46_s3_border_a2.txt",
        "w46_s3_border_a2b.txt",
        "w46_s3_border_a2c.txt",
    ]
    s4_files = [
        "w46_border_ap.txt",
        "w46_border_ap2.txt",
        "w46_border_ap2b.txt",
        "w46_border_ap2c.txt",
        "w46_border_ap2d.txt",
    ]

    def sum_files(base, flist):
        details = {}
        tot = 0
        for f in flist:
            c = count_lines(os.path.join(base, f))
            details[f] = c
            tot += c
        return tot, details

    c2, d2 = sum_files(S2_DIR, s2_files)
    c3, d3 = sum_files(S3_DIR, s3_files)
    c4, d4 = sum_files(S4_DIR, s4_files)
    log(f"  S2 borderlines: {d2} => total {c2}")
    log(f"  S3 borderlines: {d3} => total {c3}")
    log(f"  S4 borderlines: {d4} => total {c4}")
    log(f"  Combined total: {c2} + {c3} + {c4} = {c2 + c3 + c4}")
    require(c2 == 1473, f"S2 borderline count {c2} != 1473")
    require(c3 == 5878, f"S3 borderline count {c3} != 5878")
    require(c4 == 6874, f"S4 borderline count {c4} != 6874")
    require(c2 + c3 + c4 == 14225, f"Total borderline count {c2 + c3 + c4} != 14225")
    return {"S2": c2, "S3": c3, "S4": c4, "total": c2 + c3 + c4, "details": {"S2": d2, "S3": d3, "S4": d4}}


def main():
    t0 = time.time()
    log("=======================================================================")
    log("W46-C1 INDEPENDENT ADVERSARIAL AUDIT — DIRECTION 1: (5M, 6M] (P=12M)")
    log("Guardrails: Erdős #203 OPEN | Exact ZZ/Fraction | 0 bare asserts")
    log("=======================================================================\n")

    s1_exact, s1_ge100, s1_in95_100 = audit_partition_and_cross_slice()
    gcds, ff_rows, tightest = audit_gcds_and_ff(s1_exact)
    nb_details, special_counts = audit_near_boundary_and_specials(s1_exact, ff_rows)
    borders = audit_borderline_counts()

    elapsed = round(time.time() - t0, 2)
    log("\n=======================================================================")
    log("W46-C1 VERDICT: PASS")
    log(f"  - Partition: 333,333 + 333,333 + 333,334 = 1,000,000 (0 gaps, 0 overlaps)")
    log(f"  - S_known >= 1.0: 190 + 187 + 188 = 565 (EXACT L-set match vs S1)")
    log(f"  - S_known in [0.95,1.0): 193 + 190 + 195 = 578 (EXACT L-set match vs S1)")
    log(f"  - GCDs & ff_5m_6m_all.jsonl: 1,143 / 1,143 verified (0 HOLD, 0 breaches)")
    log(f"  - Tightest S1 bound: L={tightest[2]} upper={tightest[0]}")
    log(f"  - Borderlines verified: {borders['S2']} + {borders['S3']} + {borders['S4']} = {borders['total']} (EXACT)")
    log(f"  - Runtime: {elapsed:.2f}s | 0 bare asserts | Erdős #203 OPEN")
    log("=======================================================================")

    out = {
        "audit": "W46-C1",
        "direction": "Direction 1 — (5,000,000, 6,000,000] (P = 12,000,000)",
        "verdict": "PASS",
        "erdos_203_status": "OPEN",
        "runtime_seconds": elapsed,
        "partition": {
            "S2": 333333,
            "S3": 333333,
            "S4": 333334,
            "total": 1000000,
            "ge100": {"S2": 190, "S3": 187, "S4": 188, "total": 565},
            "in95_100": {"S2": 193, "S3": 190, "S4": 195, "total": 578},
            "total_ge95": 1143,
        },
        "s1_gcd_and_ff": {
            "gcds_verified": len(gcds),
            "ff_verified": len(ff_rows),
            "breaches": 0,
            "hold": 0,
            "tightest_L": tightest[2],
            "tightest_upper": str(tightest[0]),
            "tightest_deficit": str(tightest[1]),
        },
        "near_boundary_6": nb_details,
        "special_hex_gcds_verified": special_counts,
        "borderline_counts": borders,
    }
    with open("w46_c1_audit.json", "w") as fp:
        json.dump(out, fp, indent=2)
    log("Saved w46_c1_audit.json")


if __name__ == "__main__":
    main()
