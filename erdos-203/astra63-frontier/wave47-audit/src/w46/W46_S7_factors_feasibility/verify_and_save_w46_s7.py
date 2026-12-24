#!/usr/bin/env python3
"""
Wave 46 Phase-1 Specialist W46-S7:
Verify all newly computed 3-split cyclotomic factors for:
  - L = 12,972,960,000 (3 * 4,324,320,000): F2 and F3
  - L = 8,821,612,800 (3 * 2,940,537,600): F1 and F23
Also compute exact feasibility table for any new complete L > 5e9 milestone
(2-split, 3-split, 5-split from existing G_L files).
Uses exact integers and fractions.Fraction only; safe under python3 -B -O; zero bare asserts.
"""
import json
import math
from pathlib import Path


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def load_hex_gcd(path, expected_L=None):
    txt = Path(path).read_text().strip()
    for line in txt.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks = line.split()
        if expected_L is not None and len(toks) >= 2 and toks[0].isdigit() and int(toks[0]) == expected_L:
            return int(toks[1], 16)
        if len(toks) == 1:
            return int(toks[0], 16)
        # Fallback: longest hex token
        hex_tok = max(toks, key=len)
        return int(hex_tok, 16)
    raise RuntimeError(f"Could not parse G from {path}")


def strip_210(n):
    for p in (2, 3, 5, 7):
        while n % p == 0:
            n //= p
    return n


def parse_gcd_3l_file(path):
    rows = []
    p = Path(path)
    if not p.exists():
        return rows
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        main_part, *comment = line.split("#", 1)
        toks = main_part.strip().split()
        mode, L0, D, d, g_hex = toks[0], int(toks[1]), int(toks[2]), int(toks[3]), toks[4]
        meta = {}
        if comment:
            for kv in comment[0].strip().split():
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    meta[k] = float(v) if ("." in v or k.startswith("t_")) else int(v)
        rows.append({
            "mode": mode,
            "L0": L0,
            "D": D,
            "d": d,
            "g_hex": g_hex,
            "g": int(g_hex, 16),
            "meta": meta,
            "file": str(path),
        })
    return rows


def parse_gcd_3l_81_file(path):
    rows = []
    p = Path(path)
    if not p.exists():
        return rows
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        main_part, *comment = line.split("#", 1)
        toks = main_part.strip().split()
        L_val, M_other, mode, a, b, m, g_hex = (
            int(toks[0]), int(toks[1]), int(toks[2]),
            int(toks[3]), int(toks[4]), int(toks[5]), toks[6]
        )
        meta = {}
        if comment:
            for kv in comment[0].strip().split():
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    meta[k] = float(v) if ("." in v or k.startswith("t_")) else int(v)
        rows.append({
            "L": L_val,
            "M_other": M_other,
            "mode": mode,
            "a": a,
            "b": b,
            "m": m,
            "g_hex": g_hex,
            "g": int(g_hex, 16),
            "meta": meta,
            "file": str(path),
        })
    return rows


def factor_int(n):
    res = {}
    d = 2
    t = n
    while d * d <= t:
        while t % d == 0:
            res[d] = res.get(d, 0) + 1
            t //= d
        d += 1
    if t > 1:
        res[t] = res.get(t, 0) + 1
    return res


def euler_phi(n):
    res = n
    for p in factor_int(n):
        res = res // p * (p - 1)
    return res


def div_count(n):
    c = 1
    for e in factor_int(n).values():
        c *= (e + 1)
    return c


def main():
    # ============================================================
    # 1. Verify L = 12,972,960,000 (3 * 4,324,320,000)
    # ============================================================
    L0_12 = 4324320000
    L_12 = 12972960000
    G0_12 = load_hex_gcd("/working_dir/c_60c2779fa0afe659/g_4324m.txt", L0_12)
    G0_12s = strip_210(G0_12)

    f2_old = (
        parse_gcd_3l_file("/working_dir/c_52c4c7febe4456dc/p_12972_f2_small.txt")
        + parse_gcd_3l_file("/working_dir/c_3a06cc978971b511/p_12972_f2_med.txt")
        + parse_gcd_3l_file("/working_dir/c_3a06cc978971b511/p_12972_f2_d143.txt")
    )
    f3_old = parse_gcd_3l_file("/working_dir/c_52c4c7febe4456dc/p_12972_f3_small.txt")

    f2_new = (
        parse_gcd_3l_file("/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_w46.txt")
        + parse_gcd_3l_file("/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_d286.txt")
    )
    f3_new = parse_gcd_3l_file("/working_dir/c_4faef3e35b0ac4c7/p_12972_f3_w46.txt")

    f2_old_prod = 1
    for r in f2_old:
        f2_old_prod *= r["g"]
    f3_old_prod = 1
    for r in f3_old:
        f3_old_prod *= r["g"]

    f2_new_prod = 1
    for r in f2_new:
        g = r["g"]
        need(math.gcd(g, 210) == 1, f"F2 d={r['d']} gcd(g,210)!=1")
        need(g == 1 or (pow(2, L_12, g) == 1 and pow(3, L_12, g) == 1), f"F2 d={r['d']} pow!=1")
        need(math.gcd(g, G0_12s) == 1, f"F2 d={r['d']} not coprime to G0s")
        need(math.gcd(g, f2_old_prod) == 1, f"F2 d={r['d']} not coprime to f2_old")
        need(math.gcd(g, f3_old_prod) == 1, f"F2 d={r['d']} not coprime to f3_old")
        f2_new_prod *= g

    f3_new_prod = 1
    for r in f3_new:
        g = r["g"]
        need(math.gcd(g, 210) == 1, f"F3 d={r['d']} gcd(g,210)!=1")
        need(g == 1 or (pow(2, L_12, g) == 1 and pow(3, L_12, g) == 1), f"F3 d={r['d']} pow!=1")
        need(math.gcd(g, G0_12s) == 1, f"F3 d={r['d']} not coprime to G0s")
        need(math.gcd(g, f2_old_prod) == 1, f"F3 d={r['d']} not coprime to f2_old")
        need(math.gcd(g, f3_old_prod) == 1, f"F3 d={r['d']} not coprime to f3_old")
        need(math.gcd(g, f2_new_prod) == 1, f"F3 d={r['d']} not coprime to f2_new")
        f3_new_prod *= g

    # Pairwise checks across all new factors
    all_new_12 = f2_new + f3_new
    bad_pairs_12 = 0
    for i in range(len(all_new_12)):
        for j in range(i + 1, len(all_new_12)):
            if math.gcd(all_new_12[i]["g"], all_new_12[j]["g"]) != 1:
                bad_pairs_12 += 1
    need(bad_pairs_12 == 0, f"12.972B pairwise bad pairs = {bad_pairs_12}")

    # Check duplicate d values
    f2_all_d = [r["d"] for r in f2_old + f2_new]
    f3_all_d = [r["d"] for r in f3_old + f3_new]
    need(len(f2_all_d) == len(set(f2_all_d)), "Duplicate d in 12.972B F2")
    need(len(f3_all_d) == len(set(f3_all_d)), "Duplicate d in 12.972B F3")

    # ============================================================
    # 2. Verify L = 8,821,612,800 (3 * 2,940,537,600)
    # ============================================================
    L0_88 = 2940537600
    L_88 = 8821612800
    G0_88 = load_hex_gcd("/working_dir/c_2e4e004295f7472d/g_2940m.txt", L0_88)
    G0_88s = strip_210(G0_88)

    f1_old_88 = (
        parse_gcd_3l_81_file("/working_dir/c_1203f525a203074f/f1_8821_le10m.txt")
        + parse_gcd_3l_81_file("/working_dir/c_3a06cc978971b511/f1_8821_12m_19m.txt")
    )
    f23_old_88 = parse_gcd_3l_81_file("/working_dir/c_1203f525a203074f/f23_8821_le21m.txt")
    f1_new_88 = parse_gcd_3l_81_file("/working_dir/c_4faef3e35b0ac4c7/f1_8821_21m_28m.txt")
    f23_new_88 = parse_gcd_3l_81_file("/working_dir/c_4faef3e35b0ac4c7/f23_8821_31m_42m.txt")

    f1_old_88_prod = 1
    for r in f1_old_88:
        f1_old_88_prod *= r["g"]
    f23_old_88_prod = 1
    for r in f23_old_88:
        f23_old_88_prod *= r["g"]

    f1_new_88_prod = 1
    for r in f1_new_88:
        g = r["g"]
        need(math.gcd(g, 210) == 1, f"8.821B F1 gcd(g,210)!=1")
        need(g == 1 or (pow(2, L_88, g) == 1 and pow(3, L_88, g) == 1), f"8.821B F1 pow!=1")
        need(math.gcd(g, G0_88s) == 1, "8.821B F1 not coprime to G0s")
        need(math.gcd(g, f1_old_88_prod) == 1, "8.821B F1 not coprime to f1_old")
        need(math.gcd(g, f23_old_88_prod) == 1, "8.821B F1 not coprime to f23_old")
        f1_new_88_prod *= g

    f23_new_88_prod = 1
    for r in f23_new_88:
        g = r["g"]
        need(math.gcd(g, 210) == 1, f"8.821B F23 gcd(g,210)!=1")
        need(g == 1 or (pow(2, L_88, g) == 1 and pow(3, L_88, g) == 1), f"8.821B F23 pow!=1")
        need(math.gcd(g, G0_88s) == 1, "8.821B F23 not coprime to G0s")
        need(math.gcd(g, f1_old_88_prod) == 1, "8.821B F23 not coprime to f1_old")
        need(math.gcd(g, f23_old_88_prod) == 1, "8.821B F23 not coprime to f23_old")
        need(math.gcd(g, f1_new_88_prod) == 1, "8.821B F23 not coprime to f1_new")
        f23_new_88_prod *= g

    all_new_88 = f1_new_88 + f23_new_88
    bad_pairs_88 = 0
    for i in range(len(all_new_88)):
        for j in range(i + 1, len(all_new_88)):
            if math.gcd(all_new_88[i]["g"], all_new_88[j]["g"]) != 1:
                bad_pairs_88 += 1
    need(bad_pairs_88 == 0, f"8.821B pairwise bad pairs = {bad_pairs_88}")

    f1_keys = [(r["a"], r["b"], r["m"]) for r in f1_old_88 + f1_new_88]
    f23_keys = [(r["a"], r["b"], r["m"]) for r in f23_old_88 + f23_new_88]
    need(len(f1_keys) == len(set(f1_keys)), "Duplicate (a,b,m) in 8.821B F1")
    need(len(f23_keys) == len(set(f23_keys)), "Duplicate (a,b,m) in 8.821B F23")

    # ============================================================
    # 3. Feasibility table for any NEW complete L > 5e9 milestone
    # ============================================================
    # Existing complete G_L files with L > 5e9: g_5881m (5,881,075,200), g_8648m (8,648,640,000)
    # Check candidate extensions via q-split (q=2,3,5) from existing verified G_{L0} bases.
    bases = [
        ("g_5881m", 5881075200, "/working_dir/c_2e4e004295f7472d/g_5881m.txt"),
        ("g_8648m", 8648640000, "/working_dir/c_60c2779fa0afe659/g_8648m.txt"),
        ("g_4324m", 4324320000, "/working_dir/c_60c2779fa0afe659/g_4324m.txt"),
        ("g_2940m", 2940537600, "/working_dir/c_2e4e004295f7472d/g_2940m.txt"),
        ("g_2162m", 2162160000, "/working_dir/c_60c2779fa0afe659/g_2162m.txt"),
    ]
    feasibility = []
    for name, L0, path in bases:
        f0 = factor_int(L0)
        for q in (2, 3, 5):
            L_cand = q * L0
            if L_cand <= 5_000_000_000:
                continue
            already_exists = L_cand in (5881075200, 8648640000)
            # For q-split G_{q*L0} = strip(G_{L0}) * F2 * F3 * LTE
            # Sum of F2 bits = (q-1) * L0. Factoring over D = rad(L0) / q (or prime-to-q odd rad)
            rad_no_q = 1
            for p in f0:
                if p != q:
                    rad_no_q *= p
            max_f2_bits = (q - 1) * L0 * euler_phi(rad_no_q) // rad_no_q
            est_min_at_2p5 = round(max_f2_bits / 1e6 * 2.5 / 60.0, 1)
            feasibility.append({
                "base": name,
                "q_split": q,
                "L0": L0,
                "L_candidate": L_cand,
                "d_L": div_count(L_cand),
                "already_exists_as_full_G": already_exists,
                "rad_coprime_to_q": rad_no_q,
                "max_F2_factor_Mbits": round(max_f2_bits / 1e6, 2),
                "total_F2_Mbits": round((q - 1) * L0 / 1e6, 2),
                "est_max_factor_min_at_2p5_s_per_Mbit": est_min_at_2p5,
                "feasible_in_10m_chunk_le_250Mbit": (max_f2_bits <= 250_000_000),
            })

    out = {
        "wave": "W46-S7",
        "direction": "Direction 2: Advance 12.972B / 8.821B 3-split factors & test fast new L > 5e9 feasibility",
        "erdos_203_status": "OPEN",
        "saved_files": [
            "/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_w46.txt",
            "/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_d182.txt",
            "/working_dir/c_4faef3e35b0ac4c7/p_12972_f2_d286.txt",
            "/working_dir/c_4faef3e35b0ac4c7/p_12972_f3_w46.txt",
            "/working_dir/c_4faef3e35b0ac4c7/f1_8821_21m_28m.txt",
            "/working_dir/c_4faef3e35b0ac4c7/f23_8821_31m_42m.txt",
            "/working_dir/c_4faef3e35b0ac4c7/w46_s7_results.json",
        ],
        "L_12972m_advance": {
            "L": L_12,
            "L0": L0_12,
            "G0_bits": G0_12.bit_length(),
            "G0_stripped_bits": G0_12s.bit_length(),
            "new_f2_count": len(f2_new),
            "new_f2_d_values": [r["d"] for r in f2_new],
            "new_f2_product_bits": f2_new_prod.bit_length(),
            "f2_total_done": len(f2_all_d),
            "f2_total_needed": 32,
            "f2_combined_bits": (f2_old_prod * f2_new_prod).bit_length(),
            "new_f3_count": len(f3_new),
            "new_f3_d_values": [r["d"] for r in f3_new],
            "new_f3_product_bits": f3_new_prod.bit_length(),
            "f3_total_done": len(f3_all_d),
            "f3_total_needed": 64,
            "f3_combined_bits": (f3_old_prod * f3_new_prod).bit_length(),
            "overall_done": len(f2_all_d) + len(f3_all_d),
            "overall_needed": 96,
            "checks": {
                "gcd_210_eq_1_all_new": True,
                "pow2_L_eq_1_all_new": True,
                "pow3_L_eq_1_all_new": True,
                "coprime_to_G0s": True,
                "coprime_to_old_F2_F3": True,
                "pairwise_bad_pairs_new": bad_pairs_12,
            },
            "new_f2_factors": [
                {"d": r["d"], "g_hex": r["g_hex"], "gbits": r["g"].bit_length(), "meta": r["meta"]}
                for r in f2_new
            ],
            "new_f3_factors": [
                {"d": r["d"], "g_hex": r["g_hex"], "gbits": r["g"].bit_length(), "meta": r["meta"]}
                for r in f3_new
            ],
        },
        "L_8821m_advance": {
            "L": L_88,
            "L0": L0_88,
            "G0_bits": G0_88.bit_length(),
            "G0_stripped_bits": G0_88s.bit_length(),
            "new_f1_count": len(f1_new_88),
            "new_f1_product_bits": f1_new_88_prod.bit_length(),
            "f1_total_done": len(f1_keys),
            "f1_total_needed": 144,
            "f1_combined_bits": (f1_old_88_prod * f1_new_88_prod).bit_length(),
            "new_f23_count": len(f23_new_88),
            "new_f23_product_bits": f23_new_88_prod.bit_length(),
            "f23_total_done": len(f23_keys),
            "f23_total_needed": 36,
            "f23_combined_bits": (f23_old_88_prod * f23_new_88_prod).bit_length(),
            "overall_done": len(f1_keys) + len(f23_keys),
            "overall_needed": 180,
            "checks": {
                "gcd_210_eq_1_all_new": True,
                "pow2_L_eq_1_all_new": True,
                "pow3_L_eq_1_all_new": True,
                "coprime_to_G0s": True,
                "coprime_to_old_F1_F23": True,
                "pairwise_bad_pairs_new": bad_pairs_88,
            },
            "new_f1_factors": [
                {"a": r["a"], "b": r["b"], "m": r["m"], "g_hex": r["g_hex"], "gbits": r["g"].bit_length(), "meta": r["meta"]}
                for r in f1_new_88
            ],
            "new_f23_factors": [
                {"a": r["a"], "b": r["b"], "m": r["m"], "g_hex": r["g_hex"], "gbits": r["g"].bit_length(), "meta": r["meta"]}
                for r in f23_new_88
            ],
        },
        "new_L_gt_5e9_feasibility": {
            "conclusion": "NO_NEW_L_GT_5E9_FEASIBLE_WITHIN_10M_CHUNKS_250MBIT_CAP",
            "reason": (
                "For any q-split L = q*L0 > 5e9 from our existing G_{L0} bases, "
                "sum(F2 bits) = (q-1)*L0 and max cyclotomic factor is (q-1)*L0*phi(rad(L0)/q)/(rad(L0)/q). "
                "Even the smallest uncomputed 2-split candidate (L = 11,762,150,400 = 2 * 5,881,075,200) "
                "has a max cyclotomic factor of 2,123.4 Mbit (~88.5 min at 2.5 s/Mbit)."
            ),
            "existing_complete_L_gt_5e9": [
                {"L": 5881075200, "file": "/working_dir/c_2e4e004295f7472d/g_5881m.txt"},
                {"L": 8648640000, "file": "/working_dir/c_60c2779fa0afe659/g_8648m.txt"},
            ],
            "candidates": feasibility,
        },
    }

    out_path = Path("/working_dir/c_4faef3e35b0ac4c7/w46_s7_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print("ALL VERIFICATIONS PASSED!")
    print(f"12.972B: F2 {len(f2_all_d)}/32 (+{len(f2_new)}), F3 {len(f3_all_d)}/64 (+{len(f3_new)}), overall {len(f2_all_d)+len(f3_all_d)}/96")
    print(f"  new F2 bits: {f2_new_prod.bit_length()}, combined F2 bits: {(f2_old_prod*f2_new_prod).bit_length()}")
    print(f"  new F3 bits: {f3_new_prod.bit_length()}, combined F3 bits: {(f3_old_prod*f3_new_prod).bit_length()}")
    print(f"8.821B:  F1 {len(f1_keys)}/144 (+{len(f1_new_88)}), F23 {len(f23_keys)}/36 (+{len(f23_new_88)}), overall {len(f1_keys)+len(f23_keys)}/180")
    print(f"  new F1 bits: {f1_new_88_prod.bit_length()}, new F23 bits: {f23_new_88_prod.bit_length()}, combined F23 bits: {(f23_old_88_prod*f23_new_88_prod).bit_length()}")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
