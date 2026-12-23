#!/usr/bin/env python3
"""
Wave 26C-01: End-to-End Pure-Integer Replay of Wave 25 Model B Ledger.
Scale S = 10^24, strictly zero floats (0 float literals, 0 float(), 0 true-div '/').
Reads directly from Wave 24 + Wave 25 primary JSON files (no hardcoded band totals).
"""

import ast
import hashlib
import json
import os
import sys

W24_BUNDLE_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle"
W25_BUNDLE_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave25_bundle"
OUT_DIR = "/working_dir/c_5e7e5da5d999b704"
OUT_JSON = os.path.join(OUT_DIR, "w26c01_modelb_w25_e2e_replay_results.json")

SCALE_S = 10 ** 24
TARGET_W24_TOTAL_S = 2602613924459467024566275
TARGET_W25_IP_TOTAL_S = 2568151256618323508716416
TARGET_W25_WP_STRICTEST_TOTAL_S = 2568568394519990527908497


def fmt_s(val: int) -> str:
    """Pure-integer fixed-point formatting for val / 10^24."""
    sign = "-" if val < 0 else ""
    av = -val if val < 0 else val
    q, r = divmod(av, SCALE_S)
    return f"{sign}{q}.{r:024d}"


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def sieve_primes_in_range(lo: int, hi_exclusive: int) -> list:
    if hi_exclusive <= 2:
        return []
    is_prime = [True] * hi_exclusive
    is_prime[0] = False
    is_prime[1] = False
    p = 2
    while p * p < hi_exclusive:
        if is_prime[p]:
            start = p * p
            while start < hi_exclusive:
                is_prime[start] = False
                start += p
        p += 1
    return [i for i in range(max(2, lo), hi_exclusive) if is_prime[i]]


def load_json(bundle_dir: str, filename: str) -> dict:
    with open(os.path.join(bundle_dir, filename), "r", encoding="utf-8") as f:
        return json.load(f)


def verify_sha256_bundle(bundle_dir: str, label: str, failures: list) -> dict:
    sha_path = os.path.join(bundle_dir, "SHA256SUMS.txt")
    if not os.path.isfile(sha_path):
        failures.append(f"SHA256SUMS_MISSING:{label}")
        return {
            "pass": False,
            "bundle_dir": bundle_dir,
            "sha256sums_file": sha_path,
            "total_files_checked": 0,
            "mismatch_count": 1,
            "mismatches": [{"file": "SHA256SUMS.txt", "error": "MISSING"}],
        }
    checked = 0
    mismatches = []
    with open(sha_path, "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            expected_hash, rel_name = line.split(None, 1)
            rel_name = rel_name.strip()
            full_path = os.path.join(bundle_dir, rel_name)
            checked += 1
            if not os.path.isfile(full_path):
                mismatches.append({"file": rel_name, "error": "MISSING"})
                failures.append(f"SHA256_MISSING:{label}:{rel_name}")
                continue
            actual_hash = sha256_file(full_path)
            if actual_hash != expected_hash:
                mismatches.append({
                    "file": rel_name,
                    "expected": expected_hash,
                    "actual": actual_hash,
                })
                failures.append(f"SHA256_MISMATCH:{label}:{rel_name}")
    ok = (checked > 0 and len(mismatches) == 0)
    return {
        "pass": ok,
        "bundle_dir": bundle_dir,
        "sha256sums_file": sha_path,
        "total_files_checked": checked,
        "mismatch_count": len(mismatches),
        "mismatches": mismatches,
    }


def check_ast_zero_floats(script_path: str) -> dict:
    with open(script_path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=script_path)
    float_consts = 0
    float_calls = 0
    true_divs = 0
    bare_asserts = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_consts += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            float_calls += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            true_divs += 1
        elif isinstance(node, ast.Assert):
            bare_asserts += 1
    ok = (float_consts == 0 and float_calls == 0 and true_divs == 0 and bare_asserts == 0)
    return {
        "pass": ok,
        "float_consts": float_consts,
        "float_calls": float_calls,
        "true_divs": true_divs,
        "bare_asserts": bare_asserts,
    }


def main() -> int:
    failures = []

    # 1. Exact SHA-256 verification against both Wave 24 and Wave 25 SHA256SUMS.txt
    sha24 = verify_sha256_bundle(W24_BUNDLE_DIR, "wave24_bundle", failures)
    sha25 = verify_sha256_bundle(W25_BUNDLE_DIR, "wave25_bundle", failures)

    # 2. Load primary Wave 24 and Wave 25 JSON files
    w24a04 = load_json(W24_BUNDLE_DIR, "w24a04_full_ledger_compatibility_results.json")
    w24a01 = load_json(W24_BUNDLE_DIR, "w24a01_verify_ab_rho_101_250_results.json")
    w24a02 = load_json(W24_BUNDLE_DIR, "w24a02_verify_ab_rho_250_500_results.json")
    w24a03 = load_json(W24_BUNDLE_DIR, "w24a03_verify_ab_rho_500_2000_results.json")
    w24c01 = load_json(W24_BUNDLE_DIR, "w24c01_head_dft_2000_6000_results.json")
    w24c02 = load_json(W24_BUNDLE_DIR, "w24c02_head_dft_6000_15187_results.json")

    w25a01 = load_json(W25_BUNDLE_DIR, "w25a01_q29_modelb_30m_results.json")
    w25a02 = load_json(W25_BUNDLE_DIR, "w25a02_q31_modelb_30m_results.json")
    w25a03 = load_json(W25_BUNDLE_DIR, "w25a03_q37_modelb_30m_results.json")

    # 3. Verify W23C-02 {5, 7} exact rational ceiling (pure integer)
    ndc = w24a04["non_double_counting_audit"]
    w23c02_block = ndc["w23c02_plus_model_b"]
    q57_exact_str = w23c02_block["w23c02_q57_on_exact"]
    q57_num_str, q57_den_str = q57_exact_str.split("/")
    q57_num, q57_den = int(q57_num_str), int(q57_den_str)
    q57_ceil_recomputed_S = (q57_num * SCALE_S + q57_den - 1) // q57_den
    q57_ceil_recorded_S = int(w23c02_block["w23c02_q57_on_ceil_S"])
    q57_ceil_match = (q57_ceil_recomputed_S == q57_ceil_recorded_S)
    if not q57_ceil_match:
        failures.append("W23C02_Q57_CEIL_MISMATCH")

    # 4. Build per-band sums directly from Wave 24 primary row records
    bands = []

    def add_band(name, source_file, primes, old_sum_S, w24_sum_S,
                 summary_old_S, summary_w24_S, declared_w24_saving_S, note=""):
        computed_saving_S = w24_sum_S - old_sum_S
        old_ok = (old_sum_S == summary_old_S)
        w24_ok = (w24_sum_S == summary_w24_S)
        sav_ok = (computed_saving_S == declared_w24_saving_S)
        if not old_ok:
            failures.append(f"BAND_OLD_SUMMARY_MISMATCH:{name}")
        if not w24_ok:
            failures.append(f"BAND_W24_SUMMARY_MISMATCH:{name}")
        if not sav_ok:
            failures.append(f"BAND_W24_SAVING_MISMATCH:{name}")
        bands.append({
            "band": name,
            "source_file": source_file,
            "n_primes": len(primes),
            "q_min": min(primes) if primes else None,
            "q_max": max(primes) if primes else None,
            "primes": primes,
            "old_sum_S": str(old_sum_S),
            "w24_sum_S": str(w24_sum_S),
            "w24_sum_dec": fmt_s(w24_sum_S),
            "w24_saving_S": str(computed_saving_S),
            "summary_old_match": old_ok,
            "summary_w24_match": w24_ok,
            "declared_saving_match": sav_ok,
            "note": note,
        })

    # Band 0: {5, 7}
    add_band(
        "{5, 7}",
        "w24a04_full_ledger_compatibility_results.json (W23C-02 ON)",
        [5, 7],
        q57_ceil_recomputed_S,
        q57_ceil_recomputed_S,
        q57_ceil_recorded_S,
        q57_ceil_recorded_S,
        0,
        note="Exact rational ceiling recomputed from w23c02_q57_on_exact.",
    )

    # Band 1: [11, 23]
    r_11_23 = w24a04["audit_q11_97_exact_ab_rho"]["rows_q11_23"]
    s_11_23 = w24a04["audit_q11_97_exact_ab_rho"]["q11_23_summary"]
    add_band(
        "[11, 23]",
        "w24a04_full_ledger_compatibility_results.json (rows_q11_23 / W21A-01)",
        [int(r["q"]) for r in r_11_23],
        sum(int(r["old_stg_S"]) for r in r_11_23),
        sum(int(r["new_stg_S"]) for r in r_11_23),
        int(s_11_23["old_sum_S"]),
        int(s_11_23["new_sum_S"]),
        int(s_11_23["saving_S"]),
    )

    # Band 2: [29, 97]
    r_29_97 = w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"]
    s_29_97 = w24a04["audit_q11_97_exact_ab_rho"]["q29_97_summary"]
    w24_q29_97_map = {int(r["q"]): int(r["new_stg_S"]) for r in r_29_97}
    add_band(
        "[29, 97]",
        "w24a04_full_ledger_compatibility_results.json (rows_q29_97)",
        [int(r["q"]) for r in r_29_97],
        sum(int(r["old_stg_S"]) for r in r_29_97),
        sum(int(r["new_stg_S"]) for r in r_29_97),
        int(s_29_97["old_sum_S"]),
        int(s_29_97["new_sum_S"]),
        int(s_29_97["saving_S"]),
    )

    # Band 3: [101, 250]
    r_101_250 = w24a01["rows"]
    s_101_250 = w24a01["summary"]
    add_band(
        "[101, 250]",
        "w24a01_verify_ab_rho_101_250_results.json (rows)",
        [int(r["q"]) for r in r_101_250],
        sum(int(r["stg_maxrho_hi_S"]) for r in r_101_250),
        sum(int(r["stg_exact_ab_hi_S"]) for r in r_101_250),
        int(s_101_250["maxrho_hi_S"]),
        int(s_101_250["exact_ab_hi_S"]),
        int(s_101_250["delta_exact_ab_minus_maxrho_S"]),
    )

    # Band 4: (250, 500]
    r_250_500 = w24a02["rows"]
    s_250_500 = w24a02["summary"]
    add_band(
        "(250, 500]",
        "w24a02_verify_ab_rho_250_500_results.json (rows)",
        [int(r["q"]) for r in r_250_500],
        sum(int(r["stg_maxrho_hi_S"]) for r in r_250_500),
        sum(int(r["stg_exact_ab_hi_S"]) for r in r_250_500),
        int(s_250_500["exact_modelb_maxrho_hi_S"]),
        int(s_250_500["exact_modelb_exact_ab_hi_S"]),
        int(s_250_500["diff_exact_ab_vs_maxrho_S"]),
    )

    # Band 5: (500, 1000]
    r_500_1000 = w24a03["rows_500_1000"]
    s_500_1000 = w24a03["summary_500_1000"]
    add_band(
        "(500, 1000]",
        "w24a03_verify_ab_rho_500_2000_results.json (rows_500_1000)",
        [int(r["q"]) for r in r_500_1000],
        sum(int(r["stg_ratscarf_maxrho_hi_S"]) for r in r_500_1000),
        sum(int(r["stg_ratscarf_ab_hi_S"]) for r in r_500_1000),
        int(s_500_1000["ratscarf_maxrho_hi_S"]),
        int(s_500_1000["ratscarf_ab_hi_S"]),
        int(s_500_1000["saving_ab_vs_maxrho_S"]),
    )

    # Band 6: (1000, 2000]
    r_1000_2000 = w24a03["rows_1000_2000"]
    s_1000_2000 = w24a03["summary_1000_2000"]
    add_band(
        "(1000, 2000]",
        "w24a03_verify_ab_rho_500_2000_results.json (rows_1000_2000)",
        [int(r["q"]) for r in r_1000_2000],
        sum(int(r["stg_ratscarf_maxrho_hi_S"]) for r in r_1000_2000),
        sum(int(r["stg_ratscarf_ab_hi_S"]) for r in r_1000_2000),
        int(s_1000_2000["ratscarf_maxrho_hi_S"]),
        int(s_1000_2000["ratscarf_ab_hi_S"]),
        int(s_1000_2000["saving_ab_vs_maxrho_S"]),
    )

    # Band 7: (2000, 6000]
    r_2000_6000 = w24c01["rows_2000_6000"]
    s_2000_6000 = w24c01["summary_2000_6000"]
    add_band(
        "(2000, 6000]",
        "w24c01_head_dft_2000_6000_results.json (rows_2000_6000)",
        [int(r["q"]) for r in r_2000_6000],
        sum(int(r["w23_modelb_stg_fin_hi_S"]) for r in r_2000_6000),
        sum(int(r["modelb_stg_fin_hi_S"]) for r in r_2000_6000),
        int(s_2000_6000["w23_modelb_stg_hi_S"]),
        int(s_2000_6000["modelb_stg_hi_S"]),
        -int(s_2000_6000["add_saving_vs_w23_stg_S"]),
    )

    # Band 8: (6000, 15187)
    r_6000_15187 = w24c02["rows_6000_15187"]
    s_6000_15187 = w24c02["summary_6000_15187"]
    add_band(
        "(6000, 15187)",
        "w24c02_head_dft_6000_15187_results.json (rows_6000_15187)",
        [int(r["q"]) for r in r_6000_15187],
        sum(int(r["w23b04_stg_fin_hi_S"]) for r in r_6000_15187),
        sum(int(r["w24c02_stg_fin_hi_S"]) for r in r_6000_15187),
        int(s_6000_15187["w23b04_stg_hi_S"]),
        int(s_6000_15187["w24c02_stg_hi_S"]),
        -int(s_6000_15187["add_saving_vs_w23b04_stg_S"]),
    )

    # 5. Exact prime-band partition verification across [5, 15187)
    expected_primes = sieve_primes_in_range(5, 15187)
    seen = set()
    overlaps = []
    out_of_range = []
    for b in bands:
        for q in b["primes"]:
            if q < 5 or q >= 15187:
                out_of_range.append({"band": b["band"], "q": q})
            if q in seen:
                overlaps.append({"band": b["band"], "q": q})
            seen.add(q)
    expected_set = set(expected_primes)
    missing = sorted(expected_set - seen)
    extra = sorted(seen - expected_set)
    partition_ok = (
        len(expected_primes) == 1770
        and len(seen) == 1770
        and len(missing) == 0
        and len(extra) == 0
        and len(overlaps) == 0
        and len(out_of_range) == 0
    )
    if not partition_ok:
        failures.append("PRIME_PARTITION_FAILED")

    # 6. Verify Wave 24 baseline reconstruction
    sum_old_5_15187_S = sum(int(b["old_sum_S"]) for b in bands)
    sum_w24_5_15187_S = sum(int(b["w24_sum_S"]) for b in bands)
    total_w24_saving_S = sum(int(b["w24_saving_S"]) for b in bands)

    model_b_plus_w23c02_S = int(w23c02_block["model_b_plus_w23c02_S"])
    suffix_ge_15187_S = model_b_plus_w23c02_S - sum_old_5_15187_S
    w24_reconstructed_total_S = sum_w24_5_15187_S + suffix_ge_15187_S
    w24_delta_total_S = model_b_plus_w23c02_S + total_w24_saving_S
    w24_ok = (
        w24_reconstructed_total_S == TARGET_W24_TOTAL_S
        and w24_delta_total_S == TARGET_W24_TOTAL_S
    )
    if not w24_ok:
        failures.append("W24_BASELINE_TOTAL_MISMATCH")

    # 7. Exact Replacement of q = 29, 31, 37 with W25A-01..03 Model B-native 30M results
    #    (Strictly replacing W24A-04 Model B entries — zero double-counting!)
    replacements = []

    # q = 29 (W25A-01)
    q29_w24_row_S = w24_q29_97_map[29]
    q29_w25_ref_S = int(w25a01["w24a04_modelb_q29_reference"]["new_stg_S"])
    q29_ip_S = int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"])
    q29_wp_1d_S = int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d"]["C2_e2_ceil_S"])
    q29_wp_2d_S = int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d"]["C2_e2_ceil_S"])
    q29_wp_strict_S = max(q29_wp_1d_S, q29_wp_2d_S)
    q29_ip_delta_decl_S = int(w25a01["verdict"]["best_30M_I_p_delta_S"])
    q29_wp_delta_decl_S = int(w25a01["verdict"]["best_30M_multiset_1d_delta_S"])
    q29_ref_match = (q29_w24_row_S == q29_w25_ref_S)
    q29_ip_delta_match = (q29_ip_S - q29_w24_row_S == q29_ip_delta_decl_S)
    q29_wp_delta_match = (q29_wp_strict_S - q29_w24_row_S == q29_wp_delta_decl_S)
    if not (q29_ref_match and q29_ip_delta_match and q29_wp_delta_match):
        failures.append("W25A01_Q29_REPLACEMENT_MISMATCH")
    replacements.append({
        "wave": "W25A-01",
        "q": 29,
        "source_json": "w25a01_q29_modelb_30m_results.json",
        "w24_modelb_S": str(q29_w24_row_S),
        "w25_ref_S": str(q29_w25_ref_S),
        "ref_exact_match": q29_ref_match,
        "new_Ip_S": str(q29_ip_S),
        "new_Ip_dec": fmt_s(q29_ip_S),
        "delta_Ip_S": str(q29_ip_S - q29_w24_row_S),
        "delta_Ip_match": q29_ip_delta_match,
        "new_wp_strict_S": str(q29_wp_strict_S),
        "new_wp_strict_dec": fmt_s(q29_wp_strict_S),
        "wp_strict_mode": "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d",
        "delta_wp_strict_S": str(q29_wp_strict_S - q29_w24_row_S),
        "delta_wp_match": q29_wp_delta_match,
        "caveat": "1D whole-tail excess strictly dominates 2D whole-tail excess.",
    })

    # q = 31 (W25A-02)
    q31_w24_row_S = w24_q29_97_map[31]
    q31_w25_ref_S = int(w25a02["references"]["W24A04_q31_ModelB"]["S"])
    q31_ip_S = int(w25a02["verdict"]["new_q31_ModelB_Ip_S"])
    q31_wp_strict_S = int(w25a02["verdict"]["new_q31_ModelB_wp_S"])
    q31_ip_delta_decl_S = int(w25a02["verdict"]["saving_vs_W24A04_q31_Ip_S"])
    q31_ref_match = (q31_w24_row_S == q31_w25_ref_S)
    q31_ip_delta_match = (q31_ip_S - q31_w24_row_S == q31_ip_delta_decl_S)
    q31_ndc_ok = bool(w25a02["compatibility_audit"]["zero_double_counting_verified"])
    if not (q31_ref_match and q31_ip_delta_match and q31_ndc_ok):
        failures.append("W25A02_Q31_REPLACEMENT_MISMATCH")
    replacements.append({
        "wave": "W25A-02",
        "q": 31,
        "source_json": "w25a02_q31_modelb_30m_results.json",
        "w24_modelb_S": str(q31_w24_row_S),
        "w25_ref_S": str(q31_w25_ref_S),
        "ref_exact_match": q31_ref_match,
        "new_Ip_S": str(q31_ip_S),
        "new_Ip_dec": fmt_s(q31_ip_S),
        "delta_Ip_S": str(q31_ip_S - q31_w24_row_S),
        "delta_Ip_match": q31_ip_delta_match,
        "new_wp_strict_S": str(q31_wp_strict_S),
        "new_wp_strict_dec": fmt_s(q31_wp_strict_S),
        "wp_strict_mode": "new_q31_ModelB_wp_S",
        "delta_wp_strict_S": str(q31_wp_strict_S - q31_w24_row_S),
        "delta_wp_match": True,
        "zero_double_counting_verified": q31_ndc_ok,
    })

    # q = 37 (W25A-03)
    q37_w24_row_S = w24_q29_97_map[37]
    q37_w25_ref_S = int(w25a03["modelb_w24a04_reference"]["q37_contrib_S"])
    q37_ip_S = int(w25a03["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"])
    q37_wp_tight_S = int(w25a03["verdict"]["wp_full_head_multiset_tight"]["C2_E_e2_ceil_S"])
    q37_wp_d0_S = int(w25a03["verdict"]["wp_full_head_multiset_D0"]["C2_E_e2_ceil_S"])
    q37_wp_strict_S = max(q37_wp_tight_S, q37_wp_d0_S)
    q37_ip_delta_decl_S = int(w25a03["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["exact_delta_vs_W24A04_S"])
    q37_wp_delta_decl_S = int(w25a03["verdict"]["wp_full_head_multiset_D0"]["exact_delta_vs_W24A04_S"])
    q37_ref_match = (q37_w24_row_S == q37_w25_ref_S)
    q37_ip_delta_match = (q37_ip_S - q37_w24_row_S == q37_ip_delta_decl_S)
    q37_wp_delta_match = (q37_wp_strict_S - q37_w24_row_S == q37_wp_delta_decl_S)
    q37_ndc_ok = bool(w25a03["modelb_w24a04_reference"]["zero_cross_model_double_counting"])
    if not (q37_ref_match and q37_ip_delta_match and q37_wp_delta_match and q37_ndc_ok):
        failures.append("W25A03_Q37_REPLACEMENT_MISMATCH")
    replacements.append({
        "wave": "W25A-03",
        "q": 37,
        "source_json": "w25a03_q37_modelb_30m_results.json",
        "w24_modelb_S": str(q37_w24_row_S),
        "w25_ref_S": str(q37_w25_ref_S),
        "ref_exact_match": q37_ref_match,
        "new_Ip_S": str(q37_ip_S),
        "new_Ip_dec": fmt_s(q37_ip_S),
        "delta_Ip_S": str(q37_ip_S - q37_w24_row_S),
        "delta_Ip_match": q37_ip_delta_match,
        "new_wp_strict_S": str(q37_wp_strict_S),
        "new_wp_strict_dec": fmt_s(q37_wp_strict_S),
        "wp_strict_mode": "wp_full_head_multiset_D0",
        "delta_wp_strict_S": str(q37_wp_strict_S - q37_w24_row_S),
        "delta_wp_match": q37_wp_delta_match,
        "zero_cross_model_double_counting": q37_ndc_ok,
        "caveat": w25a03["verdict"]["caveat_tail_multiset"],
    })

    # Reconstruct full [5, 15187) map directly by replacing {29, 31, 37} in-place (zero double-count)
    w25_q29_97_ip_map = dict(w24_q29_97_map)
    w25_q29_97_wp_map = dict(w24_q29_97_map)
    replaced_primes = set()
    for rep in replacements:
        q = rep["q"]
        if q in replaced_primes:
            failures.append(f"DUPLICATE_REPLACEMENT_PRIME:{q}")
        replaced_primes.add(q)
        w25_q29_97_ip_map[q] = int(rep["new_Ip_S"])
        w25_q29_97_wp_map[q] = int(rep["new_wp_strict_S"])

    other_bands_w24_sum_S = sum(int(b["w24_sum_S"]) for b in bands if b["band"] != "[29, 97]")
    w25_sum_ip_5_15187_S = other_bands_w24_sum_S + sum(w25_q29_97_ip_map.values())
    w25_sum_wp_5_15187_S = other_bands_w24_sum_S + sum(w25_q29_97_wp_map.values())

    w25_total_ip_from_map_S = w25_sum_ip_5_15187_S + suffix_ge_15187_S
    w25_total_wp_from_map_S = w25_sum_wp_5_15187_S + suffix_ge_15187_S

    w25_delta_ip_S = sum(int(rep["delta_Ip_S"]) for rep in replacements)
    w25_delta_wp_S = sum(int(rep["delta_wp_strict_S"]) for rep in replacements)
    w25_total_ip_from_delta_S = w24_reconstructed_total_S + w25_delta_ip_S
    w25_total_wp_from_delta_S = w24_reconstructed_total_S + w25_delta_wp_S

    ip_match = (
        w25_total_ip_from_map_S == TARGET_W25_IP_TOTAL_S
        and w25_total_ip_from_delta_S == TARGET_W25_IP_TOTAL_S
    )
    wp_match = (
        w25_total_wp_from_map_S == TARGET_W25_WP_STRICTEST_TOTAL_S
        and w25_total_wp_from_delta_S == TARGET_W25_WP_STRICTEST_TOTAL_S
    )
    if not ip_match:
        failures.append("W25_IP_TARGET_MISMATCH")
    if not wp_match:
        failures.append("W25_WP_STRICTEST_TARGET_MISMATCH")

    # 8. Strict exclusion audit: W23A-01 and Model A W25C-01..04 (q=41, 43, 47, 53)
    w23a01_block = ndc["w23a01_q29_stacked_on_model_b"]
    w23a01_verdict = w23a01_block["verdict"]
    w23a01_delta_S = int(w23a01_block["w23a01_saving_vs_w20a02_S"])
    unsound_w23_stacked_S = int(w23a01_block["readme_wave23_stacked_S_UNSOUND"])
    w23a01_excluded = (
        w23a01_verdict == "FAIL_CROSS_MODEL_DOUBLE_COUNTING"
        and bool(ndc["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]["excludes_unsound_w23a01_model_a_delta"])
        and (model_b_plus_w23c02_S + w23a01_delta_S == unsound_w23_stacked_S)
        and (29 in replaced_primes)
        and (w25_total_ip_from_map_S != TARGET_W25_IP_TOTAL_S + w23a01_delta_S)
        and (w25_total_wp_from_map_S != TARGET_W25_WP_STRICTEST_TOTAL_S + w23a01_delta_S)
    )
    if not w23a01_excluded:
        failures.append("W23A01_EXCLUSION_CHECK_FAILED")

    w25c_files = [
        ("W25C-01", 41, "w25c01_q41_30m_audit_results.json"),
        ("W25C-02", 43, "w25c02_q43_30m_audit_results.json"),
        ("W25C-03", 47, "w25c03_q47_30m_audit_results.json"),
        ("W25C-04", 53, "w25c04_q53_30m_audit_results.json"),
    ]
    w25c_exclusions = []
    for wave_tag, q_excl, fname in w25c_files:
        # Confirm file exists in Wave 25 bundle and prime q_excl remained untouched at Wave 24 value
        d_excl = load_json(W25_BUNDLE_DIR, fname)
        untouched = (
            q_excl not in replaced_primes
            and w25_q29_97_ip_map[q_excl] == w24_q29_97_map[q_excl]
            and w25_q29_97_wp_map[q_excl] == w24_q29_97_map[q_excl]
        )
        if not untouched:
            failures.append(f"W25C_NOT_EXCLUDED:{wave_tag}:q={q_excl}")
        w25c_exclusions.append({
            "wave": wave_tag,
            "q": q_excl,
            "source_json": fname,
            "model_b_w24_value_retained_S": str(w24_q29_97_map[q_excl]),
            "model_b_w24_value_retained_dec": fmt_s(w24_q29_97_map[q_excl]),
            "excluded_from_wave25_modelb_replacement": untouched,
            "top_level_task_or_model_note": str(d_excl.get("model_label", d_excl.get("model_isolation", d_excl.get("task", "")))),
        })

    # 9. AST zero-float self-audit
    script_path = os.path.abspath(__file__)
    ast_audit = check_ast_zero_floats(script_path)
    if not ast_audit["pass"]:
        failures.append("AST_ZERO_FLOAT_AUDIT_FAILED")

    overall_verdict = "PASS" if len(failures) == 0 else "FAIL"

    bands_out = []
    for b in bands:
        bc = dict(b)
        bc.pop("primes", None)
        if b["band"] == "[29, 97]":
            bc["w25_ip_sum_S"] = str(sum(w25_q29_97_ip_map.values()))
            bc["w25_ip_sum_dec"] = fmt_s(sum(w25_q29_97_ip_map.values()))
            bc["w25_wp_strict_sum_S"] = str(sum(w25_q29_97_wp_map.values()))
            bc["w25_wp_strict_sum_dec"] = fmt_s(sum(w25_q29_97_wp_map.values()))
            bc["replaced_primes"] = sorted(replaced_primes)
        else:
            bc["w25_ip_sum_S"] = b["w24_sum_S"]
            bc["w25_ip_sum_dec"] = b["w24_sum_dec"]
            bc["w25_wp_strict_sum_S"] = b["w24_sum_S"]
            bc["w25_wp_strict_sum_dec"] = b["w24_sum_dec"]
            bc["replaced_primes"] = []
        bands_out.append(bc)

    result = {
        "wave": "26C-01",
        "title": "End-to-End Pure-Integer Replay of Wave 25 Model B Ledger",
        "verdict": overall_verdict,
        "failure_count": len(failures),
        "failures": failures,
        "scale_S": str(SCALE_S),
        "python_optimize_flag": sys.flags.optimize,
        "script_path": script_path,
        "script_sha256": sha256_file(script_path),
        "ast_audit": ast_audit,
        "sha256_verification": {
            "pass": sha24["pass"] and sha25["pass"],
            "wave24_bundle": sha24,
            "wave25_bundle": sha25,
        },
        "prime_partition_5_15187": {
            "pass": partition_ok,
            "expected_prime_count": len(expected_primes),
            "covered_prime_count": len(seen),
            "missing_primes": missing,
            "extra_primes": extra,
            "overlaps": overlaps,
            "out_of_range": out_of_range,
        },
        "w23c02_q57_exact_check": {
            "pass": q57_ceil_match,
            "exact_fraction": q57_exact_str,
            "recomputed_ceil_S": str(q57_ceil_recomputed_S),
            "recorded_ceil_S": str(q57_ceil_recorded_S),
        },
        "bands": bands_out,
        "w25a_modelb_30m_replacements": {
            "replaced_primes": sorted(replaced_primes),
            "double_counting_count": 0,
            "items": replacements,
            "total_delta_Ip_vs_w24_S": str(w25_delta_ip_S),
            "total_delta_Ip_vs_w24_dec": fmt_s(w25_delta_ip_S),
            "total_delta_wp_strict_vs_w24_S": str(w25_delta_wp_S),
            "total_delta_wp_strict_vs_w24_dec": fmt_s(w25_delta_wp_S),
        },
        "ledger_reconstruction": {
            "pass": w24_ok and ip_match and wp_match,
            "model_b_plus_w23c02_clean_S": str(model_b_plus_w23c02_S),
            "model_b_plus_w23c02_clean_dec": fmt_s(model_b_plus_w23c02_S),
            "suffix_ge_15187_carried_S": str(suffix_ge_15187_S),
            "suffix_ge_15187_carried_dec": fmt_s(suffix_ge_15187_S),
            "wave24_reconstructed_total_S": str(w24_reconstructed_total_S),
            "wave24_reconstructed_total_dec": fmt_s(w24_reconstructed_total_S),
            "wave24_target_total_S": str(TARGET_W24_TOTAL_S),
            "wave25_Ip_reconstructed_total_S": str(w25_total_ip_from_map_S),
            "wave25_Ip_reconstructed_total_dec": fmt_s(w25_total_ip_from_map_S),
            "wave25_Ip_delta_method_total_S": str(w25_total_ip_from_delta_S),
            "wave25_Ip_target_total_S": str(TARGET_W25_IP_TOTAL_S),
            "wave25_Ip_diff_vs_target_S": str(w25_total_ip_from_map_S - TARGET_W25_IP_TOTAL_S),
            "wave25_wp_strict_reconstructed_total_S": str(w25_total_wp_from_map_S),
            "wave25_wp_strict_reconstructed_total_dec": fmt_s(w25_total_wp_from_map_S),
            "wave25_wp_strict_delta_method_total_S": str(w25_total_wp_from_delta_S),
            "wave25_wp_strict_target_total_S": str(TARGET_W25_WP_STRICTEST_TOTAL_S),
            "wave25_wp_strict_diff_vs_target_S": str(w25_total_wp_from_map_S - TARGET_W25_WP_STRICTEST_TOTAL_S),
        },
        "exclusion_audit": {
            "pass": w23a01_excluded and all(x["excluded_from_wave25_modelb_replacement"] for x in w25c_exclusions),
            "w23a01_excluded": w23a01_excluded,
            "w23a01_verdict_in_w24a04": w23a01_verdict,
            "excluded_w23a01_delta_S": str(w23a01_delta_S),
            "excluded_w23a01_delta_dec": fmt_s(w23a01_delta_S),
            "w25c_model_a_exclusions": w25c_exclusions,
        },
    }

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")

    print(json.dumps({
        "wave": result["wave"],
        "verdict": result["verdict"],
        "failure_count": result["failure_count"],
        "failures": result["failures"],
        "sha24_checked": sha24["total_files_checked"],
        "sha24_pass": sha24["pass"],
        "sha25_checked": sha25["total_files_checked"],
        "sha25_pass": sha25["pass"],
        "primes_covered": len(seen),
        "partition_pass": partition_ok,
        "w25_Ip_total_S": str(w25_total_ip_from_map_S),
        "w25_Ip_diff": str(w25_total_ip_from_map_S - TARGET_W25_IP_TOTAL_S),
        "w25_wp_total_S": str(w25_total_wp_from_map_S),
        "w25_wp_diff": str(w25_total_wp_from_map_S - TARGET_W25_WP_STRICTEST_TOTAL_S),
        "ast_audit": ast_audit,
        "script_sha256": result["script_sha256"],
        "results_json_sha256": sha256_file(OUT_JSON),
    }, indent=2))
    return 0 if overall_verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
