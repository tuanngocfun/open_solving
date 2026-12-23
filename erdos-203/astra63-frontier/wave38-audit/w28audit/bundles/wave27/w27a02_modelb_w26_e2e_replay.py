#!/usr/bin/env python3
"""
Wave 27A-02: End-to-End Pure-Integer Replay of Wave 26 Model B Ledger.
Scale S = 10^24, strictly zero floats (0 float literals, 0 float(), 0 true-div '/').
Reads directly from Wave 24, Wave 25, and Wave 26 primary JSON files
(plus W21A-02 primary JSON for independent 5M bit-for-bit stats parity across all 16 Heavy-16 primes).
"""

import ast
import hashlib
import json
import os
import sys

W24_BUNDLE_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle"
W25_BUNDLE_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave25_bundle"
W26_BUNDLE_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle"
W21A02_JSON = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16/w21a02_modelb_heavy16_results.json"

OUT_DIR = "/working_dir/c_64eb6f5f380624fa"
OUT_JSON = os.path.join(OUT_DIR, "w27a02_modelb_w26_e2e_replay_results.json")

SCALE_S = 10 ** 24
TARGET_W24_TOTAL_S = 2602613924459467024566275
TARGET_W25_IP_TOTAL_S = 2568151256618323508716416
TARGET_W25_WP_TOTAL_S = 2568568394519990527908497
TARGET_W26_IP_TOTAL_S = 2475009693664433590458137
TARGET_W26_WP_TOTAL_S = 2475677280334422317866548

EXPECTED_HEAVY16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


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

    # 1. Exact SHA-256 verification against all 3 SHA256SUMS.txt manifests
    sha24 = verify_sha256_bundle(W24_BUNDLE_DIR, "wave24_bundle", failures)
    sha25 = verify_sha256_bundle(W25_BUNDLE_DIR, "wave25_bundle", failures)
    sha26 = verify_sha256_bundle(W26_BUNDLE_DIR, "wave26_bundle", failures)

    # 2. Load primary Wave 24, Wave 25, Wave 26, and W21A-02 JSON files
    w24a04 = load_json(W24_BUNDLE_DIR, "w24a04_full_ledger_compatibility_results.json")
    w24a01 = load_json(W24_BUNDLE_DIR, "w24a01_verify_ab_rho_101_250_results.json")
    w24a02 = load_json(W24_BUNDLE_DIR, "w24a02_verify_ab_rho_250_500_results.json")
    w24a03 = load_json(W24_BUNDLE_DIR, "w24a03_verify_ab_rho_500_2000_results.json")
    w24c01 = load_json(W24_BUNDLE_DIR, "w24c01_head_dft_2000_6000_results.json")
    w24c02 = load_json(W24_BUNDLE_DIR, "w24c02_head_dft_6000_15187_results.json")

    w25a01 = load_json(W25_BUNDLE_DIR, "w25a01_q29_modelb_30m_results.json")
    w25a02 = load_json(W25_BUNDLE_DIR, "w25a02_q31_modelb_30m_results.json")
    w25a03 = load_json(W25_BUNDLE_DIR, "w25a03_q37_modelb_30m_results.json")

    w26a01 = load_json(W26_BUNDLE_DIR, "w26a01_q41_modelb_30m_results.json")
    w26a02 = load_json(W26_BUNDLE_DIR, "w26a02_q43_modelb_30m_results.json")
    w26a03 = load_json(W26_BUNDLE_DIR, "w26a03_q47_modelb_30m_results.json")
    w26a04 = load_json(W26_BUNDLE_DIR, "w26a04_q53_modelb_30m_results.json")
    w26b01 = load_json(W26_BUNDLE_DIR, "w26b01_q59_61_modelb_30m_results.json")
    w26b02 = load_json(W26_BUNDLE_DIR, "w26b02_q67_71_modelb_30m_results.json")
    w26b03 = load_json(W26_BUNDLE_DIR, "w26b03_q73_79_modelb_30m_results.json")
    w26b04 = load_json(W26_BUNDLE_DIR, "w26b04_q83_89_97_modelb_30m_results.json")

    w21a02_exists = os.path.isfile(W21A02_JSON)
    w21a02_stats_by_q = {}
    if w21a02_exists:
        with open(W21A02_JSON, "r", encoding="utf-8") as f:
            w21a02_data = json.load(f)
        for row in w21a02_data["rows"]:
            w21a02_stats_by_q[int(row["q"])] = row["stats"]
    else:
        failures.append("W21A02_JSON_MISSING")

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

    # 7. Exact replacement of ALL 16 Heavy-16 primes (q=29..97)
    replacements = []

    def add_replacement(wave_tag, q, source_json, ref_S, new_ip_S, new_wp_S,
                        decl_delta_ip_S, decl_delta_wp_S, wp_mode,
                        baseline_5m_stats, explicit_json_parity_flag,
                        caveat=""):
        w24_S = w24_q29_97_map[q]
        ref_match = (w24_S == ref_S)
        delta_ip_S = new_ip_S - w24_S
        delta_wp_S = new_wp_S - w24_S
        ip_delta_match = (decl_delta_ip_S is None) or (delta_ip_S == decl_delta_ip_S)
        wp_delta_match = (decl_delta_wp_S is None) or (delta_wp_S == decl_delta_wp_S)

        w21_stats = w21a02_stats_by_q.get(q)
        stats_5m_parity = (w21_stats is not None and baseline_5m_stats == w21_stats)

        if not (ref_match and ip_delta_match and wp_delta_match and stats_5m_parity):
            failures.append(f"HEAVY16_CHECK_FAILED:{wave_tag}:q={q}")

        replacements.append({
            "wave": wave_tag,
            "q": q,
            "source_json": source_json,
            "w24_modelb_S": str(w24_S),
            "ref_S": str(ref_S),
            "ref_exact_match": ref_match,
            "new_Ip_S": str(new_ip_S),
            "new_Ip_dec": fmt_s(new_ip_S),
            "delta_Ip_S": str(delta_ip_S),
            "delta_Ip_match": ip_delta_match,
            "new_wp_S": str(new_wp_S),
            "new_wp_dec": fmt_s(new_wp_S),
            "wp_mode": wp_mode,
            "delta_wp_S": str(delta_wp_S),
            "delta_wp_match": wp_delta_match,
            "stats_5m_exact_parity_vs_W21A02": stats_5m_parity,
            "explicit_json_parity_flag": explicit_json_parity_flag,
            "caveat": caveat,
        })

    # Wave 25A (q = 29, 31, 37)
    add_replacement(
        "W25A-01", 29, "w25a01_q29_modelb_30m_results.json",
        int(w25a01["w24a04_modelb_q29_reference"]["new_stg_S"]),
        int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"]),
        max(
            int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d"]["C2_e2_ceil_S"]),
            int(w25a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d"]["C2_e2_ceil_S"]),
        ),
        int(w25a01["verdict"]["best_30M_I_p_delta_S"]),
        int(w25a01["verdict"]["best_30M_multiset_1d_delta_S"]),
        "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d",
        w25a01["baseline_5M_modelb_verified"]["stats"],
        None,
        caveat="1D whole-tail excess strictly dominates 2D whole-tail excess.",
    )
    add_replacement(
        "W25A-02", 31, "w25a02_q31_modelb_30m_results.json",
        int(w25a02["references"]["W24A04_q31_ModelB"]["S"]),
        int(w25a02["verdict"]["new_q31_ModelB_Ip_S"]),
        int(w25a02["verdict"]["new_q31_ModelB_wp_S"]),
        int(w25a02["verdict"]["saving_vs_W24A04_q31_Ip_S"]),
        None,
        "new_q31_ModelB_wp_S",
        w25a02["baseline_5M_verified"]["stats"],
        None,
        caveat="e > 30M tail residual remains I_p-weighted.",
    )
    add_replacement(
        "W25A-03", 37, "w25a03_q37_modelb_30m_results.json",
        int(w25a03["modelb_w24a04_reference"]["q37_contrib_S"]),
        int(w25a03["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_E_e2_ceil_S"]),
        max(
            int(w25a03["verdict"]["wp_full_head_multiset_tight"]["C2_E_e2_ceil_S"]),
            int(w25a03["verdict"]["wp_full_head_multiset_D0"]["C2_E_e2_ceil_S"]),
        ),
        int(w25a03["verdict"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["exact_delta_vs_W24A04_S"]),
        int(w25a03["verdict"]["wp_full_head_multiset_D0"]["exact_delta_vs_W24A04_S"]),
        "wp_full_head_multiset_D0",
        w25a03["baseline_5M_verified"]["stats"],
        None,
        caveat=w25a03["verdict"]["caveat_tail_multiset"],
    )

    # Wave 26A (q = 41, 43, 47, 53)
    w26a01_bounds = w26a01["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]
    add_replacement(
        "W26A-01", 41, "w26a01_q41_modelb_30m_results.json",
        int(w26a01["w24a04_modelb_q41_reference"]["new_stg_S"]),
        int(w26a01_bounds["dp1_all_sxs_exact_full_diag_sub_I_p"]["C2_e2_ceil_S"]),
        int(w26a01_bounds["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1"]["C2_e2_ceil_S"]),
        int(w26a01["verdict"]["best_30M_I_p_delta_S"]),
        int(w26a01["verdict"]["best_30M_multiset_1d_delta_S"]),
        "dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1",
        w26a01["baseline_5M_modelb_verified"]["stats"],
        None,
    )
    add_replacement(
        "W26A-02", 43, "w26a02_q43_modelb_30m_results.json",
        int(w26a02["references"]["W24A04_q43_ModelB"]["S"]),
        int(w26a02["verdict"]["new_q43_ModelB_Ip_S"]),
        int(w26a02["verdict"]["new_q43_ModelB_wp_S"]),
        int(w26a02["verdict"]["saving_vs_W24A04_q43_Ip_S"]),
        int(w26a02["verdict"]["saving_vs_W24A04_q43_wp_S"]),
        "new_q43_ModelB_wp_S",
        w26a02["baseline_5M_verified"]["stats"],
        w26a02["compatibility_audit"]["w21_5M_bit_for_bit_parity"],
    )
    add_replacement(
        "W26A-03", 47, "w26a03_q47_modelb_30m_results.json",
        int(w26a03["references"]["W24A04_q47_ModelB"]["S"]),
        int(w26a03["verdict"]["new_q47_ModelB_Ip_S"]),
        int(w26a03["verdict"]["new_q47_ModelB_wp_S"]),
        int(w26a03["verdict"]["saving_vs_W24A04_q47_Ip_S"]),
        int(w26a03["verdict"]["saving_vs_W24A04_q47_wp_S"]),
        "new_q47_ModelB_wp_S",
        w26a03["baseline_5M_verified"]["stats"],
        None,
    )
    add_replacement(
        "W26A-04", 53, "w26a04_q53_modelb_30m_results.json",
        int(w26a04["references"]["W24A04_q53_ModelB"]["S"]),
        int(w26a04["verdict"]["new_q53_ModelB_Ip_S"]),
        int(w26a04["verdict"]["new_q53_ModelB_wp_S"]),
        int(w26a04["verdict"]["saving_vs_W24A04_q53_Ip_S"]),
        int(w26a04["verdict"]["saving_vs_W24A04_q53_wp_S"]),
        "new_q53_ModelB_wp_S",
        w26a04["baseline_5M_verified"]["stats"],
        w26a04["compatibility_audit"]["w21a02_5M_bit_for_bit_parity"],
    )

    # Wave 26B (q = 59, 61, 67, 71, 73, 79, 83, 89, 97)
    for q in (59, 61):
        rq = w26b01["results"][str(q)]
        add_replacement(
            "W26B-01", q, "w26b01_q59_61_modelb_30m_results.json",
            int(rq["references"]["W24A04_ModelB"]["S"]),
            int(rq["verdict"]["new_ModelB_Ip_S"]),
            int(rq["verdict"]["new_ModelB_wp_S"]),
            int(rq["verdict"]["delta_Ip_vs_W24A04_S"]),
            int(rq["verdict"]["delta_wp_vs_W24A04_S"]),
            "new_ModelB_wp_S",
            rq["baseline_5M_verified"]["stats"],
            rq["verdict"]["w21a02_5M_bit_exact_parity"],
        )

    for q in (67, 71):
        rq = w26b02["results_by_q"][str(q)]
        add_replacement(
            "W26B-02", q, "w26b02_q67_71_modelb_30m_results.json",
            int(rq["references"]["W24A04_ModelB"]["S"]),
            int(rq["summary_30M"]["Ip_ceil_S"]),
            int(rq["summary_30M"]["wp_diag_plus_off_ceil_S"]),
            int(rq["summary_30M"]["Ip_delta_vs_W24A04_S"]),
            int(rq["summary_30M"]["wp_diag_plus_off_delta_vs_W24A04_S"]),
            "wp_diag_plus_off_ceil_S",
            rq["baseline_5M_verified"]["stats"],
            None,
        )

    for q in (73, 79):
        rq = w26b03["results_by_q"][str(q)]
        add_replacement(
            "W26B-03", q, "w26b03_q73_79_modelb_30m_results.json",
            int(rq["references"]["W24A04_ModelB"]["S"]),
            int(rq["summary"]["Ip_30M_S"]),
            int(rq["summary"]["wp_mb_diag_plus_off_dp1_30M_S"]),
            int(rq["summary"]["Ip_delta_vs_W24A04_S"]),
            int(rq["summary"]["wp_mb_diag_plus_off_dp1_delta_vs_W24A04_S"]),
            "wp_mb_diag_plus_off_dp1_30M_S",
            rq["baseline_5M_verified"]["stats"],
            rq["parity_5M_vs_W21A02"],
            caveat="w_p excess absorbed on e <= 30M; tail e > 30M remains I_p-weighted.",
        )

    for q in (83, 89, 97):
        rq = w26b04["results_by_q"][str(q)]
        add_replacement(
            "W26B-04", q, "w26b04_q83_89_97_modelb_30m_results.json",
            int(rq["summary"]["W24A04_ModelB_S"]),
            int(rq["summary"]["new_ModelB_30M_Ip_S"]),
            int(rq["summary"]["new_ModelB_30M_wp_S"]),
            int(rq["summary"]["delta_Ip_vs_W24A04_S"]),
            int(rq["summary"]["delta_wp_vs_W24A04_S"]),
            "new_ModelB_30M_wp_S_diag_only",
            rq["baseline_5M_verified"]["stats"],
            rq["summary"]["exact_5M_parity_with_W21A02"],
            caveat="diag-only w_p excess; off-diag v_q audit flagged for Wave 27.",
        )

    # 8. In-place replacement check across all 16 Heavy-16 primes (zero double-counting)
    w26_q29_97_ip_map = dict(w24_q29_97_map)
    w26_q29_97_wp_map = dict(w24_q29_97_map)
    replaced_primes = []
    seen_rep = set()
    dup_rep = []
    for rep in replacements:
        q = rep["q"]
        if q in seen_rep:
            dup_rep.append(q)
            failures.append(f"DUPLICATE_REPLACEMENT_PRIME:{q}")
        seen_rep.add(q)
        replaced_primes.append(q)
        w26_q29_97_ip_map[q] = int(rep["new_Ip_S"])
        w26_q29_97_wp_map[q] = int(rep["new_wp_S"])

    heavy16_exact_set = (sorted(replaced_primes) == EXPECTED_HEAVY16 and len(dup_rep) == 0)
    if not heavy16_exact_set:
        failures.append("HEAVY16_SET_MISMATCH")

    # 9. Compute Wave 25 intermediate and Wave 26 final totals from maps and deltas
    other_bands_w24_sum_S = sum(int(b["w24_sum_S"]) for b in bands if b["band"] != "[29, 97]")
    w25_reps = [r for r in replacements if r["wave"].startswith("W25")]
    w26a_reps = [r for r in replacements if r["wave"].startswith("W26A")]
    w26b_reps = [r for r in replacements if r["wave"].startswith("W26B")]

    w25_delta_ip_S = sum(int(r["delta_Ip_S"]) for r in w25_reps)
    w25_delta_wp_S = sum(int(r["delta_wp_S"]) for r in w25_reps)
    w26a_delta_ip_S = sum(int(r["delta_Ip_S"]) for r in w26a_reps)
    w26a_delta_wp_S = sum(int(r["delta_wp_S"]) for r in w26a_reps)
    w26b_delta_ip_S = sum(int(r["delta_Ip_S"]) for r in w26b_reps)
    w26b_delta_wp_S = sum(int(r["delta_wp_S"]) for r in w26b_reps)

    w25_total_ip_S = w24_reconstructed_total_S + w25_delta_ip_S
    w25_total_wp_S = w24_reconstructed_total_S + w25_delta_wp_S
    w25_ok = (w25_total_ip_S == TARGET_W25_IP_TOTAL_S and w25_total_wp_S == TARGET_W25_WP_TOTAL_S)
    if not w25_ok:
        failures.append("W25_INTERMEDIATE_TOTAL_MISMATCH")

    w26_sum_ip_5_15187_S = other_bands_w24_sum_S + sum(w26_q29_97_ip_map.values())
    w26_sum_wp_5_15187_S = other_bands_w24_sum_S + sum(w26_q29_97_wp_map.values())
    w26_total_ip_from_map_S = w26_sum_ip_5_15187_S + suffix_ge_15187_S
    w26_total_wp_from_map_S = w26_sum_wp_5_15187_S + suffix_ge_15187_S

    total_delta_ip_S = sum(int(r["delta_Ip_S"]) for r in replacements)
    total_delta_wp_S = sum(int(r["delta_wp_S"]) for r in replacements)
    w26_total_ip_from_delta_S = w24_reconstructed_total_S + total_delta_ip_S
    w26_total_wp_from_delta_S = w24_reconstructed_total_S + total_delta_wp_S

    w26_ip_ok = (
        w26_total_ip_from_map_S == TARGET_W26_IP_TOTAL_S
        and w26_total_ip_from_delta_S == TARGET_W26_IP_TOTAL_S
    )
    w26_wp_ok = (
        w26_total_wp_from_map_S == TARGET_W26_WP_TOTAL_S
        and w26_total_wp_from_delta_S == TARGET_W26_WP_TOTAL_S
    )
    if not w26_ip_ok:
        failures.append("W26_IP_TARGET_MISMATCH")
    if not w26_wp_ok:
        failures.append("W26_WP_TARGET_MISMATCH")

    # 10. Parity summary across all 16 Heavy-16 primes
    stats_parity_count = sum(1 for r in replacements if r["stats_5m_exact_parity_vs_W21A02"])
    explicit_flag_count = sum(
        1 for r in replacements
        if r["explicit_json_parity_flag"] is True or r["explicit_json_parity_flag"] == "EXACT_BIT_FOR_BIT_MATCH"
    )
    all_stats_parity_ok = (stats_parity_count == 16)

    # 11. AST zero-float self-audit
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
            bc["w26_ip_sum_S"] = str(sum(w26_q29_97_ip_map.values()))
            bc["w26_ip_sum_dec"] = fmt_s(sum(w26_q29_97_ip_map.values()))
            bc["w26_wp_sum_S"] = str(sum(w26_q29_97_wp_map.values()))
            bc["w26_wp_sum_dec"] = fmt_s(sum(w26_q29_97_wp_map.values()))
            bc["replaced_primes"] = sorted(replaced_primes)
        else:
            bc["w26_ip_sum_S"] = b["w24_sum_S"]
            bc["w26_ip_sum_dec"] = b["w24_sum_dec"]
            bc["w26_wp_sum_S"] = b["w24_sum_S"]
            bc["w26_wp_sum_dec"] = b["w24_sum_dec"]
            bc["replaced_primes"] = []
        bands_out.append(bc)

    result = {
        "wave": "27A-02",
        "title": "End-to-End Pure-Integer Replay of Wave 26 Model B Ledger",
        "verdict": overall_verdict,
        "failure_count": len(failures),
        "failures": failures,
        "scale_S": str(SCALE_S),
        "python_optimize_flag": sys.flags.optimize,
        "script_path": script_path,
        "script_sha256": sha256_file(script_path),
        "ast_audit": ast_audit,
        "sha256_verification": {
            "pass": sha24["pass"] and sha25["pass"] and sha26["pass"],
            "wave24_bundle": sha24,
            "wave25_bundle": sha25,
            "wave26_bundle": sha26,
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
        "heavy16_replacements": {
            "pass": heavy16_exact_set and all_stats_parity_ok,
            "expected_primes": EXPECTED_HEAVY16,
            "replaced_primes": sorted(replaced_primes),
            "duplicate_replacements": dup_rep,
            "double_counting_count": len(dup_rep),
            "stats_5m_parity_verified_vs_W21A02_count": stats_parity_count,
            "explicit_json_parity_flag_count": explicit_flag_count,
            "w25a_delta_Ip_S": str(w25_delta_ip_S),
            "w25a_delta_wp_S": str(w25_delta_wp_S),
            "w26a_delta_Ip_S": str(w26a_delta_ip_S),
            "w26a_delta_wp_S": str(w26a_delta_wp_S),
            "w26b_delta_Ip_S": str(w26b_delta_ip_S),
            "w26b_delta_wp_S": str(w26b_delta_wp_S),
            "total_delta_Ip_vs_w24_S": str(total_delta_ip_S),
            "total_delta_Ip_vs_w24_dec": fmt_s(total_delta_ip_S),
            "total_delta_wp_vs_w24_S": str(total_delta_wp_S),
            "total_delta_wp_vs_w24_dec": fmt_s(total_delta_wp_S),
            "items": replacements,
        },
        "ledger_reconstruction": {
            "pass": w24_ok and w25_ok and w26_ip_ok and w26_wp_ok,
            "model_b_plus_w23c02_clean_S": str(model_b_plus_w23c02_S),
            "model_b_plus_w23c02_clean_dec": fmt_s(model_b_plus_w23c02_S),
            "suffix_ge_15187_carried_S": str(suffix_ge_15187_S),
            "suffix_ge_15187_carried_dec": fmt_s(suffix_ge_15187_S),
            "wave24_reconstructed_total_S": str(w24_reconstructed_total_S),
            "wave24_reconstructed_total_dec": fmt_s(w24_reconstructed_total_S),
            "wave24_target_total_S": str(TARGET_W24_TOTAL_S),
            "wave25_Ip_total_S": str(w25_total_ip_S),
            "wave25_Ip_target_total_S": str(TARGET_W25_IP_TOTAL_S),
            "wave25_wp_total_S": str(w25_total_wp_S),
            "wave25_wp_target_total_S": str(TARGET_W25_WP_TOTAL_S),
            "wave26_Ip_reconstructed_total_S": str(w26_total_ip_from_map_S),
            "wave26_Ip_reconstructed_total_dec": fmt_s(w26_total_ip_from_map_S),
            "wave26_Ip_delta_method_total_S": str(w26_total_ip_from_delta_S),
            "wave26_Ip_target_total_S": str(TARGET_W26_IP_TOTAL_S),
            "wave26_Ip_diff_vs_target_S": str(w26_total_ip_from_map_S - TARGET_W26_IP_TOTAL_S),
            "wave26_wp_reconstructed_total_S": str(w26_total_wp_from_map_S),
            "wave26_wp_reconstructed_total_dec": fmt_s(w26_total_wp_from_map_S),
            "wave26_wp_delta_method_total_S": str(w26_total_wp_from_delta_S),
            "wave26_wp_target_total_S": str(TARGET_W26_WP_TOTAL_S),
            "wave26_wp_diff_vs_target_S": str(w26_total_wp_from_map_S - TARGET_W26_WP_TOTAL_S),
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
        "sha26_checked": sha26["total_files_checked"],
        "sha26_pass": sha26["pass"],
        "primes_covered": len(seen),
        "partition_pass": partition_ok,
        "heavy16_replaced": len(replaced_primes),
        "stats_5m_parity_count": stats_parity_count,
        "explicit_json_parity_flag_count": explicit_flag_count,
        "w26_Ip_total_S": str(w26_total_ip_from_map_S),
        "w26_Ip_diff": str(w26_total_ip_from_map_S - TARGET_W26_IP_TOTAL_S),
        "w26_wp_total_S": str(w26_total_wp_from_map_S),
        "w26_wp_diff": str(w26_total_wp_from_map_S - TARGET_W26_WP_TOTAL_S),
        "ast_audit": ast_audit,
        "script_sha256": result["script_sha256"],
        "results_json_sha256": sha256_file(OUT_JSON),
    }, indent=2))
    return 0 if overall_verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
