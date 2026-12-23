#!/usr/bin/env python3
"""
Wave 25B-01: End-to-End Pure-Integer Replay of Wave 24 Model B Ledger.
Scale S = 10^24, strictly zero floats (0 float literals, 0 float(), 0 true-div '/').
Reads directly from the primary Wave 24 JSON files (no hardcoded band totals).
"""

import ast
import hashlib
import json
import os
import sys

BUNDLE_DIR = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle"
OUT_DIR = "/working_dir/c_65321b3a9f1fecfa"
OUT_JSON = os.path.join(OUT_DIR, "w25b01_modelb_e2e_replay_results.json")
SCALE_S = 10 ** 24
TARGET_TOTAL_S = 2602613924459467024566275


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
            step = p
            start = p * p
            while start < hi_exclusive:
                is_prime[start] = False
                start += step
        p += 1
    return [i for i in range(max(2, lo), hi_exclusive) if is_prime[i]]


def load_json(filename: str) -> dict:
    with open(os.path.join(BUNDLE_DIR, filename), "r", encoding="utf-8") as f:
        return json.load(f)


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

    # 1. SHA-256 verification against SHA256SUMS.txt
    sha_path = os.path.join(BUNDLE_DIR, "SHA256SUMS.txt")
    sha_entries = []
    sha_mismatches = []
    with open(sha_path, "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            expected_hash, rel_name = line.split(None, 1)
            rel_name = rel_name.strip()
            full_path = os.path.join(BUNDLE_DIR, rel_name)
            if not os.path.isfile(full_path):
                sha_mismatches.append({"file": rel_name, "error": "MISSING"})
                failures.append(f"SHA256_MISSING:{rel_name}")
                continue
            actual_hash = sha256_file(full_path)
            matched = (actual_hash == expected_hash)
            sha_entries.append({
                "file": rel_name,
                "expected": expected_hash,
                "actual": actual_hash,
                "match": matched,
            })
            if not matched:
                sha_mismatches.append({
                    "file": rel_name,
                    "expected": expected_hash,
                    "actual": actual_hash,
                })
                failures.append(f"SHA256_MISMATCH:{rel_name}")

    sha_ok = (len(sha_entries) > 0 and len(sha_mismatches) == 0)

    # 2. Load primary Wave 24 JSON files
    w24a04 = load_json("w24a04_full_ledger_compatibility_results.json")
    w24a01 = load_json("w24a01_verify_ab_rho_101_250_results.json")
    w24a02 = load_json("w24a02_verify_ab_rho_250_500_results.json")
    w24a03 = load_json("w24a03_verify_ab_rho_500_2000_results.json")
    w24c01 = load_json("w24c01_head_dft_2000_6000_results.json")
    w24c02 = load_json("w24c02_head_dft_6000_15187_results.json")

    # 3. Verify W23C-02 {5, 7} exact rational ceiling (no float)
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

    # 4. Extract row-level prime lists and sums for every band across [5, 15187)
    bands = []

    def add_band(name, source_file, primes, old_sum_S, new_sum_S,
                 summary_old_S, summary_new_S, declared_saving_S, note=""):
        computed_saving_S = new_sum_S - old_sum_S
        old_ok = (old_sum_S == summary_old_S)
        new_ok = (new_sum_S == summary_new_S)
        sav_ok = (computed_saving_S == declared_saving_S)
        if not old_ok:
            failures.append(f"BAND_OLD_SUMMARY_MISMATCH:{name}")
        if not new_ok:
            failures.append(f"BAND_NEW_SUMMARY_MISMATCH:{name}")
        if not sav_ok:
            failures.append(f"BAND_SAVING_MISMATCH:{name}")
        bands.append({
            "band": name,
            "source_file": source_file,
            "n_primes": len(primes),
            "q_min": min(primes) if primes else None,
            "q_max": max(primes) if primes else None,
            "primes": primes,
            "old_sum_S": str(old_sum_S),
            "new_sum_S": str(new_sum_S),
            "new_sum_dec": fmt_s(new_sum_S),
            "saving_S": str(computed_saving_S),
            "saving_dec": fmt_s(computed_saving_S),
            "summary_old_match": old_ok,
            "summary_new_match": new_ok,
            "declared_saving_match": sav_ok,
            "note": note,
        })

    # Band 0: {5, 7} head LP W23C-02 ON
    add_band(
        "{5, 7}",
        "w24a04_full_ledger_compatibility_results.json (W23C-02 ON)",
        [5, 7],
        q57_ceil_recomputed_S,
        q57_ceil_recomputed_S,
        q57_ceil_recorded_S,
        q57_ceil_recorded_S,
        0,
        note="Verified exact rational ceiling: ceil(num * 10^24 / den) == w23c02_q57_on_ceil_S.",
    )

    # Band 1: [11, 23] W24A-04 (W21A-01)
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

    # Band 2: [29, 97] W24A-04 (W21A-02 + M_1 exact (A,B)-rho)
    r_29_97 = w24a04["audit_q11_97_exact_ab_rho"]["rows_q29_97"]
    s_29_97 = w24a04["audit_q11_97_exact_ab_rho"]["q29_97_summary"]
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

    # Band 3: [101, 250] W24A-01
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

    # Band 4: (250, 500] W24A-02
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

    # Band 5: (500, 1000] W24A-03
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

    # Band 6: (1000, 2000] W24A-03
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

    # Band 7: (2000, 6000] W24C-01 (note JSON stores positive add_saving_vs_w23_stg_S)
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

    # Band 8: (6000, 15187) W24C-02 (note JSON stores positive add_saving_vs_w23b04_stg_S)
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
    partition_ok = (len(missing) == 0 and len(extra) == 0 and len(overlaps) == 0 and len(out_of_range) == 0)
    if not partition_ok:
        failures.append("PRIME_PARTITION_FAILED")

    # 6. Exact ledger reconstruction
    sum_old_5_15187_S = sum(int(b["old_sum_S"]) for b in bands)
    sum_new_5_15187_S = sum(int(b["new_sum_S"]) for b in bands)
    total_wave24_saving_S = sum(int(b["saving_S"]) for b in bands)

    model_b_plus_w23c02_S = int(w23c02_block["model_b_plus_w23c02_S"])
    # Suffix >= 15187 carried unchanged from W23C-02 + Model B baseline
    suffix_ge_15187_S = model_b_plus_w23c02_S - sum_old_5_15187_S
    reconstructed_total_S = sum_new_5_15187_S + suffix_ge_15187_S
    delta_method_total_S = model_b_plus_w23c02_S + total_wave24_saving_S

    # Also cross-check intermediate milestones in W24A-04
    w24a04_clean_after_S = int(ndc["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]["S"])
    track_a_sav_S = sum(int(b["saving_S"]) for b in bands[:7])
    track_c_sav_S = sum(int(b["saving_S"]) for b in bands[7:])

    target_match = (
        reconstructed_total_S == TARGET_TOTAL_S
        and delta_method_total_S == TARGET_TOTAL_S
        and (model_b_plus_w23c02_S + int(bands[1]["saving_S"]) + int(bands[2]["saving_S"]) == w24a04_clean_after_S)
    )
    if not target_match:
        failures.append("TARGET_TOTAL_MISMATCH")

    # 7. Zero cross-model double-counting check (W23A-01 Model A delta strictly excluded)
    w23a01_block = ndc["w23a01_q29_stacked_on_model_b"]
    w23a01_verdict = w23a01_block["verdict"]
    w23a01_delta_S = int(w23a01_block["w23a01_saving_vs_w20a02_S"])
    unsound_stacked_S = int(w23a01_block["readme_wave23_stacked_S_UNSOUND"])
    clean_excludes_w23a01 = (
        w23a01_verdict == "FAIL_CROSS_MODEL_DOUBLE_COUNTING"
        and bool(ndc["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]["excludes_unsound_w23a01_model_a_delta"])
        and (model_b_plus_w23c02_S + w23a01_delta_S == unsound_stacked_S)
        and (reconstructed_total_S != TARGET_TOTAL_S + w23a01_delta_S)
    )
    if not clean_excludes_w23a01:
        failures.append("CROSS_MODEL_DOUBLE_COUNT_CHECK_FAILED")

    # 8. AST zero-float self-audit
    ast_audit = check_ast_zero_floats(os.path.abspath(__file__))
    if not ast_audit["pass"]:
        failures.append("AST_ZERO_FLOAT_AUDIT_FAILED")

    overall_verdict = "PASS" if len(failures) == 0 else "FAIL"

    # Strip huge per-prime arrays from JSON summary while keeping complete band metadata
    bands_out = []
    for b in bands:
        bc = dict(b)
        bc.pop("primes", None)
        bands_out.append(bc)

    results = {
        "wave": "25B-01",
        "title": "End-to-End Pure-Integer Replay of Wave 24 Model B Ledger",
        "verdict": overall_verdict,
        "failure_count": len(failures),
        "failures": failures,
        "scale_S": str(SCALE_S),
        "python_optimize_flag": sys.flags.optimize,
        "bundle_dir": BUNDLE_DIR,
        "ast_audit": ast_audit,
        "sha256_verification": {
            "pass": sha_ok,
            "total_files_checked": len(sha_entries),
            "mismatch_count": len(sha_mismatches),
            "mismatches": sha_mismatches,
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
        "ledger_reconstruction": {
            "pass": target_match,
            "model_b_plus_w23c02_clean_S": str(model_b_plus_w23c02_S),
            "model_b_plus_w23c02_clean_dec": fmt_s(model_b_plus_w23c02_S),
            "sum_old_5_15187_S": str(sum_old_5_15187_S),
            "sum_old_5_15187_dec": fmt_s(sum_old_5_15187_S),
            "sum_new_5_15187_S": str(sum_new_5_15187_S),
            "sum_new_5_15187_dec": fmt_s(sum_new_5_15187_S),
            "suffix_ge_15187_carried_S": str(suffix_ge_15187_S),
            "suffix_ge_15187_carried_dec": fmt_s(suffix_ge_15187_S),
            "track_a_saving_S": str(track_a_sav_S),
            "track_a_saving_dec": fmt_s(track_a_sav_S),
            "track_c_saving_S": str(track_c_sav_S),
            "track_c_saving_dec": fmt_s(track_c_sav_S),
            "total_wave24_saving_S": str(total_wave24_saving_S),
            "total_wave24_saving_dec": fmt_s(total_wave24_saving_S),
            "reconstructed_total_S": str(reconstructed_total_S),
            "reconstructed_total_dec": fmt_s(reconstructed_total_S),
            "delta_method_total_S": str(delta_method_total_S),
            "target_total_S": str(TARGET_TOTAL_S),
            "target_total_dec": fmt_s(TARGET_TOTAL_S),
            "diff_vs_target_S": str(reconstructed_total_S - TARGET_TOTAL_S),
            "w24a04_clean_after_S": str(w24a04_clean_after_S),
            "w24a04_clean_after_dec": fmt_s(w24a04_clean_after_S),
            "model_b_after_track_a_S": str(model_b_plus_w23c02_S + track_a_sav_S),
            "model_b_after_track_a_dec": fmt_s(model_b_plus_w23c02_S + track_a_sav_S),
        },
        "cross_model_double_count_audit": {
            "pass": clean_excludes_w23a01,
            "w23a01_verdict_in_w24a04": w23a01_verdict,
            "excluded_w23a01_model_a_delta_S": str(w23a01_delta_S),
            "excluded_w23a01_model_a_delta_dec": fmt_s(w23a01_delta_S),
            "unsound_wave23_stacked_S": str(unsound_stacked_S),
            "unsound_wave23_stacked_dec": fmt_s(unsound_stacked_S),
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"VERDICT: {overall_verdict} (failures={len(failures)})")
    print(f"AST zero-float audit: {ast_audit}")
    print(f"SHA-256 verified: {len(sha_entries)} files, mismatches={len(sha_mismatches)}")
    print(f"Prime partition [5, 15187): {len(seen)}/{len(expected_primes)} primes, missing={len(missing)}, overlaps={len(overlaps)}")
    print(f"Sum [5, 15187) new_S     = {sum_new_5_15187_S} ({fmt_s(sum_new_5_15187_S)})")
    print(f"Suffix >= 15187 carried  = {suffix_ge_15187_S} ({fmt_s(suffix_ge_15187_S)})")
    print(f"Reconstructed total_S    = {reconstructed_total_S} ({fmt_s(reconstructed_total_S)})")
    print(f"Target total_S           = {TARGET_TOTAL_S} ({fmt_s(TARGET_TOTAL_S)})")
    print(f"Diff vs target_S         = {reconstructed_total_S - TARGET_TOTAL_S}")
    print(f"W23A-01 excluded delta_S = {w23a01_delta_S} ({fmt_s(w23a01_delta_S)})")
    print(f"Saved JSON: {OUT_JSON}")
    return 0 if overall_verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
