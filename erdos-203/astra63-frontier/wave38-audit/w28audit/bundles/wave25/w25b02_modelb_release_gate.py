#!/usr/bin/env python3
"""Wave 25B-02: Hardened Release Gate & Negative-Mutation Adversarial Suite
for Wave 24 Model B (2.602614, S = 2602613924459467024566275 / 10^24).

Guarantees:
- 0 floats anywhere in arithmetic or serialized JSON output.
- 0 bare asserts (uses explicit GateRejection exceptions; python3 -O clean).
- Full SHA-256 verification against Wave 24 SHA256SUMS.txt.
- 24 in-memory negative-mutation adversarial tests (all must be REJECTED).
"""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

BUNDLE_DIR = Path(
    "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle"
)
OUT_JSON = Path("/working_dir/c_b5e15970511007d1/w25b02_modelb_release_gate_results.json")

S = 10 ** 24
DELTA_NUM = 3
DELTA_DEN = 20
D_PRIOR_STR = "20/17"
MAX_RHO_STR = "756/383"
CHARGE_DEN_NUM = 51
CHARGE_DEN_DEN = 100

EXPECTED_CLEAN_AFTER_W23C02_S = 2651420639209236067840610
EXPECTED_M1_RHO_SAVING_11_97_S = -14921330572283509768684
EXPECTED_AFTER_TRACK_A_S = 2607818624383351275144050
EXPECTED_FINAL_MODEL_B_S = 2602613924459467024566275
EXPECTED_W23A01_MINUS_W20A02_S = -556906118993590173248
RELEASE_B0B_S = 2839098056212535176474457

PURE_CUBE_FORBIDDEN_KEYS = {
    "cube_225k_p37",
    "cube_lb",
    "pure_lb",
    "pure_ip_le_2",
    "pure_ip_le_3",
    "path_i_lb",
    "path_g_lb",
}

MODEL_B_JSON_FILES = {
    "a4": "w24a04_full_ledger_compatibility_results.json",
    "a1": "w24a01_verify_ab_rho_101_250_results.json",
    "a2": "w24a02_verify_ab_rho_250_500_results.json",
    "a3": "w24a03_verify_ab_rho_500_2000_results.json",
    "c1": "w24c01_head_dft_2000_6000_results.json",
    "c2": "w24c02_head_dft_6000_15187_results.json",
    "c3": "w24c03_head_dft_identity_audit_results.json",
}


class GateRejection(Exception):
    def __init__(self, code, message):
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.message = message


def require(cond, code, message):
    if not cond:
        raise GateRejection(code, message)


def cdiv(a, b):
    return (a + b - 1) // b if a >= 0 else -((-a) // b)


def is_prime(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def primes_in_range(lo_inc, hi_exc):
    return [n for n in range(lo_inc, hi_exc) if is_prime(n)]


def parse_no_float_json(raw_bytes, label):
    def reject_float(s):
        raise GateRejection("FLOAT_CONTAMINATION", f"{label}: float literal {s!r} in JSON")

    def reject_const(s):
        raise GateRejection("FLOAT_CONTAMINATION", f"{label}: non-finite constant {s!r} in JSON")

    try:
        return json.loads(
            raw_bytes.decode("utf-8"),
            parse_float=reject_float,
            parse_constant=reject_const,
        )
    except GateRejection:
        raise
    except Exception as exc:
        raise GateRejection("JSON_PARSE_ERROR", f"{label}: {exc}")


def scan_no_floats(obj, path):
    if isinstance(obj, float):
        raise GateRejection("FLOAT_CONTAMINATION", f"{path}: Python float detected ({obj!r})")
    if isinstance(obj, dict):
        for k, v in obj.items():
            scan_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            scan_no_floats(v, f"{path}[{i}]")


def scan_no_pure_cube_mix(obj, path):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in PURE_CUBE_FORBIDDEN_KEYS:
                raise GateRejection(
                    "PURE_CUBE_MIX",
                    f"{path}.{k}: forbidden Pure/Cube record key injected into Model B",
                )
            scan_no_pure_cube_mix(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            scan_no_pure_cube_mix(v, f"{path}[{i}]")


def fmt_dec_S(val, scale=S, places=12):
    neg = val < 0
    v = -val if neg else val
    whole = v // scale
    rem = v % scale
    pow10 = 10 ** places
    frac_scaled = (rem * pow10 + scale // 2) // scale
    if frac_scaled >= pow10:
        whole += 1
        frac_scaled -= pow10
    s = f"{whole}.{frac_scaled:0{places}d}"
    return f"-{s}" if neg else s


def load_bundle_state():
    sha_lines = (BUNDLE_DIR / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    expected_sha = {}
    for line in sha_lines:
        line = line.strip()
        if not line:
            continue
        digest, fname = line.split(None, 1)
        expected_sha[fname] = digest

    raw_files = {}
    for fname in expected_sha:
        raw_files[fname] = (BUNDLE_DIR / fname).read_bytes()

    parsed = {}
    for key, fname in MODEL_B_JSON_FILES.items():
        parsed[key] = parse_no_float_json(raw_files[fname], fname)

    return {
        "expected_sha": expected_sha,
        "raw_files": raw_files,
        "json": parsed,
    }


def verify_prime_band(rows, expected_primes, band_name, q_key="q"):
    qs = [int(r[q_key]) for r in rows]
    require(len(qs) == len(set(qs)), "PRIME_DUPLICATION", f"{band_name}: duplicate prime(s) detected")
    q_set = set(qs)
    exp_set = set(expected_primes)
    missing = sorted(exp_set - q_set)
    extra = sorted(q_set - exp_set)
    require(not missing, "PRIME_OMISSION", f"{band_name}: missing prime(s) {missing[:5]}")
    require(not extra, "PRIME_EXTRA", f"{band_name}: unexpected prime/composite(s) {extra[:5]}")
    return q_set


def verify_modelb_release_gate(state):
    """Comprehensive pure-integer release gate for Wave 24 Model B."""
    expected_sha = state["expected_sha"]
    raw_files = state["raw_files"]
    docs = state["json"]

    # 1. SHA-256 integrity across entire Wave 24 bundle
    require(len(expected_sha) >= 23, "SHA256_MISSING", f"Expected >=23 SHA256 entries, got {len(expected_sha)}")
    for fname, exp_digest in expected_sha.items():
        require(fname in raw_files, "SHA256_FILE_MISSING", f"Missing file bytes for {fname}")
        got_digest = hashlib.sha256(raw_files[fname]).hexdigest()
        require(
            got_digest == exp_digest,
            "SHA256_TAMPER",
            f"SHA-256 mismatch on {fname}: expected {exp_digest[:12]}..., got {got_digest[:12]}...",
        )

    # 2. Float-free audit across all Model B JSON payloads
    for key, obj in docs.items():
        scan_no_floats(obj, key)

    a4 = docs["a4"]
    a1 = docs["a1"]
    a2 = docs["a2"]
    a3 = docs["a3"]
    c1 = docs["c1"]
    c2 = docs["c2"]
    c3 = docs["c3"]

    # 3. Scale factor S & global constant consistency
    require(int(a4["scale_S"]) == S, "SCALE_MISMATCH", f"a4 scale_S={a4['scale_S']} != {S}")
    require(int(a3["constants"]["S"]) == S, "SCALE_MISMATCH", f"a3 S={a3['constants']['S']} != {S}")
    require(int(c1["constants"]["S"]) == S, "SCALE_MISMATCH", f"c1 S={c1['constants']['S']} != {S}")
    require(int(c2["constants"]["S"]) == S, "SCALE_MISMATCH", f"c2 S={c2['constants']['S']} != {S}")

    require(a4["constants"]["delta"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "a4 delta mismatch")
    require(a4["constants"]["D_PRIOR"] == D_PRIOR_STR, "CONST_MISMATCH", "a4 D_PRIOR mismatch")
    require(a4["constants"]["MAX_RHO"] == MAX_RHO_STR, "CONST_MISMATCH", "a4 MAX_RHO mismatch")
    require(a4["constants"]["CHARGE_DEN"] == f"{CHARGE_DEN_NUM}/{CHARGE_DEN_DEN}", "CONST_MISMATCH", "a4 CHARGE_DEN mismatch")

    require(a3["constants"]["DELTA"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "a3 DELTA mismatch")
    require(c1["constants"]["DELTA"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "c1 DELTA mismatch")
    require(c2["constants"]["DELTA"] == f"{DELTA_NUM}/{DELTA_DEN}", "CONST_MISMATCH", "c2 DELTA mismatch")
    require(c1["constants"]["CHARGE_DEN"] == f"{CHARGE_DEN_NUM}/{CHARGE_DEN_DEN}", "CONST_MISMATCH", "c1 CHARGE_DEN mismatch")
    require(c2["constants"]["CHARGE_DEN"] == f"{CHARGE_DEN_NUM}/{CHARGE_DEN_DEN}", "CONST_MISMATCH", "c2 CHARGE_DEN mismatch")

    # 4. Pure vs Cube separation check
    require(a1.get("pure_cube_separate") is True, "PURE_CUBE_MIX", "a1 pure_cube_separate != True")
    for key, obj in docs.items():
        scan_no_pure_cube_mix(obj, key)

    # 5. Cross-model double-counting audit (W23A-01 - W20A-02 MUST NOT be stacked on Model B)
    ndc = a4["non_double_counting_audit"]
    w23a = ndc["w23a01_q29_stacked_on_model_b"]
    require(
        w23a["verdict"] == "FAIL_CROSS_MODEL_DOUBLE_COUNTING",
        "CROSS_MODEL_DOUBLE_COUNT",
        f"Unexpected w23a01 verdict: {w23a['verdict']}",
    )
    clean_blk = ndc["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]
    require(
        clean_blk["zero_double_counting_verified"] is True,
        "CROSS_MODEL_DOUBLE_COUNT",
        "zero_double_counting_verified is not True",
    )
    require(
        clean_blk["excludes_unsound_w23a01_model_a_delta"] is True,
        "CROSS_MODEL_DOUBLE_COUNT",
        "excludes_unsound_w23a01_model_a_delta is not True",
    )
    w23c = ndc["w23c02_plus_model_b"]
    require(
        w23c["verdict"] == "PASS_ZERO_DOUBLE_COUNTING",
        "CROSS_MODEL_DOUBLE_COUNT",
        f"Unexpected w23c02 verdict: {w23c['verdict']}",
    )
    w23c_sav = int(w23c["w23c02_q57_on_ceil_S"]) - int(w23c["w22a01_q57_S"])
    require(
        w23c_sav == int(w23c["w23c02_saving_vs_w22a01_S"]),
        "ARITH_MISMATCH",
        "w23c02 saving mismatch",
    )
    mb_plus_w23c = int(w23c["model_b_after_track_b_S"]) + w23c_sav
    require(
        mb_plus_w23c == int(w23c["model_b_plus_w23c02_S"]) == EXPECTED_CLEAN_AFTER_W23C02_S,
        "ARITH_MISMATCH",
        "Model B + W23C-02 baseline mismatch",
    )

    # 6. Prime coverage, disjointness & boundary verification ([11, 15187))
    bands = [
        ("a4_q11_23", a4["audit_q11_97_exact_ab_rho"]["rows_q11_23"], primes_in_range(11, 24)),
        ("a4_q29_97", a4["audit_q11_97_exact_ab_rho"]["rows_q29_97"], primes_in_range(29, 98)),
        ("a1_101_250", a1["rows"], primes_in_range(101, 251)),
        ("a2_251_500", a2["rows"], primes_in_range(251, 501)),
        ("a3_501_1000", a3["rows_500_1000"], primes_in_range(501, 1001)),
        ("a3_1001_2000", a3["rows_1000_2000"], primes_in_range(1001, 2001)),
        ("c1_2001_6000", c1["rows_2000_6000"], primes_in_range(2001, 6001)),
        ("c2_6001_15187", c2["rows_6000_15187"], primes_in_range(6001, 15187)),
    ]
    union_qs = set()
    for name, rows, exp_ps in bands:
        qs = verify_prime_band(rows, exp_ps, name)
        overlap = union_qs & qs
        require(not overlap, "PRIME_OVERLAP", f"Band {name} overlaps prior primes: {sorted(overlap)[:5]}")
        union_qs |= qs

    exp_all = set(primes_in_range(11, 15187))
    require(union_qs == exp_all, "PRIME_COVERAGE_GAP", f"Union size {len(union_qs)} != {len(exp_all)}")
    require(15187 not in union_qs, "COMPOSITE_BOUNDARY", "15187 is composite (exclusive bound) and must not appear")

    # 7. W24A-04 M_1 exact (A,B)-rho audit (incl. q=31, 53, 83 active)
    a4_aud = a4["audit_q11_97_exact_ab_rho"]
    q11_old = sum(int(r["old_stg_S"]) for r in a4_aud["rows_q11_23"])
    q11_new = sum(int(r["new_stg_S"]) for r in a4_aud["rows_q11_23"])
    require(q11_old == int(a4_aud["q11_23_summary"]["old_sum_S"]), "A4_SUM_MISMATCH", "q11_23 old sum mismatch")
    require(q11_new == int(a4_aud["q11_23_summary"]["new_sum_S"]), "A4_SUM_MISMATCH", "q11_23 new sum mismatch")
    require(q11_new - q11_old == int(a4_aud["q11_23_summary"]["saving_S"]), "A4_SUM_MISMATCH", "q11_23 saving mismatch")

    q29_old = 0
    q29_new = 0
    q29_by_q = {}
    for r in a4_aud["rows_q29_97"]:
        q = int(r["q"])
        os_ = int(r["old_stg_S"])
        ns_ = int(r["new_stg_S"])
        sv_ = int(r["saving_S"])
        require(ns_ - os_ == sv_, "A4_ROW_MISMATCH", f"q={q}: saving_S != new - old")
        require(ns_ <= os_, "A4_MONOTONICITY", f"q={q}: new_stg_S > old_stg_S")
        q29_old += os_
        q29_new += ns_
        q29_by_q[q] = r

    for must_active_q in (31, 53, 83):
        r = q29_by_q[must_active_q]
        require(
            r["new_mode"] == "SCARF_RATIONAL_ACTIVE" and int(r["saving_S"]) < 0,
            "M1_RHO_REVERTED",
            f"q={must_active_q} reverted or lost M1 exact (A,B)-rho saving (mode={r['new_mode']}, saving={r['saving_S']})",
        )

    sav_q29_97 = q29_new - q29_old
    require(q29_old == int(a4_aud["q29_97_summary"]["old_sum_S"]), "A4_SUM_MISMATCH", "q29_97 old sum mismatch")
    require(q29_new == int(a4_aud["q29_97_summary"]["new_sum_S"]), "A4_SUM_MISMATCH", "q29_97 new sum mismatch")
    require(sav_q29_97 == int(a4_aud["q29_97_summary"]["saving_S"]), "A4_SUM_MISMATCH", "q29_97 saving mismatch")

    tot_m1_sav = (q11_new - q11_old) + sav_q29_97
    require(
        tot_m1_sav == int(a4_aud["total_m1_exact_ab_rho_saving_11_97_S"]),
        "M1_RHO_DROPPED",
        "total_m1_exact_ab_rho_saving_11_97_S mismatch",
    )
    require(
        tot_m1_sav == EXPECTED_M1_RHO_SAVING_11_97_S,
        "M1_RHO_DROPPED",
        f"total M1 exact (A,B)-rho saving {tot_m1_sav} != expected {EXPECTED_M1_RHO_SAVING_11_97_S}",
    )
    require(
        mb_plus_w23c + tot_m1_sav == int(clean_blk["S"]),
        "CROSS_MODEL_DOUBLE_COUNT",
        f"clean_blk.S ({clean_blk['S']}) != mb_plus_w23c + tot_m1_sav ({mb_plus_w23c + tot_m1_sav})",
    )

    # 8. W24A-01 / W24A-02 / W24A-03 sums & monotonicity
    a1_maxrho = sum(int(r["stg_maxrho_hi_S"]) for r in a1["rows"])
    a1_ab = sum(int(r["stg_exact_ab_hi_S"]) for r in a1["rows"])
    for r in a1["rows"]:
        require(int(r["stg_exact_ab_hi_S"]) <= int(r["stg_maxrho_hi_S"]), "A1_MONOTONICITY", f"q={r['q']} regression")
    require(a1_maxrho == int(a1["summary"]["maxrho_hi_S"]), "A1_SUM_MISMATCH", "a1 maxrho sum mismatch")
    require(a1_ab == int(a1["summary"]["exact_ab_hi_S"]), "A1_SUM_MISMATCH", "a1 exact_ab sum mismatch")
    sav_a1 = a1_ab - a1_maxrho
    require(sav_a1 == int(a1["summary"]["delta_exact_ab_minus_maxrho_S"]), "A1_SUM_MISMATCH", "a1 saving mismatch")

    a2_maxrho = sum(int(r["stg_maxrho_hi_S"]) for r in a2["rows"])
    a2_ab = sum(int(r["stg_exact_ab_hi_S"]) for r in a2["rows"])
    for r in a2["rows"]:
        require(int(r["stg_exact_ab_hi_S"]) <= int(r["stg_maxrho_hi_S"]), "A2_MONOTONICITY", f"q={r['q']} regression")
    require(a2_maxrho == int(a2["summary"]["exact_modelb_maxrho_hi_S"]), "A2_SUM_MISMATCH", "a2 maxrho sum mismatch")
    require(a2_ab == int(a2["summary"]["exact_modelb_exact_ab_hi_S"]), "A2_SUM_MISMATCH", "a2 exact_ab sum mismatch")
    sav_a2 = a2_ab - a2_maxrho
    require(sav_a2 == int(a2["summary"]["diff_exact_ab_vs_maxrho_S"]), "A2_SUM_MISMATCH", "a2 saving mismatch")

    a3_500_sav = sum(int(r["saving_ab_vs_maxrho_S"]) for r in a3["rows_500_1000"])
    a3_1000_sav = sum(int(r["saving_ab_vs_maxrho_S"]) for r in a3["rows_1000_2000"])
    require(a3_500_sav == int(a3["summary_500_1000"]["saving_ab_vs_maxrho_S"]), "A3_SUM_MISMATCH", "a3 500..1000 mismatch")
    require(a3_1000_sav == int(a3["summary_1000_2000"]["saving_ab_vs_maxrho_S"]), "A3_SUM_MISMATCH", "a3 1000..2000 mismatch")

    after_track_a = mb_plus_w23c + tot_m1_sav + sav_a1 + sav_a2 + a3_500_sav + a3_1000_sav
    require(after_track_a == EXPECTED_AFTER_TRACK_A_S, "TRACK_A_TOTAL_MISMATCH", f"after_track_a={after_track_a}")

    # 9. W24C-01 (2000, 6000]: exact sign, upper bound C_rho^{(35)}_hi, directed rounding
    c1_add_sav_sum = 0
    for r in c1["rows_2000_6000"]:
        q = int(r["q"])
        H = int(r["dft_H_lo_S"])
        C35_hi = int(r["corr_35_sym_hi_S"])
        Call_hi = int(r["corr_all_sym_hi_S"])
        aff = int(r["aff_save_lo_S"])
        require(0 <= C35_hi <= Call_hi, "INTERVAL_INVALID", f"c1 q={q}: invalid C_rho^(35) bound {C35_hi} vs {Call_hi}")
        net_exp = max(0, H - C35_hi - aff)
        require(net_exp == int(r["net_35_lo_S"]), "SIGN_OR_BOUND_ERROR", f"c1 q={q}: net_35_lo_S mismatch")
        save_pre_exp = (net_exp * DELTA_NUM) // DELTA_DEN
        require(save_pre_exp == int(r["save_pre_lo_S"]), "SIGN_OR_BOUND_ERROR", f"c1 q={q}: save_pre_lo_S mismatch")
        q_new_exp = int(r["w19a04_q_final_hi_S"]) - save_pre_exp
        require(q_new_exp == int(r["modelb_q_final_hi_S"]), "SIGN_OR_BOUND_ERROR", f"c1 q={q}: modelb_q_final_hi_S mismatch")
        stg_new_exp = cdiv(q_new_exp * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
        require(stg_new_exp == int(r["modelb_stg_fin_hi_S"]), "CHARGE_MISMATCH", f"c1 q={q}: modelb_stg_fin_hi_S mismatch")
        add_sav = int(r["w23_modelb_stg_fin_hi_S"]) - stg_new_exp
        require(add_sav == int(r["add_save_stg_vs_w23_S"]), "C1_ROW_MISMATCH", f"c1 q={q}: add_save_stg_vs_w23_S mismatch")
        c1_add_sav_sum += add_sav

    require(
        c1_add_sav_sum == int(c1["combined_2000_15187_with_w23_tail"]["add_saving_vs_w23_stg_S"]),
        "C1_SUM_MISMATCH",
        "c1 add_saving_vs_w23_stg_S mismatch",
    )

    # 10. W24C-02 (6000, 15187): interval order (lo <= hi), exact sign, upper bound C_rho^{(35)}_hi
    c2_add_sav_sum = 0
    for r in c2["rows_6000_15187"]:
        q = int(r["q"])
        H = int(r["dft_H_lo_S"])
        Cr_lo = int(r["C_rho_lo_S"])
        Cr_hi = int(r["C_rho_hi_S"])
        C35_lo = int(r["C_rho_35_lo_S"])
        C35_hi = int(r["C_rho_35_hi_S"])
        aff = int(r["aff_save_lo_S"])
        require(0 <= Cr_lo <= Cr_hi, "INTERVAL_INVERSION", f"c2 q={q}: C_rho_lo ({Cr_lo}) > C_rho_hi ({Cr_hi})")
        require(0 <= C35_lo <= C35_hi, "INTERVAL_INVERSION", f"c2 q={q}: C_rho_35_lo ({C35_lo}) > C_rho_35_hi ({C35_hi})")
        require(C35_hi <= Cr_hi, "INTERVAL_INVALID", f"c2 q={q}: C_rho_35_hi ({C35_hi}) > C_rho_hi ({Cr_hi})")
        net_exp = max(0, H - C35_hi - aff)
        require(net_exp == int(r["net_35_lo_new_S"]), "SIGN_OR_BOUND_ERROR", f"c2 q={q}: net_35_lo_new_S mismatch")
        save_pre_exp = (net_exp * DELTA_NUM) // DELTA_DEN
        require(save_pre_exp == int(r["save_pre_lo_new_S"]), "SIGN_OR_BOUND_ERROR", f"c2 q={q}: save_pre_lo_new_S mismatch")
        q_new_exp = int(r["w19a04_q_final_hi_S"]) - save_pre_exp
        require(q_new_exp == int(r["w24c02_q_final_hi_S"]), "SIGN_OR_BOUND_ERROR", f"c2 q={q}: w24c02_q_final_hi_S mismatch")
        stg_new_exp = cdiv(q_new_exp * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
        require(stg_new_exp == int(r["w24c02_stg_fin_hi_S"]), "CHARGE_MISMATCH", f"c2 q={q}: w24c02_stg_fin_hi_S mismatch")
        add_sav = int(r["w23b04_stg_fin_hi_S"]) - stg_new_exp
        require(add_sav == int(r["add_stg_save_vs_w23b04_S"]), "C2_ROW_MISMATCH", f"c2 q={q}: add_stg_save_vs_w23b04_S mismatch")
        c2_add_sav_sum += add_sav

    require(
        c2_add_sav_sum == int(c2["combined_2000_15187"]["add_saving_vs_w23b04_stg_S"]),
        "C2_SUM_MISMATCH",
        "c2 add_saving_vs_w23b04_stg_S mismatch",
    )

    # 11. W24C-03 soundness proof verification
    require(c3["zero_floats"] is True and c3["zero_bare_asserts"] is True, "C3_SOUNDNESS", "c3 flags failed")
    require(c3["local_factor_identity_test"]["status"] == "PASS", "C3_SOUNDNESS", "c3 local factor test failed")
    require(c3["boundary_and_random_tests"]["status"] == "PASS", "C3_SOUNDNESS", "c3 boundary/random test failed")
    require(
        c3["w23b04_and_aff35_audit"]["all_1469_rows_exact_arithmetic_verified"] is True,
        "C3_SOUNDNESS",
        "c3 1469-row check failed",
    )

    # 12. Final waterfall reconciliation
    final_S = after_track_a - c1_add_sav_sum - c2_add_sav_sum
    require(final_S == EXPECTED_FINAL_MODEL_B_S, "FINAL_TOTAL_MISMATCH", f"final_S={final_S} != {EXPECTED_FINAL_MODEL_B_S}")
    require(final_S < RELEASE_B0B_S, "RELEASE_COMPARISON", "Model B final must be strictly below RELEASE B0b")

    return {
        "verdict": "PASS",
        "sha256_files_verified": len(expected_sha),
        "total_primes_verified": len(union_qs),
        "clean_after_w23c02_S": str(mb_plus_w23c),
        "m1_rho_saving_11_97_S": str(tot_m1_sav),
        "after_track_a_S": str(after_track_a),
        "c1_add_saving_S": str(-c1_add_sav_sum),
        "c2_add_saving_S": str(-c2_add_sav_sum),
        "final_model_b_S": str(final_S),
        "final_model_b_dec6_ceil": f"{cdiv(final_S, 10 ** 18) // 10 ** 6}.{cdiv(final_S, 10 ** 18) % 10 ** 6:06d}",
        "final_model_b_dec12": fmt_dec_S(final_S, places=12),
    }


def _recompute_c2_row_with_net(r, net_val):
    save_pre = (net_val * DELTA_NUM) // DELTA_DEN
    q_new = int(r["w19a04_q_final_hi_S"]) - save_pre
    stg_new = cdiv(q_new * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
    r["net_35_lo_new_S"] = str(net_val)
    r["save_pre_lo_new_S"] = str(save_pre)
    r["w24c02_q_final_hi_S"] = str(q_new)
    r["w24c02_stg_fin_hi_S"] = str(stg_new)
    r["add_stg_save_vs_w23b04_S"] = str(int(r["w23b04_stg_fin_hi_S"]) - stg_new)


def _recompute_c1_row_with_net(r, net_val):
    save_pre = (net_val * DELTA_NUM) // DELTA_DEN
    q_new = int(r["w19a04_q_final_hi_S"]) - save_pre
    stg_new = cdiv(q_new * CHARGE_DEN_DEN, CHARGE_DEN_NUM)
    r["net_35_lo_S"] = str(net_val)
    r["save_pre_lo_S"] = str(save_pre)
    r["modelb_q_final_hi_S"] = str(q_new)
    r["modelb_stg_fin_hi_S"] = str(stg_new)
    r["add_save_stg_vs_w23_S"] = str(int(r["w23_modelb_stg_fin_hi_S"]) - stg_new)


def build_mutations():
    def mut01_inject_w23a01_delta(st):
        blk = st["json"]["a4"]["non_double_counting_audit"]["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]
        blk["S"] = str(int(blk["S"]) + EXPECTED_W23A01_MINUS_W20A02_S)

    def mut02_excludes_flag_false(st):
        blk = st["json"]["a4"]["non_double_counting_audit"]["clean_model_b_total_after_w23c02_and_m1_rho_11_97"]
        blk["excludes_unsound_w23a01_model_a_delta"] = False

    def mut03_w23a01_verdict_pass(st):
        st["json"]["a4"]["non_double_counting_audit"]["w23a01_q29_stacked_on_model_b"]["verdict"] = "PASS"

    def mut04_c2_sign_flip(st):
        c2 = st["json"]["c2"]
        r = c2["rows_6000_15187"][0]
        net_bad = int(r["dft_H_lo_S"]) + int(r["C_rho_35_hi_S"]) - int(r["aff_save_lo_S"])
        _recompute_c2_row_with_net(r, net_bad)
        c2["combined_2000_15187"]["add_saving_vs_w23b04_stg_S"] = str(
            sum(int(x["add_stg_save_vs_w23b04_S"]) for x in c2["rows_6000_15187"])
        )

    def mut05_c2_lower_bound_sub(st):
        c2 = st["json"]["c2"]
        r = c2["rows_6000_15187"][0]
        net_bad = max(0, int(r["dft_H_lo_S"]) - int(r["C_rho_35_lo_S"]) - int(r["aff_save_lo_S"]))
        _recompute_c2_row_with_net(r, net_bad)
        c2["combined_2000_15187"]["add_saving_vs_w23b04_stg_S"] = str(
            sum(int(x["add_stg_save_vs_w23b04_S"]) for x in c2["rows_6000_15187"])
        )

    def mut06_c1_sign_flip(st):
        c1 = st["json"]["c1"]
        r = c1["rows_2000_6000"][0]
        net_bad = int(r["dft_H_lo_S"]) + int(r["corr_35_sym_hi_S"]) - int(r["aff_save_lo_S"])
        _recompute_c1_row_with_net(r, net_bad)
        c1["combined_2000_15187_with_w23_tail"]["add_saving_vs_w23_stg_S"] = str(
            sum(int(x["add_save_stg_vs_w23_S"]) for x in c1["rows_2000_6000"])
        )

    def mut07_drop_m1_exact_rho(st):
        st["json"]["a4"]["audit_q11_97_exact_ab_rho"]["total_m1_exact_ab_rho_saving_11_97_S"] = "0"

    def _revert_q_in_a4(st, target_q):
        aud = st["json"]["a4"]["audit_q11_97_exact_ab_rho"]
        for r in aud["rows_q29_97"]:
            if int(r["q"]) == target_q:
                r["new_mode"] = "BBMST_CLAMP_MU_GE_STAR"
                r["new_stg_S"] = r["old_stg_S"]
                r["saving_S"] = "0"
                break
        new_sum = sum(int(r["new_stg_S"]) for r in aud["rows_q29_97"])
        old_sum = sum(int(r["old_stg_S"]) for r in aud["rows_q29_97"])
        aud["q29_97_summary"]["new_sum_S"] = str(new_sum)
        aud["q29_97_summary"]["saving_S"] = str(new_sum - old_sum)
        aud["total_m1_exact_ab_rho_saving_11_97_S"] = str(new_sum - old_sum)

    def mut08_revert_q31(st):
        _revert_q_in_a4(st, 31)

    def mut09_revert_q53(st):
        _revert_q_in_a4(st, 53)

    def mut10_revert_q83(st):
        _revert_q_in_a4(st, 83)

    def mut11_omit_q29(st):
        rows = st["json"]["a4"]["audit_q11_97_exact_ab_rho"]["rows_q29_97"]
        st["json"]["a4"]["audit_q11_97_exact_ab_rho"]["rows_q29_97"] = [r for r in rows if int(r["q"]) != 29]

    def mut12_dup_q97(st):
        rows = st["json"]["a4"]["audit_q11_97_exact_ab_rho"]["rows_q29_97"]
        rows.append(deepcopy([r for r in rows if int(r["q"]) == 97][0]))

    def mut13_omit_q101(st):
        rows = st["json"]["a1"]["rows"]
        st["json"]["a1"]["rows"] = [r for r in rows if int(r["q"]) != 101]

    def mut14_dup_q251(st):
        rows = st["json"]["a2"]["rows"]
        rows.append(deepcopy([r for r in rows if int(r["q"]) == 251][0]))

    def mut15_omit_q503(st):
        rows = st["json"]["a3"]["rows_500_1000"]
        st["json"]["a3"]["rows_500_1000"] = [r for r in rows if int(r["q"]) != 503]

    def mut16_omit_q1009(st):
        rows = st["json"]["a3"]["rows_1000_2000"]
        st["json"]["a3"]["rows_1000_2000"] = [r for r in rows if int(r["q"]) != 1009]

    def mut17_dup_q2003(st):
        rows = st["json"]["c1"]["rows_2000_6000"]
        rows.append(deepcopy([r for r in rows if int(r["q"]) == 2003][0]))

    def mut18_omit_q6007(st):
        rows = st["json"]["c2"]["rows_6000_15187"]
        st["json"]["c2"]["rows_6000_15187"] = [r for r in rows if int(r["q"]) != 6007]

    def mut19_wrong_scale_S(st):
        st["json"]["a4"]["scale_S"] = str(10 ** 23)

    def mut20_float_contamination(st):
        st["json"]["a1"]["summary"]["injected_float"] = 0.030193  # intentional adversarial float

    def mut21_sha256_tamper(st):
        fname = MODEL_B_JSON_FILES["c2"]
        b = bytearray(st["raw_files"][fname])
        b[-1] = b[-1] ^ 0x01
        st["raw_files"][fname] = bytes(b)

    def mut22_pure_cube_mix(st):
        st["json"]["a4"]["cube_225k_p37"] = {"LB": 8841, "mixed_with_model_b": True}

    def mut23_invert_c35_interval(st):
        r = st["json"]["c2"]["rows_6000_15187"][0]
        r["C_rho_35_lo_S"], r["C_rho_35_hi_S"] = r["C_rho_35_hi_S"], r["C_rho_35_lo_S"]

    def mut24_invert_crho_interval(st):
        r = st["json"]["c2"]["rows_6000_15187"][0]
        r["C_rho_lo_S"], r["C_rho_hi_S"] = r["C_rho_hi_S"], r["C_rho_lo_S"]

    return [
        ("MUT-01", "cross_model_double_count", "Inject W23A-01 - W20A-02 delta onto Model B total", mut01_inject_w23a01_delta),
        ("MUT-02", "cross_model_double_count", "Flip excludes_unsound_w23a01_model_a_delta to False", mut02_excludes_flag_false),
        ("MUT-03", "cross_model_double_count", "Flip w23a01_q29_stacked_on_model_b verdict to PASS", mut03_w23a01_verdict_pass),
        ("MUT-04", "sign_flip_c35", "Sign-flip -delta*C_rho^(35) to +delta*C_rho^(35) on w24c02 q=6007", mut04_c2_sign_flip),
        ("MUT-05", "lower_bound_sub_c35", "Substitute C_rho_35_lo for C_rho_35_hi on w24c02 q=6007", mut05_c2_lower_bound_sub),
        ("MUT-06", "sign_flip_c35", "Sign-flip -delta*C_rho^(35) to +delta*C_rho^(35) on w24c01 q=2003", mut06_c1_sign_flip),
        ("MUT-07", "m1_rho_drop", "Drop M_1 exact (A,B)-rho saving to 0", mut07_drop_m1_exact_rho),
        ("MUT-08", "m1_rho_revert", "Revert q=31 from SCARF_RATIONAL_ACTIVE to BBMST clamp", mut08_revert_q31),
        ("MUT-09", "m1_rho_revert", "Revert q=53 from SCARF_RATIONAL_ACTIVE to BBMST clamp", mut09_revert_q53),
        ("MUT-10", "m1_rho_revert", "Revert q=83 from SCARF_RATIONAL_ACTIVE to BBMST clamp", mut10_revert_q83),
        ("MUT-11", "boundary_prime", "Omit boundary prime q=29 from w24a04", mut11_omit_q29),
        ("MUT-12", "boundary_prime", "Duplicate boundary prime q=97 in w24a04", mut12_dup_q97),
        ("MUT-13", "boundary_prime", "Omit boundary prime q=101 from w24a01", mut13_omit_q101),
        ("MUT-14", "boundary_prime", "Duplicate boundary prime q=251 in w24a02", mut14_dup_q251),
        ("MUT-15", "boundary_prime", "Omit boundary prime q=503 from w24a03 (500,1000]", mut15_omit_q503),
        ("MUT-16", "boundary_prime", "Omit boundary prime q=1009 from w24a03 (1000,2000]", mut16_omit_q1009),
        ("MUT-17", "boundary_prime", "Duplicate boundary prime q=2003 in w24c01", mut17_dup_q2003),
        ("MUT-18", "boundary_prime", "Omit boundary prime q=6007 from w24c02", mut18_omit_q6007),
        ("MUT-19", "scale_factor", "Corrupt scale_S from 10^24 to 10^23 in w24a04", mut19_wrong_scale_S),
        ("MUT-20", "float_contamination", "Inject float value into serialized w24a01 payload", mut20_float_contamination),
        ("MUT-21", "sha256_tamper", "Flip 1 bit in w24c02 raw JSON bytes", mut21_sha256_tamper),
        ("MUT-22", "pure_cube_mix", "Inject cube_225k_p37 record into w24a04 Model B ledger", mut22_pure_cube_mix),
        ("MUT-23", "interval_inversion", "Invert C_rho^(35) interval (lo > hi) on w24c02 q=6007", mut23_invert_c35_interval),
        ("MUT-24", "interval_inversion", "Invert full C_rho interval (lo > hi) on w24c02 q=6007", mut24_invert_crho_interval),
    ]


def main():
    base_state = load_bundle_state()
    baseline_result = verify_modelb_release_gate(base_state)

    mutations = build_mutations()
    mutation_results = []
    rejected_count = 0
    for mut_id, category, desc, fn in mutations:
        mut_state = {
            "expected_sha": dict(base_state["expected_sha"]),
            "raw_files": dict(base_state["raw_files"]),
            "json": deepcopy(base_state["json"]),
        }
        fn(mut_state)
        try:
            verify_modelb_release_gate(mut_state)
            mutation_results.append({
                "id": mut_id,
                "category": category,
                "description": desc,
                "status": "FAILED_TO_REJECT",
                "error_code": None,
                "error_message": None,
            })
        except GateRejection as exc:
            rejected_count += 1
            mutation_results.append({
                "id": mut_id,
                "category": category,
                "description": desc,
                "status": "REJECTED",
                "error_code": exc.code,
                "error_message": exc.message,
            })

    total_muts = len(mutations)
    all_ok = (baseline_result["verdict"] == "PASS") and (rejected_count == total_muts)
    out = {
        "wave": "25B-02",
        "title": "Hardened Release Gate & Negative-Mutation Adversarial Suite for Wave 24 Model B",
        "bundle_dir": str(BUNDLE_DIR),
        "arithmetic": "Exact int / fractions.Fraction only (0 floats in gate logic, 0 bare asserts)",
        "python_optimize_flag": sys.flags.optimize,
        "overall_verdict": "PASS" if all_ok else "FAIL",
        "baseline": baseline_result,
        "negative_mutations_summary": {
            "total": total_muts,
            "rejected": rejected_count,
            "failed_to_reject": total_muts - rejected_count,
            "score": f"{rejected_count}/{total_muts}",
        },
        "negative_mutations": mutation_results,
    }

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"WROTE: {OUT_JSON}")
    print(f"BASELINE: {baseline_result['verdict']} | final_model_b_S={baseline_result['final_model_b_S']} ({baseline_result['final_model_b_dec6_ceil']})")
    print(f"SHA256 verified: {baseline_result['sha256_files_verified']} | Primes verified: {baseline_result['total_primes_verified']}")
    print(f"NEGATIVE MUTATIONS: {rejected_count}/{total_muts} REJECTED")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
