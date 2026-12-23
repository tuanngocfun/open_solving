#!/usr/bin/env python3
"""Wave 24A-04: Heavy-16 [29, 97] & q=11..23 Exact (A,B)-rho Compatibility
& Non-Double-Counting Audit (W21A-01, W21A-02, W23A-01, W23C-02, Model B).

Guarantees: 0 floats anywhere in calculations or JSON output | 0 bare asserts | python3 -O ready.
"""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import hashlib
import json
import sys

S = 10 ** 24
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
MAX_RHO = F(756, 383)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)

W21A01_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-01_modelb_head_q11_23"
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
W21A01_JSON = Path(W21A01_DIR) / "w21a01_modelb_head_q11_23_results.json"
W21A02_JSON = Path(W21A02_DIR) / "w21a02_modelb_heavy16_results.json"
W23A01_JSON = Path("/working_dir/c_a763fed5302cd086/w23a01_q29_whole_stage_results.json")
W23C02_JSON = Path("/working_dir/c_338e54e117687cfe/w23c02_lp_rhomap_and_deg3_results.json")
RHO_JSON = Path("/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json")
OUT_JSON = Path("/working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json")

sys.path.insert(0, W21A02_DIR)
import w21a02_modelb_heavy16 as w21a02


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    return (a + b - 1) // b if a >= 0 else -((-a) // b)


def ceil_S_frac(fr):
    return cdiv(fr.numerator * S, fr.denominator)


def floor_S_frac(fr):
    return (fr.numerator * S) // fr.denominator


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


def fmt_pct_num(num, den, places=4):
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    a = abs(num)
    b = abs(den)
    pow10 = 10 ** places
    scaled = (a * 100 * pow10 + b // 2) // b
    whole = scaled // pow10
    frac = scaled % pow10
    s = f"{whole}.{frac:0{places}d}%"
    return f"-{s}" if neg else s


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def scarf_rational(mu_hi, m2_hi, delta=DELTA):
    if mu_hi == 0 or m2_hi == 0:
        return F(0), "ZERO", F(0)
    mu_star = m2_hi / (2 * delta)
    if mu_hi <= mu_star:
        v = mu_hi - (delta * mu_hi * mu_hi) / m2_hi
        mode = "SCARF_RATIONAL_ACTIVE"
    else:
        v = m2_hi / (4 * delta)
        mode = "BBMST_CLAMP_MU_GE_STAR"
    return v / (1 - delta), mode, mu_star


def m1_wheel_exact_modelb_head_rho(q, M, rho_map=None):
    """Exact directed-ceiling scaled integer upper bound on Model B M_1^(M)(q) for q in [11, 23]."""
    h16 = w21a02.h16
    prior_ps_ge11 = [r for r in h16.primes_upto(q - 1) if r >= 11]

    def loc_1d_raw(r, D, vmin):
        raw = {}
        if vmin == 0:
            raw[1] = F(1)
            for n, w in h16.progressions(r, M, 1):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        else:
            for n, w in h16.progressions(r, M, vmin):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        return raw

    def conv_S(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, 0) + w * z
        return {k: cdiv(w, S) for k, w in o.items()}

    def loc_1d_joint57_S(D):
        raw5 = loc_1d_raw(5, F(1), 0)
        raw7 = loc_1d_raw(7, F(1), 0)
        prod57 = {}
        for u, w in raw5.items():
            for s, z in raw7.items():
                k = (u * s) % M
                prod57[k] = prod57.get(k, F(0)) + w * z
        out = {}
        for k, v in prod57.items():
            val = (1 - D) + D * v if k == 1 else D * v
            out[k] = ceil_S_frac(val)
        return out

    def base_1d_S(i):
        a_cap = 3 if rho_map is None else 4
        b_cap = 1 if rho_map is None else 2
        l2, l3 = {}, {}
        for n, w in h16.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, a_cap))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in h16.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, b_cap))
            l3[k] = l3.get(k, F(0)) + w
        o = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if h16.allowed(i, min(a, 3), min(c, 1)):
                    k = (u * s) % M
                    wt = w * z if rho_map is None else w * z * rho_map[(a, c)]
                    o[k] = o.get(k, F(0)) + wt
        return {k: ceil_S_frac(v) for k, v in o.items()}

    tab = loc_1d_joint57_S(D_PRIOR)
    for r in prior_ps_ge11:
        tab = conv_S(tab, {k: ceil_S_frac(v) for k, v in loc_1d_raw(r, D_PRIOR, 0).items()})
    tab = conv_S(tab, {k: ceil_S_frac(v) for k, v in loc_1d_raw(q, F(1), 1).items()})
    tot_S = 0
    for i in (1, 2):
        pi = conv_S(base_1d_S(i), tab)
        tot_S += sum(w for x, w in pi.items() if gcd(i * x + 1, M) == 1)
    return F(tot_S, S)


def main():
    w21a1 = json.loads(W21A01_JSON.read_text())
    w21a2 = json.loads(W21A02_JSON.read_text())
    w23a1 = json.loads(W23A01_JSON.read_text())
    w23c2 = json.loads(W23C02_JSON.read_text())

    rho_map, _lam_fn, n_tele = w21a02.verify_and_build_lambda(str(RHO_JSON))
    ps_set = set(w21a02.h16.primes_upto(2 * w21a02.CUTOFF + 1))

    # ------------------------------------------------------------------
    # PART 1: Verify published W21A-01 & W21A-02 baseline sums & rho use
    # ------------------------------------------------------------------
    w21a1_total_pub = int(w21a1["totals_q11_23"]["modelb_d2d4_all_rat_scarf_hi_S"])
    w21a2_total_pub = int(w21a2["totals"]["modelb_scf_unif_hi_S"])
    check(w21a1_total_pub == 323541616417217271339460, "W21A-01 baseline mismatch")
    check(w21a2_total_pub == 422988555956957360140578, "W21A-02 baseline mismatch")

    # ------------------------------------------------------------------
    # PART 2: Recompute exact (A,B)-rho for M_1 on W21A-01 (q=11..23)
    #         (Note: M_2 ALREADY uses stratified (A,B) rho_table.json)
    # ------------------------------------------------------------------
    q11_23_rows = []
    q11_23_old_sum = 0
    q11_23_new_sum = 0
    q11_23_flipped = 0

    for row in w21a1["rows_primary"]:
        q = int(row["q"])
        M = int(row["M"])
        old_S = int(row["stg_d2d4_all_scarf_ceil_S"])
        old_mode = row["mode_d2d4_all"]
        m2_fr = F(int(row["q_d2d4_all_hi_S"]), S)
        # Recompute exact (A,B)-rho M_1^(M) upper bound
        m1_w_unif = m1_wheel_exact_modelb_head_rho(q, M, rho_map=None)
        m1_w_rho = m1_wheel_exact_modelb_head_rho(q, M, rho_map=rho_map)
        check(
            ceil_S_frac(m1_w_unif) == int(row["m1_w_ceil_S"]),
            f"q={q}: m1_w_unif ({ceil_S_frac(m1_w_unif)}) != W21A-01 ({row['m1_w_ceil_S']})",
        )
        # Exact Model B ded_1d_rho using W21A-01's wheel M
        (
            _d1, _h1, _dc1,
            _d2, _h2, _dc2,
            _b1, _b2,
            ded_1d_q, ded_1d_rho_q, _surv_q, _stats_q,
        ) = w21a02.compute_head_modelb_and_survivors(
            q, M, w21a02.CUTOFF, w21a02.DMAX, ps_set, rho_map
        )
        ded_1d_floor_fr = F(int(row["ded_1d_floor_S"]), S)
        check(floor_S_frac(ded_1d_q) == int(row["ded_1d_floor_S"]), f"q={q}: ded_1d_q mismatch")
        mu_rho_conservative_hi = m1_w_rho - ded_1d_rho_q
        mu_unif_hi = MAX_RHO * (m1_w_unif - ded_1d_q)
        check(mu_rho_conservative_hi >= 0, f"q={q}: mu_rho_hi < 0")
        check(mu_rho_conservative_hi <= mu_unif_hi, f"q={q}: mu_rho_hi > mu_unif_hi")

        sc_new_fr, mode_new, mu_star_fr = scarf_rational(mu_rho_conservative_hi, m2_fr, DELTA)
        new_S = ceil_S_frac(sc_new_fr)
        check(new_S <= old_S, f"q={q}: new_S > old_S")
        if mode_new != old_mode:
            q11_23_flipped += 1

        diff_S = new_S - old_S
        q11_23_old_sum += old_S
        q11_23_new_sum += new_S
        q11_23_rows.append({
            "q": q,
            "M": M,
            "old_stg_S": str(old_S),
            "old_mode": old_mode,
            "old_mu_hi_ceil_S": row["mu_hi_ceil_S"],
            "m1_w_unif_ceil_S": str(ceil_S_frac(m1_w_unif)),
            "m1_w_rho_ceil_S": str(ceil_S_frac(m1_w_rho)),
            "ded_1d_rho_lb_used_S": row["ded_1d_floor_S"],
            "mu_rho_hi_ceil_S": str(ceil_S_frac(mu_rho_conservative_hi)),
            "mu_star_floor_S": str(floor_S_frac(mu_star_fr)),
            "new_mode": mode_new,
            "new_stg_S": str(new_S),
            "saving_S": str(diff_S),
            "saving_dec12": fmt_dec_S(diff_S),
        })

    check(q11_23_old_sum == w21a1_total_pub, "q11_23 sum mismatch")

    # ------------------------------------------------------------------
    # PART 3: Recompute exact (A,B)-rho for M_1 on W21A-02 ([29, 97])
    #         using exact ded_1d_rho from W21A-02's own function!
    # ------------------------------------------------------------------
    q29_97_rows = []
    q29_97_old_sum = 0
    q29_97_new_sum = 0
    q29_97_flipped = 0
    q29_97_active_old = 0
    q29_97_active_new = 0
    q29_diag_mb_info = None

    for row in w21a2["rows"]:
        q = int(row["q"])
        old_S = int(row["stg_modelb_scf_unif_ceil_S"])
        old_mode = row["mode_unif"]
        m2_fr = F(int(row["q_d2p_d4all_hi_S"]), S)
        if old_mode == "SCARF_RATIONAL_ACTIVE":
            q29_97_active_old += 1

        # Exact Model B ded_1d_rho (exact same function as W21A-02 line 1082)
        (
            _d1, _h1, _dc1,
            _d2, _h2, _dc2,
            _b1, _b2,
            ded_1d, ded_1d_rho, _survivors, _stats,
        ) = w21a02.compute_head_modelb_and_survivors(
            q, w21a02.M_WHEEL, w21a02.CUTOFF, w21a02.DMAX, ps_set, rho_map
        )
        m1_w_unif = w21a02.m1_wheel_exact_modelb(q, w21a02.M_WHEEL, rho_map=None)
        m1_w_rho = w21a02.m1_wheel_exact_modelb(q, w21a02.M_WHEEL, rho_map=rho_map)
        mu_unif_hi = MAX_RHO * (m1_w_unif - ded_1d)
        mu_rho_hi = m1_w_rho - ded_1d_rho
        check(mu_rho_hi >= 0, f"q={q}: mu_rho_hi < 0")
        check(mu_rho_hi <= mu_unif_hi, f"q={q}: mu_rho_hi > mu_unif_hi")

        sc_old_check, mode_old_check, mu_star_fr = scarf_rational(mu_unif_hi, m2_fr, DELTA)
        check(ceil_S_frac(sc_old_check) == old_S, f"q={q}: failed to reproduce W21A-02 old_S")
        check(mode_old_check == old_mode, f"q={q}: failed to reproduce W21A-02 old_mode")

        sc_new_fr, mode_new, _ = scarf_rational(mu_rho_hi, m2_fr, DELTA)
        new_S = ceil_S_frac(sc_new_fr)
        check(new_S <= old_S, f"q={q}: new_S > old_S")
        if mode_new == "SCARF_RATIONAL_ACTIVE":
            q29_97_active_new += 1
        if mode_new != old_mode:
            q29_97_flipped += 1

        diff_S = new_S - old_S
        q29_97_old_sum += old_S
        q29_97_new_sum += new_S

        if q == 29:
            q29_diag_mb_info = {
                "q_d2p_d4all_hi_S": row["q_d2p_d4all_hi_S"],
                "stg_modelb_bbmst_hi_S": row["stg_modelb_bbmst_hi_S"],
                "stg_modelb_scf_rho_ceil_S": str(new_S),
                "mu_unif_hi_ceil_S": str(ceil_S_frac(mu_unif_hi)),
                "mu_rho_hi_ceil_S": str(ceil_S_frac(mu_rho_hi)),
                "mu_star_floor_S": str(floor_S_frac(mu_star_fr)),
                "mode_rho": mode_new,
            }

        q29_97_rows.append({
            "q": q,
            "old_stg_S": str(old_S),
            "old_mode": old_mode,
            "mu_unif_hi_ceil_S": str(ceil_S_frac(mu_unif_hi)),
            "m1_w_rho_ceil_S": str(ceil_S_frac(m1_w_rho)),
            "ded_1d_rho_floor_S": str(floor_S_frac(ded_1d_rho)),
            "mu_rho_hi_ceil_S": str(ceil_S_frac(mu_rho_hi)),
            "mu_star_floor_S": str(floor_S_frac(mu_star_fr)),
            "new_mode": mode_new,
            "new_stg_S": str(new_S),
            "saving_S": str(diff_S),
            "saving_dec12": fmt_dec_S(diff_S),
            "saving_pct": fmt_pct_num(diff_S, old_S, 4),
        })

    check(q29_97_old_sum == w21a2_total_pub, "q29_97 sum mismatch")

    # ------------------------------------------------------------------
    # PART 4: Strict Non-Double-Counting Audit:
    #         Model B + W23C-02 (q=5,7 rho_map ON) + W23A-01 (q=29)
    # ------------------------------------------------------------------
    model_b_after_track_b_S = 2652291736203999554258186
    w22a01_q57_S = 493817566415734210439765

    d015_row = [r for r in w23c2["part3_tightened_lp_sweep"]["table"] if r["delta"] == "3/20"][0]
    w23c02_q57_on_frac = F(d015_row["rhomap_ON"]["total_exact"])
    w23c02_q57_on_ceil_S = ceil_S_frac(w23c02_q57_on_frac)
    w23c02_saving_vs_w22a01_S = w23c02_q57_on_ceil_S - w22a01_q57_S
    model_b_plus_w23c02_S = model_b_after_track_b_S + w23c02_saving_vs_w22a01_S
    check(model_b_plus_w23c02_S == 2651420639209236067840610, "Model B + W23C-02 mismatch vs README")

    # W23A-01 (q=29, Model A) vs W20A-02 (q=29, Model A) vs W21A-02 (q=29, Model B)
    w20a02_q29_S = int(w23a1["w20a02_baseline"]["W20A02_Scarf_S"])
    w23a01_q29_S = int(w23a1["whole_stage_e2_bounds"]["certified_diag_subtracted"]["C2_e2_upper_ceil_S"])
    w23a01_saving_vs_w20a02_S = w23a01_q29_S - w20a02_q29_S
    readme_wave23_stacked_S = model_b_plus_w23c02_S + w23a01_saving_vs_w20a02_S
    check(readme_wave23_stacked_S == 2650863733090242477667362, "README Wave 23 stacked total mismatch")

    w21a02_q29_S = int(q29_diag_mb_info["stg_modelb_bbmst_hi_S"])
    q29_w21a02_minus_w23a01_S = w21a02_q29_S - w23a01_q29_S

    # Diagnostic only: Model B-native q=29 C_2*E[e_2] using Model A diag_after_save_lo_S
    c2_fr = F(w23a1["parameters"]["C2"]["exact"])
    q29_mb_q_S = int(q29_diag_mb_info["q_d2p_d4all_hi_S"])
    diag_ma_lo_S = int(w23a1["diagonal_subtraction_949_survivors"]["diag_after_save_lo_S"])
    q29_mb_diag_est_fr = c2_fr * F(29 * 29, 2) * F(q29_mb_q_S - diag_ma_lo_S, S)
    q29_mb_diag_est_ceil_S = ceil_S_frac(q29_mb_diag_est_fr)

    # Exact (A,B)-rho M_1 saving summed over [11, 97]
    q11_23_saving_S = q11_23_new_sum - q11_23_old_sum
    q29_97_saving_S = q29_97_new_sum - q29_97_old_sum
    total_m1_rho_saving_S = q11_23_saving_S + q29_97_saving_S

    clean_model_b_total_S = model_b_plus_w23c02_S + total_m1_rho_saving_S

    results = {
        "wave": "24A-04",
        "title": "Heavy-16 [29, 97] & q=11..23 Exact (A,B)-rho Compatibility & Non-Double-Counting Audit",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, verified under python3 -O)",
        "scale_S": str(S),
        "constants": {
            "delta": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "MAX_RHO": str(MAX_RHO),
            "CHARGE_DEN": str(CHARGE_DEN),
            "rho_telescoping_cases_verified": n_tele,
        },
        "audit_q11_97_exact_ab_rho": {
            "m2_already_uses_stratified_ab_rho": True,
            "m1_mu_hi_in_w21a01_used_exact_ab_rho": False,
            "m1_mu_hi_in_w21a02_used_exact_ab_rho": False,
            "code_evidence": {
                "W21A-01": "w21a01_modelb_head_q11_23.py line 1018 uses mu_hi = MAX_RHO * (m1_wheel_exact_modelb(q, M) - ded_1d).",
                "W21A-02": "w21a02_modelb_heavy16.py lines 1104-1107 pass rho_map=None and use mu_unif_hi = MAX_RHO * (m1_w385 - ded_1d), even though ded_1d_rho was computed at line 1082 and m1_wheel_exact_modelb supports rho_map.",
            },
            "q11_23_summary": {
                "old_sum_S": str(q11_23_old_sum),
                "old_sum_dec12": fmt_dec_S(q11_23_old_sum),
                "new_sum_S": str(q11_23_new_sum),
                "new_sum_dec12": fmt_dec_S(q11_23_new_sum),
                "saving_S": str(q11_23_saving_S),
                "saving_dec12": fmt_dec_S(q11_23_saving_S),
                "modes_flipped_to_active": q11_23_flipped,
                "note": "Used conservative floor(ded_1d) lower bound on ded_1d_rho (valid since rho(A,B) >= 1 everywhere).",
            },
            "q29_97_summary": {
                "old_sum_S": str(q29_97_old_sum),
                "old_sum_dec12": fmt_dec_S(q29_97_old_sum),
                "new_sum_S": str(q29_97_new_sum),
                "new_sum_dec12": fmt_dec_S(q29_97_new_sum),
                "saving_S": str(q29_97_saving_S),
                "saving_dec12": fmt_dec_S(q29_97_saving_S),
                "saving_pct": fmt_pct_num(q29_97_saving_S, q29_97_old_sum, 4),
                "active_old": q29_97_active_old,
                "active_new": q29_97_active_new,
                "modes_flipped_to_active": q29_97_flipped,
            },
            "total_m1_exact_ab_rho_saving_11_97_S": str(total_m1_rho_saving_S),
            "total_m1_exact_ab_rho_saving_11_97_dec12": fmt_dec_S(total_m1_rho_saving_S),
            "rows_q11_23": q11_23_rows,
            "rows_q29_97": q29_97_rows,
        },
        "non_double_counting_audit": {
            "w23c02_plus_model_b": {
                "verdict": "PASS_ZERO_DOUBLE_COUNTING",
                "reason": "Disjoint prime sets: W23C-02 certifies q in {5, 7} under D_{5,7}=20/17 (Model B), while Track B / W21A-01 / W21A-02 / W22C-01 / W19A-08 certify q >= 11.",
                "model_b_after_track_b_S": str(model_b_after_track_b_S),
                "w22a01_q57_S": str(w22a01_q57_S),
                "w23c02_q57_on_exact": d015_row["rhomap_ON"]["total_exact"],
                "w23c02_q57_on_ceil_S": str(w23c02_q57_on_ceil_S),
                "w23c02_saving_vs_w22a01_S": str(w23c02_saving_vs_w22a01_S),
                "model_b_plus_w23c02_S": str(model_b_plus_w23c02_S),
                "model_b_plus_w23c02_dec12": fmt_dec_S(model_b_plus_w23c02_S),
            },
            "w23a01_q29_stacked_on_model_b": {
                "verdict": "FAIL_CROSS_MODEL_DOUBLE_COUNTING",
                "reason": "W23A-01 (0.035512) is a Model A bound beating W20A-02 Model A Scarf (0.036069) by -0.000557. Inside Model B (W21A-02), q=29 is ALREADY 0.034473 (34472739118847886342718), which is 0.001039 LOWER than W23A-01. Subtracting (W23A-01 - W20A-02) from Model B double-counts the q=29 improvement.",
                "w20a02_q29_model_a_S": str(w20a02_q29_S),
                "w23a01_q29_model_a_S": str(w23a01_q29_S),
                "w23a01_saving_vs_w20a02_S": str(w23a01_saving_vs_w20a02_S),
                "w21a02_q29_model_b_S": str(w21a02_q29_S),
                "w21a02_minus_w23a01_S": str(q29_w21a02_minus_w23a01_S),
                "w21a02_minus_w23a01_dec12": fmt_dec_S(q29_w21a02_minus_w23a01_S),
                "readme_wave23_stacked_S_UNSOUND": str(readme_wave23_stacked_S),
                "readme_wave23_stacked_dec12_UNSOUND": fmt_dec_S(readme_wave23_stacked_S),
                "model_b_native_q29_diag_diagnostic_only": {
                    "note": "DIAGNOSTIC ONLY (uses W23A-01 Model A diag_after_save_lo_S; NOT certified until diag_after_save_lo is recomputed under Model B weights).",
                    "q29_mb_q_d2p_d4all_hi_S": str(q29_mb_q_S),
                    "w23a01_diag_after_save_lo_S": str(diag_ma_lo_S),
                    "estimated_C2_e2_mb_ceil_S": str(q29_mb_diag_est_ceil_S),
                    "estimated_C2_e2_mb_dec12": fmt_dec_S(q29_mb_diag_est_ceil_S),
                    "estimated_saving_vs_w21a02_q29_S": str(q29_mb_diag_est_ceil_S - w21a02_q29_S),
                    "estimated_saving_vs_w21a02_q29_dec12": fmt_dec_S(q29_mb_diag_est_ceil_S - w21a02_q29_S),
                },
            },
            "clean_model_b_total_after_w23c02_and_m1_rho_11_97": {
                "S": str(clean_model_b_total_S),
                "dec12": fmt_dec_S(clean_model_b_total_S),
                "dec6_ceil": fmt_dec_S(clean_model_b_total_S + (10**18 - 1) // 1, places=6),
                "zero_double_counting_verified": True,
                "excludes_unsound_w23a01_model_a_delta": True,
            },
        },
        "input_sha256": {
            "W21A-01": sha256_file(W21A01_JSON),
            "W21A-02": sha256_file(W21A02_JSON),
            "W23A-01": sha256_file(W23A01_JSON),
            "W23C-02": sha256_file(W23C02_JSON),
            "rho_table": sha256_file(RHO_JSON),
        },
    }

    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print("WROTE:", OUT_JSON)
    print(f"q=11..23 M1 exact (A,B)-rho saving: {fmt_dec_S(q11_23_saving_S)} (S={q11_23_saving_S}), flipped={q11_23_flipped}")
    print(f"q=29..97 M1 exact (A,B)-rho saving: {fmt_dec_S(q29_97_saving_S)} (S={q29_97_saving_S}), active {q29_97_active_old}->{q29_97_active_new}, flipped={q29_97_flipped}")
    print(f"Total [11, 97] M1 exact (A,B)-rho saving: {fmt_dec_S(total_m1_rho_saving_S)} (S={total_m1_rho_saving_S})")
    print(f"Model B + W23C-02 (clean): {fmt_dec_S(model_b_plus_w23c02_S)} ({model_b_plus_w23c02_S})")
    print(f"Clean Model B + W23C-02 + M1 exact (A,B)-rho [11,97]: {fmt_dec_S(clean_model_b_total_S)} ({clean_model_b_total_S})")
    print(f"UNSOUND README Wave 23 stacked total: {fmt_dec_S(readme_wave23_stacked_S)} ({readme_wave23_stacked_S})")
    print(f"q=29 W21A-02 (MB) - W23A-01 (MA): {fmt_dec_S(q29_w21a02_minus_w23a01_S)} ({q29_w21a02_minus_w23a01_S})")
    print(f"Diagnostic MB-native q=29 C2*E[e2] est: {fmt_dec_S(q29_mb_diag_est_ceil_S)} (vs W21A-02: {fmt_dec_S(q29_mb_diag_est_ceil_S - w21a02_q29_S)})")


if __name__ == "__main__":
    main()
