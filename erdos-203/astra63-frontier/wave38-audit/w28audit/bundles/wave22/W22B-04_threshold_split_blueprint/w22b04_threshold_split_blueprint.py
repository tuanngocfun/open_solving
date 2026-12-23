"""Wave 22B-04: Threshold-Split & Whole-Stage Weighted Factorial Feasibility Blueprint on Heavy-16.

Uses exact Fraction arithmetic exclusively (0 float calls, 0 float literals).
References:
  - /working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/work/weighted_collision/PROOF.md
  - /working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/work/schedule/moment_gate_results.json
  - /working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/w20/W20A-02_heavy16/w20a02_heavy16_d6_scarf_results.json
"""

from fractions import Fraction as F
from math import comb
import json
from pathlib import Path

SCALE = 10**24
DELTA = F(3, 20)
ETA = F(2257, 5184)
TARGET_QS = [29, 31, 37, 59, 97]

AUDIT_ROOT = Path("/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit")
W20A02_PATH = AUDIT_ROOT / "w20/W20A-02_heavy16/w20a02_heavy16_d6_scarf_results.json"
MOMENT_GATE_PATH = AUDIT_ROOT / "work/schedule/moment_gate_results.json"
OUT_JSON = Path(__file__).resolve().parent / "w22b04_threshold_split_results.json"


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def f_floor(frac):
    return frac.numerator // frac.denominator


def f_ceil_scale(frac, scale=SCALE):
    num = frac.numerator * scale
    den = frac.denominator
    return -(-num // den)


def f_decimal(frac, places=8):
    """Exact decimal string rounded half-away-from-zero (integer arithmetic only)."""
    neg = frac < 0
    a = -frac if neg else frac
    mult = 10**places
    q, r = divmod(a.numerator * mult, a.denominator)
    if 2 * r >= a.denominator:
        q += 1
    int_part, frac_part = divmod(q, mult)
    s = f"{int_part}.{frac_part:0{places}d}"
    return f"-{s}" if neg else s


def fmt(frac, places=8):
    return {
        "exact": f"{frac.numerator}/{frac.denominator}",
        "dec": f_decimal(frac, places),
        "ceil_S": str(f_ceil_scale(frac, SCALE)),
    }


def scarf_charge(d, u, v, denom_d=None):
    """Exact two-moment Scarf bound E[(X - d)_+] / (1 - denom_d) for E[X]<=u, E[X^2]<=v, X in [0,1].

    If denom_d is None, uses denom_d = d (standard single-threshold stage charge).
    For threshold-split residual terms, denom_d = DELTA preserves the original 1 - DELTA denominator.
    """
    if denom_d is None:
        denom_d = d
    need(d > 0 and v > 0 and u >= 0, "positive parameters required")
    m_star = min(u, v / (2 * d))
    charge = (m_star - d * m_star * m_star / v) / (1 - denom_d)
    mode = "BBMST_CLAMP_MU_GE_STAR" if u >= v / (2 * d) else "SCARF_RATIONAL_ACTIVE"
    x_star = v / m_star
    return charge, mode, m_star, x_star


def bbmst_charge(d, v, denom_d=None):
    if denom_d is None:
        denom_d = d
    return v / (4 * d * (1 - denom_d))


def holder_p_charge(d, p, mp, denom_d=None):
    """Exact p-th moment bound: max_{x>d} (x-d)/x^p = (p-1)^(p-1) / (p^p * d^(p-1))."""
    if denom_d is None:
        denom_d = d
    need(p >= 2, "p >= 2 required")
    coeff = F((p - 1) ** (p - 1), (p**p)) / (d ** (p - 1))
    return coeff * mp / (1 - denom_d), coeff


def c_t_coeff(q, d_local, t, denom_d=None):
    """Exact weighted factorial constant C_t from PROOF.md.

    When denom_d is supplied (e.g. DELTA), divides by (1 - denom_d) instead of (1 - d_local).
    Requires a = q * d_local >= t - 1 and 2 <= t <= floor(a) + 1.
    """
    if denom_d is None:
        denom_d = d_local
    a = q * d_local
    k = f_floor(a) + 1
    need(2 <= t <= k, f"Invalid t={t} for q={q}, d_local={d_local}, k={k}")
    v = F(t, t - 1) * a
    n_star = max(k, f_floor(v))
    c_val = (n_star - a) / (q * (1 - denom_d) * comb(n_star, t))
    return c_val, a, k, n_star


def solve_f2_breakeven_scarf(target_charge, d_R, u_R, denom_d):
    """Solve for the largest residual M2_R such that Scarf(d_R; u_R, M2_R, denom_d) <= target_charge.

    Exact closed-form inversion of the piecewise function:
      Let T = target_charge * (1 - denom_d).
      - In BBMST regime (M2_R <= 2 * d_R * u_R): M2_R / (4 * d_R) <= T  <=>  M2_R <= 4 * d_R * T.
        This is valid iff 4 * d_R * T <= 2 * d_R * u_R  <=>  2 * T <= u_R.
      - In Scarf rational regime (M2_R > 2 * d_R * u_R):
        u_R - d_R * u_R^2 / M2_R <= T  <=>  d_R * u_R^2 / M2_R >= u_R - T.
        If u_R <= T, any M2_R works (always <= target_charge).
        Otherwise, M2_R <= d_R * u_R^2 / (u_R - T).
    """
    T = target_charge * (1 - denom_d)
    if T <= 0:
        return F(0), "IMPOSSIBLE_NONPOSITIVE_BUDGET"
    if 2 * T <= u_R:
        v_max = 4 * d_R * T
        return v_max, "BBMST_BRANCH"
    if u_R <= T:
        return u_R, "UNCONSTRAINED_BY_M2_MARKOV_SUFFICES"
    v_max = d_R * u_R * u_R / (u_R - T)
    return v_max, "SCARF_RATIONAL_BRANCH"


def optimal_split_for_head_budget(base_charge, q, u_stage, v_stage, f1, f2, grid_N=30):
    """Scan exact rational splits delta_H = k/q (and intermediate 1/grid_N) for zero-head-charge

    and nonzero-head-charge regimes, comparing residual Scarf(delta_R; f1*u_stage, f2*v_stage)
    against base_charge.
    """
    u_R = f1 * u_stage
    v_R = f2 * v_stage
    best = None
    # Exact feasible splits where delta_R > 0 and delta_H >= 0
    # Test delta_H = j / (grid_N) * DELTA for j = 0 .. grid_N-1
    for j in range(grid_N):
        d_H = DELTA * F(j, grid_N)
        d_R = DELTA - d_H
        r_charge, r_mode, _, _ = scarf_charge(d_R, u_R, v_R, denom_d=DELTA)
        head_budget = base_charge - r_charge
        entry = {
            "d_H": d_H,
            "d_R": d_R,
            "r_charge": r_charge,
            "r_mode": r_mode,
            "head_budget": head_budget,
        }
        if best is None or head_budget > best["head_budget"]:
            best = entry
    return best


def main():
    w20_data = json.loads(W20A02_PATH.read_text())
    mg_data = json.loads(MOMENT_GATE_PATH.read_text())

    w20_by_q = {r["q"]: r for r in w20_data["rows"]}
    mg_by_q = {r["q"]: r for r in mg_data["rows"]}

    # Verify PROOF.md q=29 regression
    c2_29, _, _, _ = c_t_coeff(29, DELTA, 2, denom_d=DELTA)
    c3_29, _, _, _ = c_t_coeff(29, DELTA, 3, denom_d=DELTA)
    need(c2_29 == F(73, 13804), f"q=29 C_2 mismatch: {c2_29}")
    need(c3_29 == F(33, 9860), f"q=29 C_3 mismatch: {c3_29}")

    stage_results = []
    for q in TARGET_QS:
        w = w20_by_q[q]
        mg = mg_by_q[q]

        u_unif = F(int(w["mu_unif_hi_ceil_S"]), SCALE)
        u_rho = F(int(w["mu_rho_hi_ceil_S"]), SCALE)
        v_stage = F(int(w["q_d2p_d4all_hi_S"]), SCALE)
        bbmst_ref = F(int(w["stg_w20_bbmst_hi_S"]), SCALE)
        scf_unif_ref = F(int(w["stg_w20_scf_unif_ceil_S"]), SCALE)
        scf_rho_ref = F(int(w["stg_w20_scf_rho_ceil_S"]), SCALE)

        # Independently recompute exact Scarf bounds
        scf_unif, mode_unif, m_unif, x_unif = scarf_charge(DELTA, u_unif, v_stage)
        scf_rho, mode_rho, m_rho, x_rho = scarf_charge(DELTA, u_rho, v_stage)
        bbmst_calc = bbmst_charge(DELTA, v_stage)

        # Cross-check exact match with W20A-02 JSON (ceil at 10^24)
        need(f_ceil_scale(scf_unif) == int(w["stg_w20_scf_unif_ceil_S"]), f"q={q} unif Scarf mismatch")
        rho_ulp_diff = f_ceil_scale(scf_rho) - int(w["stg_w20_scf_rho_ceil_S"])
        need(0 <= rho_ulp_diff <= 1, f"q={q} rho Scarf unexpected diff: {rho_ulp_diff}")
        need(f_ceil_scale(bbmst_calc) == int(w["stg_w20_bbmst_hi_S"]), f"q={q} BBMST mismatch")

        # Cross-check moment_gate_results.json exact M3/M2 threshold
        mg_ratio = F(mg["m3_over_m2_threshold"]["exact"])
        mg_m3 = F(mg["m3_threshold"]["exact"])
        need(x_unif == mg_ratio, f"q={q} M3/M2 threshold mismatch")
        need(v_stage * x_unif == mg_m3, f"q={q} M3 threshold mismatch")

        # Integer-row factorial thresholds delta_H = m/q for m = 1 .. floor(q * DELTA)
        a_full = q * DELTA
        max_m = f_floor(a_full)
        integer_splits = []
        for m in range(1, max_m + 1):
            d_H = F(m, q)
            d_R = DELTA - d_H
            lam = d_R / DELTA  # fraction of delta left for residual

            # Exact minimum M2_R fraction required when B_H = 0 (zero head charge) to beat W20A-02 Scarf (unif)
            v_max_unif_b0, br_unif = solve_f2_breakeven_scarf(scf_unif, d_R, u_unif, DELTA)
            f2_max_unif_b0 = v_max_unif_b0 / v_stage
            min_m2_drop_unif = F(1) - f2_max_unif_b0

            # Same against W20A-02 rho Scarf
            v_max_rho_b0, br_rho = solve_f2_breakeven_scarf(scf_rho, d_R, u_rho, DELTA)
            f2_max_rho_b0 = v_max_rho_b0 / v_stage
            min_m2_drop_rho = F(1) - f2_max_rho_b0

            # Worst-case residual charge if NO M2 reduction (f1=1, f2=1)
            r_unif_full, r_mode_full, _, _ = scarf_charge(d_R, u_unif, v_stage, denom_d=DELTA)
            inflation_full = r_unif_full / scf_unif

            # Factorial lemma C_t at delta_H = m/q requires t - 1 <= q * delta_H = m  =>  2 <= t <= m + 1
            ct_at_dH = {}
            for t in range(2, m + 2):
                c_val, a_H, k_H, n_star_H = c_t_coeff(q, d_H, t, denom_d=DELTA)
                ct_at_dH[f"t={t}"] = {
                    "C_t_split": fmt(c_val),
                    "n_star_H": n_star_H,
                    "k_H": k_H,
                    # Max allowable E[e_t(w_H)] if residual took fraction 0.5 of scf_unif (illustrative)
                    "max_e_t_for_10pct_budget": fmt((F(1, 10) * scf_unif) / c_val),
                }

            # Check Hölder p=3 cubic residual gate at d_R:
            # B_R^{(3)}(d_R) < scf_unif <=> (4/(27*d_R^2)) * M3_R / (1 - DELTA) < scf_unif
            c3_holder = F(4, 27) / (d_R * d_R)
            m3_R_max_cubic = scf_unif * (1 - DELTA) / c3_holder
            m3_over_m2_cubic_gate = m3_R_max_cubic / v_stage

            integer_splits.append({
                "m_rows_delta_H": m,
                "delta_H": fmt(d_H),
                "delta_R": fmt(d_R),
                "lambda_dR_over_delta": fmt(lam),
                "zero_head_charge_f2_max_vs_unif": fmt(f2_max_unif_b0),
                "zero_head_charge_min_M2_drop_vs_unif": fmt(min_m2_drop_unif),
                "zero_head_charge_branch_unif": br_unif,
                "zero_head_charge_f2_max_vs_rho": fmt(f2_max_rho_b0),
                "zero_head_charge_min_M2_drop_vs_rho": fmt(min_m2_drop_rho),
                "zero_head_charge_branch_rho": br_rho,
                "full_M2_residual_charge_inflation": fmt(inflation_full),
                "full_M2_residual_mode": r_mode_full,
                "cubic_M3_over_M2_gate_at_dR_if_B_H_zero": fmt(m3_over_m2_cubic_gate),
                "factorial_C_t_on_H": ct_at_dH,
            })

        # Unsplit stage factorial C_t at full DELTA = 3/20
        unsplit_ct = {}
        k_full = f_floor(a_full) + 1
        for t in range(2, min(k_full, 5) + 1):
            c_val, _, _, n_star = c_t_coeff(q, DELTA, t, denom_d=DELTA)
            e_t_breakeven = scf_unif / c_val
            unsplit_ct[f"t={t}"] = {
                "C_t_full": fmt(c_val),
                "n_star": n_star,
                "e_t_breakeven_vs_unif_scarf": fmt(e_t_breakeven),
                "e_t_breakeven_vs_rho_scarf": fmt(scf_rho / c_val),
            }

        # Exact linear 1st-moment (Markov) residual check: (1 - d_R) / (1 - DELTA) * mu_R < scf_unif
        # Note: even for d_R = DELTA, mu_R < scf_unif is required.
        markov_mu_R_max_at_full = scf_unif
        markov_f1_max_at_full = markov_mu_R_max_at_full / u_unif

        # Exact optimal (delta_H, delta_R) trade-off for a uniform-budget grid of head removal scenarios
        # Suppose removing head H reduces M2 by (1 - f2) and mu by (1 - f1) with f1 = f2.
        # Compute maximum allowable head charge B_H <= scf_unif - B_R(delta_R; f1*u, f2*v)
        scenario_grid = []
        for pct in [10, 20, 30, 50, 70]:
            f_rem = F(100 - pct, 100)
            best_opt = optimal_split_for_head_budget(scf_unif, q, u_unif, v_stage, f_rem, f_rem, grid_N=30)
            # Also check exact m=1 (delta_H = 1/q) for this removal scenario
            d_H_1 = F(1, q)
            d_R_1 = DELTA - d_H_1
            r_c1, r_m1, _, _ = scarf_charge(d_R_1, f_rem * u_unif, f_rem * v_stage, denom_d=DELTA)
            bh_budget_1 = scf_unif - r_c1
            scenario_grid.append({
                "head_M1_M2_removed_pct": pct,
                "f_remaining": fmt(f_rem),
                "at_dH_1_over_q": {
                    "d_H": fmt(d_H_1),
                    "d_R": fmt(d_R_1),
                    "residual_charge": fmt(r_c1),
                    "head_charge_budget_to_beat_unif": fmt(bh_budget_1),
                    "feasible_if_BH_small": bh_budget_1 > 0,
                },
                "best_grid_split_for_head_budget": {
                    "d_H": fmt(best_opt["d_H"]),
                    "d_R": fmt(best_opt["d_R"]),
                    "residual_charge": fmt(best_opt["r_charge"]),
                    "max_head_charge_budget": fmt(best_opt["head_budget"]),
                },
            })

        # Unsplit cubic Hölder p=3 check vs unsplit Scarf
        unsplit_cubic_m3_max = scf_unif * (1 - DELTA) / (F(4, 27) / (DELTA * DELTA))
        unsplit_cubic_ratio = unsplit_cubic_m3_max / v_stage

        # Go/no-go summary at minimal nontrivial split (delta_H = 1/q, t=2 on H)
        m1_split = integer_splits[0]
        stage_results.append({
            "q": q,
            "q_times_delta": fmt(a_full),
            "k_full": k_full,
            "mu_unif": fmt(u_unif),
            "mu_rho": fmt(u_rho),
            "M2_hi": fmt(v_stage),
            "W20A02_Scarf_unif": fmt(scf_unif),
            "W20A02_Scarf_unif_mode": mode_unif,
            "W20A02_Scarf_rho": fmt(scf_rho),
            "W20A02_Scarf_rho_mode": mode_rho,
            "W20A02_Scarf_rho_ulp_diff_S": rho_ulp_diff,
            "W20A02_BBMST": fmt(bbmst_calc),
            "moment_gate_M3_over_M2_target": fmt(x_unif),
            "moment_gate_M3_target": fmt(v_stage * x_unif),
            "unsplit_simple_cubic_M3_over_M2_to_beat_BBMST": fmt(F(27, 16) * DELTA),
            "unsplit_simple_cubic_M3_over_M2_to_beat_unif_Scarf": fmt(unsplit_cubic_ratio),
            "markov_only_f1_max_at_full_delta": fmt(markov_f1_max_at_full),
            "unsplit_factorial_C_t_and_breakeven_e_t": unsplit_ct,
            "integer_row_splits": integer_splits,
            "head_removal_scenarios": scenario_grid,
            "go_no_go_verdict": {
                "m1_delta_H": m1_split["delta_H"]["exact"],
                "m1_min_M2_drop_needed_if_BH_zero_vs_unif": m1_split["zero_head_charge_min_M2_drop_vs_unif"]["dec"],
                "m1_min_M2_drop_needed_if_BH_zero_vs_rho": m1_split["zero_head_charge_min_M2_drop_vs_rho"]["dec"],
                "beats_unif_without_M2_drop": False,
                "reason": (
                    "Any positive delta_H strictly lowers delta_R = delta - delta_H and inflates "
                    "residual BBMST/Scarf by delta/delta_R (keeping the original 1-delta denominator). "
                    "To beat W20A-02 Scarf cleanly with zero unverified assumptions, a head-tail "
                    "threshold split is GO iff the exact finite head H removes a larger fraction of "
                    "M2 than delta_H/delta (or exact Scarf equivalent) while keeping B_H(delta_H) below "
                    "the resulting residual savings."
                ),
            },
        })

    # Specific exact check: q=29 genuine 5-row pilot P={59,233,349,523,929} plugged into threshold split
    q29 = 29
    u29 = F(int(w20_by_q[29]["mu_unif_hi_ceil_S"]), SCALE)
    v29 = F(int(w20_by_q[29]["q_d2p_d4all_hi_S"]), SCALE)
    scf29, _, _, _ = scarf_charge(DELTA, u29, v29)
    alpha5 = F(5 * (q29 - 1) + 1, q29 * q29)  # 141/841
    alpha4 = F(4 * (q29 - 1) + 1, q29 * q29)  # 113/841
    inter5_unif = F(24, 82944) / ETA  # 3/4514
    d_H_pilot = alpha4
    d_R_pilot = DELTA - d_H_pilot
    bh_pilot = inter5_unif * (alpha5 - d_H_pilot) / (1 - DELTA)
    r_pilot_full, _, _, _ = scarf_charge(d_R_pilot, u29, v29, denom_d=DELTA)
    v_max_pilot, br_pilot = solve_f2_breakeven_scarf(scf29 - bh_pilot, d_R_pilot, u29, DELTA)
    pilot_check = {
        "q": 29,
        "head_rows": [59, 233, 349, 523, 929],
        "alpha_4_lines": fmt(alpha4),
        "alpha_5_lines": fmt(alpha5),
        "alpha_5_exceeds_delta": alpha5 > DELTA,
        "conditional_5fold_intersection_cap": fmt(inter5_unif),
        "all_offset_charge_at_full_delta": fmt(inter5_unif * (alpha5 - DELTA) / (1 - DELTA)),
        "split_at_delta_H_eq_alpha_4": {
            "delta_H": fmt(d_H_pilot),
            "delta_R": fmt(d_R_pilot),
            "lambda_dR_over_delta": fmt(d_R_pilot / DELTA),
            "B_H_exact_cap": fmt(bh_pilot),
            "residual_charge_at_full_M2": fmt(r_pilot_full),
            "total_at_full_M2": fmt(bh_pilot + r_pilot_full),
            "ratio_to_W20A02_Scarf": fmt((bh_pilot + r_pilot_full) / scf29),
            "f2_max_needed_to_beat_W20A02_Scarf": fmt(v_max_pilot / v29),
            "min_M2_drop_needed_pct": fmt((F(1) - v_max_pilot / v29) * 100),
            "branch": br_pilot,
        },
        "exact_5fold_only_vs_full_stage": (
            "Putting only 5 rows into H at delta_H = alpha(4) = 113/841 leaves delta_R = 263/16820 "
            "(~10.42% of delta), inflating the residual BBMST charge by ~9.59x unless those 5 rows "
            "alone account for >89.58% of stage M2. Therefore a whole-stage bound should NOT set "
            "delta_H = alpha(4); instead it must either (a) use the unsplit weighted factorial lemma "
            "directly on the whole stage, or (b) keep delta_H <= 1/q (or 2/q for larger q) and put "
            "a HEAVY head H whose M2 share exceeds delta_H/delta."
        ),
    }

    output = {
        "wave": "22B-04",
        "title": "Threshold-Split & Whole-Stage Weighted Factorial Feasibility Blueprint on Heavy-16",
        "arithmetic": "Exact fractions.Fraction only (0 float calls, 0 float literals)",
        "scale_S": str(SCALE),
        "delta": fmt(DELTA),
        "eta": fmt(ETA),
        "proof_md_regression_q29": {
            "C_2": fmt(c2_29),
            "C_3": fmt(c3_29),
            "exact_match": True,
        },
        "stages": stage_results,
        "q29_five_row_pilot_threshold_split_test": pilot_check,
        "cross_stage_takeaways": [
            "Denominator preservation is mandatory: in (alpha_H + alpha_R - delta)_+ / (1-delta) <= (alpha_H - delta_H)_+ / (1-delta) + (alpha_R - delta_R)_+ / (1-delta), BOTH charges divide by original (1-delta).",
            "For any finite head H, the factorial lemma C_t(q, delta_H) requires q * delta_H >= t - 1 (so delta_H >= (t-1)/q). At delta = 3/20, this leaves delta_R/delta = 1 - (t-1)/(q*delta).",
            "Zero-head-charge (B_H = 0) split at delta_H = 1/q requires M2_R/M2_stage < lambda to beat W20A-02 BBMST (22.99% M2 drop at q=29, 21.51% at q=31, 18.02% at q=37; smaller at q=59/97 where Scarf rational regime tightens slightly).",
            "On q=29, the 5-row pilot P={59,233,349,523,929} has alpha(5)=141/841 > 3/20 and alpha(4)=113/841. Using delta_H = 113/841 crashes delta_R to 263/16820 (lambda ~0.1042), forcing >89.58% M2 removal from just 5 rows—mathematically infeasible unless those rows dominate M2.",
            "Feasible whole-stage path with zero unverified assumptions: (1) unsplit C_t * E[e_t(w)] on the entire stage whenever certified t-way intersection sums beat W20A-02 Scarf's breakeven e_t, OR (2) exact finite-head occupancy + residual split ONLY with small delta_H (<= 1/q for q<=37, <= 2/q for q>=59) where the head H captures strictly more than delta_H/delta of stage M2.",
        ],
    }

    OUT_JSON.write_text(json.dumps(output, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")
    print("Stage summary (m=1 => delta_H = 1/q, B_H = 0 breakeven vs W20A-02 Scarf):")
    for s in stage_results:
        m1 = s["integer_row_splits"][0]
        print(
            f"  q={s['q']:2d} | W20A02 unif={s['W20A02_Scarf_unif']['dec']} ({s['W20A02_Scarf_unif_mode']}) "
            f"| M3/M2<{s['moment_gate_M3_over_M2_target']['dec']} "
            f"| dH=1/q -> lam={m1['lambda_dR_over_delta']['dec']}, min_M2_drop(unif)={m1['zero_head_charge_min_M2_drop_vs_unif']['dec']} "
            f"| unsplit C2={s['unsplit_factorial_C_t_and_breakeven_e_t']['t=2']['C_t_full']['exact']}, "
            f"e2<{s['unsplit_factorial_C_t_and_breakeven_e_t']['t=2']['e_t_breakeven_vs_unif_scarf']['dec']}"
        )
    print(
        f"q=29 5-row pilot at delta_H=113/841: lam={pilot_check['split_at_delta_H_eq_alpha_4']['lambda_dR_over_delta']['dec']}, "
        f"min_M2_drop={pilot_check['split_at_delta_H_eq_alpha_4']['min_M2_drop_needed_pct']['dec']}%"
    )


if __name__ == "__main__":
    main()
