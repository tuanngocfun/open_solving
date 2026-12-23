"""Wave 23A-04: Whole-Stage q=59, 97 & Heavy-16 Weighted e_2 / e_3 / e_t Breakeven Check.

Strictly exact arithmetic using fractions.Fraction and int ONLY (0 float calls, 0 float literals).
Compatible with `python3 -O` (explicit need() checks, no assert statements).

References:
  - /working_dir/c_10fdf4694bd4e343/w22b04_threshold_split_results.json
  - /working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/w20/W20A-02_heavy16/w20a02_heavy16_d6_scarf_results.json
"""

from fractions import Fraction as F
from math import comb
import json
from pathlib import Path

SCALE = 10**24
DELTA = F(3, 20)

W20A02_PATH = Path(
    "/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/w20/W20A-02_heavy16/w20a02_heavy16_d6_scarf_results.json"
)
W22B04_PATH = Path("/working_dir/c_10fdf4694bd4e343/w22b04_threshold_split_results.json")
OUT_JSON = Path(__file__).resolve().parent / "w23a04_heavy16_et_scan.json"


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def f_floor(frac):
    return frac.numerator // frac.denominator


def f_ceil_scale(frac, scale=SCALE):
    return -(-(frac.numerator * scale) // frac.denominator)


def f_decimal(frac, places=6):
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


def fmt(frac, places=6):
    return {
        "exact": f"{frac.numerator}/{frac.denominator}",
        "dec": f_decimal(frac, places),
        "dec8": f_decimal(frac, 8),
        "ceil_S": str(f_ceil_scale(frac, SCALE)),
    }


def scarf_charge(d, u, v):
    """Exact two-moment Scarf bound E[(X - d)_+] / (1 - d) for E[X]<=u, E[X^2]<=v, X in [0,1]."""
    need(d > 0 and v > 0 and u >= 0, "positive parameters required")
    m_star = min(u, v / (2 * d))
    charge = (m_star - d * m_star * m_star / v) / (1 - d)
    mode = "BBMST_CLAMP_MU_GE_STAR" if u >= v / (2 * d) else "SCARF_RATIONAL_ACTIVE"
    return charge, mode, m_star


def bbmst_charge(d, v):
    return v / (4 * d * (1 - d))


def c_t_coeff(q, d, t):
    """Exact weighted factorial constant C_t from PROOF.md.

    Requires 2 <= t <= k = floor(q*d) + 1.
    """
    a = q * d
    k = f_floor(a) + 1
    need(2 <= t <= k, f"Invalid t={t} for q={q}, d={d}, k={k}")
    v = F(t, t - 1) * a
    n_star = max(k, f_floor(v))
    c_val = (n_star - a) / (q * (1 - d) * comb(n_star, t))
    return c_val, a, k, n_star


def main():
    w20_data = json.loads(W20A02_PATH.read_text())
    w22_data = json.loads(W22B04_PATH.read_text())
    w22_by_q = {s["q"]: s for s in w22_data["stages"]}

    # Verify scaling identity: w_i = q^{1-v_i} I_i, alpha = (1/q) sum w_i
    # => e_2(w) = ((sum w_i)^2 - sum w_i^2) / 2 = (q^2 alpha^2 - sum w_i^2) / 2 <= q^2 alpha^2 / 2.
    # Also: C_2 * (q^2 M_2 / 2) / BBMST = 4 * a * (n* - a) / (n* * (n* - 1)).
    # For n* = floor(2a), 0 <= 2a - n* < 1 => (n* - 2a)^2 < 1 <= n*
    # => 4*a*(n*-a) = (n*)^2 - (n*-2a)^2 > n*(n*-1), so C_2 * q^2 * M_2 / 2 > BBMST >= Scarf.

    stages = []
    first_q_naive_e2_beats_unif = None
    first_q_naive_e2_beats_rho = None
    first_q_naive_e2_beats_bbmst = None
    first_q_diag_unif_hi_beats_unif = None
    first_q_diag_rho_hi_beats_rho = None
    w22_cross_checks = []

    for row in w20_data["rows"]:
        q = row["q"]
        u_unif = F(int(row["mu_unif_hi_ceil_S"]), SCALE)
        u_rho = F(int(row["mu_rho_hi_ceil_S"]), SCALE)
        m2_hi = F(int(row["q_d2p_d4all_hi_S"]), SCALE)

        bbmst_calc = bbmst_charge(DELTA, m2_hi)
        scf_unif_calc, mode_unif, _ = scarf_charge(DELTA, u_unif, m2_hi)
        scf_rho_calc, mode_rho, _ = scarf_charge(DELTA, u_rho, m2_hi)

        # Cross-check W20A-02 JSON values
        need(f_ceil_scale(bbmst_calc) == int(row["stg_w20_bbmst_hi_S"]), f"q={q} BBMST mismatch")
        need(f_ceil_scale(scf_unif_calc) == int(row["stg_w20_scf_unif_ceil_S"]), f"q={q} Scarf unif mismatch")
        rho_ulp_diff = f_ceil_scale(scf_rho_calc) - int(row["stg_w20_scf_rho_ceil_S"])
        need(0 <= rho_ulp_diff <= 1, f"q={q} Scarf rho unexpected diff: {rho_ulp_diff}")

        a = q * DELTA
        k = f_floor(a) + 1

        # Exact naive e_2 upper bound: E[e_2(w)] <= q^2 * M2_hi / 2
        c2, _, _, n_star_2 = c_t_coeff(q, DELTA, 2)
        e2_naive_ub = F(q * q, 2) * m2_hi
        c2_e2_naive = c2 * e2_naive_ub
        # Exact ratio to BBMST (purely combinatorial function of q, delta):
        ratio_to_bbmst_exact = F(4, 1) * a * (n_star_2 - a) / (n_star_2 * (n_star_2 - 1))
        need(c2_e2_naive / bbmst_calc == ratio_to_bbmst_exact, f"q={q} BBMST ratio identity mismatch")

        beats_bbmst_naive = c2_e2_naive < bbmst_calc
        beats_unif_naive = c2_e2_naive < scf_unif_calc
        beats_rho_naive = c2_e2_naive < scf_rho_calc
        if beats_bbmst_naive and first_q_naive_e2_beats_bbmst is None:
            first_q_naive_e2_beats_bbmst = q
        if beats_unif_naive and first_q_naive_e2_beats_unif is None:
            first_q_naive_e2_beats_unif = q
        if beats_rho_naive and first_q_naive_e2_beats_rho is None:
            first_q_naive_e2_beats_rho = q

        # Required diagonal E[sum w_j^2] > D_min for C_2 * (q^2 * M2_hi - D) / 2 < Scarf
        be_e2_bbmst = bbmst_calc / c2
        be_e2_unif = scf_unif_calc / c2
        be_e2_rho = scf_rho_calc / c2

        diag_needed_bbmst = F(q * q, 1) * m2_hi - 2 * be_e2_bbmst
        diag_needed_unif = F(q * q, 1) * m2_hi - 2 * be_e2_unif
        diag_needed_rho = F(q * q, 1) * m2_hi - 2 * be_e2_rho

        # Illustrative diagnostic ONLY (NOT rigorous because mu_hi is an UPPER bound, not lower bound):
        # If E[sum w_j^2] were equal to q * mu_hi (e.g., all v_j = 1 and E[alpha] = mu_hi)
        q_mu_unif = q * u_unif
        q_mu_rho = q * u_rho
        c2_diag_unif_hi = c2 * (F(q * q, 2) * m2_hi - q_mu_unif / 2)
        c2_diag_rho_hi = c2 * (F(q * q, 2) * m2_hi - q_mu_rho / 2)
        if c2_diag_unif_hi < scf_unif_calc and first_q_diag_unif_hi_beats_unif is None:
            first_q_diag_unif_hi_beats_unif = q
        if c2_diag_rho_hi < scf_rho_calc and first_q_diag_rho_hi_beats_rho is None:
            first_q_diag_rho_hi_beats_rho = q

        # Full t = 2 .. k scan of C_t and breakeven E[e_t(w)]
        ct_scan = {}
        for t in range(2, k + 1):
            c_t, _, _, n_star_t = c_t_coeff(q, DELTA, t)
            ct_scan[f"t={t}"] = {
                "C_t": fmt(c_t, 8),
                "n_star": n_star_t,
                "e_t_breakeven_vs_bbmst": fmt(bbmst_calc / c_t, 6),
                "e_t_breakeven_vs_scarf_unif": fmt(scf_unif_calc / c_t, 6),
                "e_t_breakeven_vs_scarf_rho": fmt(scf_rho_calc / c_t, 6),
            }

        # Cross-check against W22B-04 JSON for q in {29, 31, 37, 59, 97}
        if q in w22_by_q:
            ref = w22_by_q[q]
            ref_ct = ref["unsplit_factorial_C_t_and_breakeven_e_t"]
            for tk, ref_entry in ref_ct.items():
                our_entry = ct_scan[tk]
                need(our_entry["C_t"]["exact"] == ref_entry["C_t_full"]["exact"], f"q={q} {tk} C_t mismatch vs W22B-04")
                need(
                    our_entry["e_t_breakeven_vs_scarf_unif"]["exact"]
                    == ref_entry["e_t_breakeven_vs_unif_scarf"]["exact"],
                    f"q={q} {tk} e_t breakeven mismatch vs W22B-04",
                )
            w22_cross_checks.append({"q": q, "matched_keys": list(ref_ct.keys()), "exact_match": True})

        stages.append({
            "q": q,
            "a_q_delta": fmt(a, 4),
            "k_full": k,
            "mu_unif_hi": fmt(u_unif, 6),
            "mu_rho_hi": fmt(u_rho, 6),
            "M2_hi": fmt(m2_hi, 6),
            "BBMST": fmt(bbmst_calc, 6),
            "Scarf_unif": fmt(scf_unif_calc, 6),
            "Scarf_unif_mode": mode_unif,
            "Scarf_rho": fmt(scf_rho_calc, 6),
            "Scarf_rho_mode": mode_rho,
            "Scarf_rho_ulp_diff_S": rho_ulp_diff,
            "e2_naive_ub_q2_M2_over_2": fmt(e2_naive_ub, 6),
            "C2_times_e2_naive_ub": fmt(c2_e2_naive, 6),
            "ratio_C2_e2_naive_to_BBMST": fmt(ratio_to_bbmst_exact, 6),
            "ratio_C2_e2_naive_to_Scarf_unif": fmt(c2_e2_naive / scf_unif_calc, 6),
            "ratio_C2_e2_naive_to_Scarf_rho": fmt(c2_e2_naive / scf_rho_calc, 6),
            "beats_BBMST_naive": beats_bbmst_naive,
            "beats_Scarf_unif_naive": beats_unif_naive,
            "beats_Scarf_rho_naive": beats_rho_naive,
            "diag_E_sum_w2_needed_vs_BBMST": fmt(diag_needed_bbmst, 6),
            "diag_E_sum_w2_needed_vs_Scarf_unif": fmt(diag_needed_unif, 6),
            "diag_E_sum_w2_needed_vs_Scarf_rho": fmt(diag_needed_rho, 6),
            "diag_ratio_needed_over_q_mu_unif_hi": fmt(diag_needed_unif / q_mu_unif, 6),
            "diag_ratio_needed_over_q_mu_rho_hi": fmt(diag_needed_rho / q_mu_rho, 6),
            "illustrative_only_C2_with_diag_q_mu_unif_hi": fmt(c2_diag_unif_hi, 6),
            "illustrative_only_C2_with_diag_q_mu_rho_hi": fmt(c2_diag_rho_hi, 6),
            "illustrative_only_diag_beats_Scarf_unif": c2_diag_unif_hi < scf_unif_calc,
            "illustrative_only_diag_beats_Scarf_rho": c2_diag_rho_hi < scf_rho_calc,
            "C_t_scan_t2_to_k": ct_scan,
        })

    # Verify analytic theorem for q in [29..2000]: does C_2 * q^2 * M_2 / 2 EVER beat BBMST?
    analytic_no_win_checked_up_to = 2000
    min_ratio_to_bbmst = None
    min_ratio_q = None
    for q_test in range(29, analytic_no_win_checked_up_to + 1):
        a_t = q_test * DELTA
        _, _, _, ns_t = c_t_coeff(q_test, DELTA, 2)
        rat_t = F(4, 1) * a_t * (ns_t - a_t) / (ns_t * (ns_t - 1))
        need(rat_t > 1, f"Unexpected rat <= 1 at q={q_test}: {rat_t}")
        if min_ratio_to_bbmst is None or rat_t < min_ratio_to_bbmst:
            min_ratio_to_bbmst = rat_t
            min_ratio_q = q_test

    output = {
        "wave": "23A-04",
        "title": "Whole-Stage q=59, 97 & Heavy-16 Weighted e_2 / e_3 / e_t Breakeven Scan",
        "arithmetic": "Exact fractions.Fraction and int only (0 float calls, 0 float literals, python3 -O clean)",
        "scale_S": str(SCALE),
        "delta": fmt(DELTA, 6),
        "scaling_identity": (
            "w_j = q^{1-v_j} I_j in [0,1], alpha = sum_j I_j q^{-v_j} = (1/q) sum_j w_j. "
            "Therefore e_2(w) = ((sum_j w_j)^2 - sum_j w_j^2) / 2 = (q^2 alpha^2 - sum_j w_j^2) / 2 <= q^2 alpha^2 / 2, "
            "so E[e_2(w)] <= q^2 * M2_hi / 2."
        ),
        "analytic_obstruction_proof": (
            "With a = q*delta, k = floor(a)+1, n* = max(k, floor(2a)), "
            "C_2 * (q^2 * M2 / 2) / BBMST = 4*a*(n* - a) / (n*(n* - 1)) = ((n*)^2 - (n* - 2a)^2) / ((n*)^2 - n*). "
            "Since 0 <= 2a - n* < 1 <= n* (for all q with 2*q*delta >= k), (n* - 2a)^2 < 1 <= n*, "
            "so C_2 * (q^2 * M2 / 2) > BBMST >= Scarf_unif >= Scarf_rho STRICTLY for ALL such q. "
            "Verified exhaustively for all integers q in [29, 2000]."
        ),
        "summary": {
            "heavy16_count": len(stages),
            "first_q_naive_e2_beats_BBMST": first_q_naive_e2_beats_bbmst,
            "first_q_naive_e2_beats_Scarf_unif": first_q_naive_e2_beats_unif,
            "first_q_naive_e2_beats_Scarf_rho": first_q_naive_e2_beats_rho,
            "first_q_illustrative_diag_q_mu_unif_hi_beats_Scarf_unif": first_q_diag_unif_hi_beats_unif,
            "first_q_illustrative_diag_q_mu_rho_hi_beats_Scarf_rho": first_q_diag_rho_hi_beats_rho,
            "analytic_no_win_checked_q_range": [29, analytic_no_win_checked_up_to],
            "min_ratio_C2_e2_naive_to_BBMST_in_range": fmt(min_ratio_to_bbmst, 6),
            "min_ratio_q_in_range": min_ratio_q,
            "w22b04_cross_checks": w22_cross_checks,
        },
        "stages": stages,
    }

    OUT_JSON.write_text(json.dumps(output, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")
    print("Heavy-16 scan (C_2 * q^2 * M2_hi / 2 vs W20A-02 BBMST / Scarf_unif / Scarf_rho):")
    for s in stages:
        print(
            f"  q={s['q']:2d} k={s['k_full']:2d} | C2={s['C_t_scan_t2_to_k']['t=2']['C_t']['exact']:>10s} "
            f"| e2_ub={s['e2_naive_ub_q2_M2_over_2']['dec']:>9s} "
            f"| be_u={s['C_t_scan_t2_to_k']['t=2']['e_t_breakeven_vs_scarf_unif']['dec']:>9s} "
            f"| C2*e2_ub={s['C2_times_e2_naive_ub']['dec']} "
            f"| scf_u={s['Scarf_unif']['dec']} | scf_r={s['Scarf_rho']['dec']} "
            f"| r_BB={s['ratio_C2_e2_naive_to_BBMST']['dec']} "
            f"| r_u={s['ratio_C2_e2_naive_to_Scarf_unif']['dec']} "
            f"| D_need/q*mu_u={s['diag_ratio_needed_over_q_mu_unif_hi']['dec']} "
            f"| D_need/q*mu_r={s['diag_ratio_needed_over_q_mu_rho_hi']['dec']}"
        )
    print(f"first_q_naive_e2_beats_BBMST = {first_q_naive_e2_beats_bbmst}")
    print(f"first_q_naive_e2_beats_Scarf_unif = {first_q_naive_e2_beats_unif}")
    print(f"first_q_naive_e2_beats_Scarf_rho = {first_q_naive_e2_beats_rho}")
    print(f"first_q_illustrative_diag_q_mu_unif_hi_beats_Scarf_unif = {first_q_diag_unif_hi_beats_unif}")
    print(f"first_q_illustrative_diag_q_mu_rho_hi_beats_Scarf_rho = {first_q_diag_rho_hi_beats_rho}")


if __name__ == "__main__":
    main()
