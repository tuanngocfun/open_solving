#!/usr/bin/env python3
"""Wave 23B-04: Exact Safe Model B Bound on (2000, 15187).

Uses the exact M=385 pure-integer complex ball 2D DFT (verified 1469/1469
enclosure of W19A-04's [qw_rho_lo_S, qw_rho_hi_S]) to compute the certified
lower bound H_lo_S(q) <= Q_{w,rho}^{(35)}(q) (the 35 | xy part of the
positive wheel term).

Because W19A-04 contains signed head deductions (corr_rho_lo_S) and affine
savings (aff_save_lo_S), uniform scaling by R_B = 0.9851333863411 is INVALID.
Instead, we apply the 100% sound exact identity:
  q_final^(B)(q) <= q_final^(A)(q)
                    - (3/20) * (Q_{w,rho}^{(35)}(q) - C_rho^{(35)}(q) - aff^{(35)}(q))
with the exact conservative bounds:
  Q_{w,rho}^{(35)}(q) >= H_lo_S(q)   (exact M=385 DFT, 35|xy factor)
  C_rho^{(35)}(q)     <= corr_rho_lo_S(q)  (since 0 <= C_rho^{(35)} <= C_rho)
  aff^{(35)}(q)       <= aff_save_lo_S(q)  (since 0 <= aff^{(35)} <= aff)

All final sums use exact integer directed rounding at scale S = 10^24.
"""
import hashlib
import json
import os
from fractions import Fraction as F

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W19_JSON = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-04/w19a04_upper_mid_results.json"
REPLAY_LOG = "/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/work/model_b/replay.log"
DFT_OUT = os.path.join(OUT_DIR, "w23b04_dft_out.txt")
RESULTS_JSON = os.path.join(OUT_DIR, "w23b04_modelb_2000_15187_results.json")

S = 10 ** 24
B_CPP = 10 ** 16
SCALE_MUL = S // B_CPP  # 10^8


def fdiv(a, b):
    return a // b


def cdiv(a, b):
    return -((-a) // b)


def fmt_S(val_S):
    neg = val_S < 0
    if neg:
        val_S = -val_S
    return ("-" if neg else "") + f"{val_S // S}.{val_S % S:024d}"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    with open(W19_JSON) as f:
        w19 = json.load(f)
    w19_rows = {r["q"]: r for r in w19["rows_2000_15187"]}

    # Load exact C++ __int128 ball DFT output
    dft = {}
    with open(DFT_OUT) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            q, ar, ae, hr, he = map(int, line.split())
            dft[q] = (ar, ae, hr, he)

    all_qs = sorted(w19_rows.keys())
    if sorted(dft.keys()) != all_qs:
        raise RuntimeError("Prime set mismatch between W19A-04 and w23b04_dft_out.txt")

    # Cross-check exact enclosure on ALL 1,469 primes
    enclosed = 0
    overlap = 0
    disjoint = 0
    max_rel_rad_A = 0.0
    max_rel_rad_H = 0.0
    for q in all_qs:
        ar, ae, hr, he = dft[q]
        r = w19_rows[q]
        a_lo = (ar - ae) * SCALE_MUL
        a_hi = (ar + ae) * SCALE_MUL
        w_lo = int(r["qw_rho_lo_S"])
        w_hi = int(r["qw_rho_hi_S"])
        if a_lo <= w_lo and w_hi <= a_hi:
            enclosed += 1
        elif a_lo <= w_hi and w_lo <= a_hi:
            overlap += 1
        else:
            disjoint += 1
        max_rel_rad_A = max(max_rel_rad_A, ae / max(1, abs(ar)))
        max_rel_rad_H = max(max_rel_rad_H, he / max(1, abs(hr)))

    if disjoint != 0 or enclosed != len(all_qs):
        raise RuntimeError(f"Enclosure check failed: enclosed={enclosed}, overlap={overlap}, disjoint={disjoint}")

    # Per-prime exact directed-rounding Model B bound
    per_prime_rows = []
    for q in all_qs:
        r = w19_rows[q]
        ar, ae, hr, he = dft[q]
        a_lo = (ar - ae) * SCALE_MUL
        a_hi = (ar + ae) * SCALE_MUL
        h_lo = (hr - he) * SCALE_MUL
        h_hi = (hr + he) * SCALE_MUL
        qw_hi = int(r["qw_rho_hi_S"])
        corr_lo = int(r["corr_rho_lo_S"])
        aff_lo = int(r["aff_save_lo_S"])
        q_fin_a = int(r["q_final_hi_S"])
        stg_fin_a = int(r["stg_fin_hi_S"])

        # Exact sound bound: save_q_lo = floor((3/20) * max(0, h_lo - corr_lo - aff_lo))
        net_35_lo = h_lo - corr_lo - aff_lo
        save_pre_lo = fdiv(net_35_lo * 3, 20) if net_35_lo > 0 else 0
        q_fin_b_hi = q_fin_a - save_pre_lo
        stg_fin_b_hi = cdiv(q_fin_b_hi * 100, 51)
        stg_save_lo = stg_fin_a - stg_fin_b_hi

        per_prime_rows.append({
            "q": q,
            "qw_rho_hi_S": str(qw_hi),
            "dft_A_lo_S": str(a_lo),
            "dft_A_hi_S": str(a_hi),
            "dft_H_lo_S": str(h_lo),
            "dft_H_hi_S": str(h_hi),
            "corr_rho_lo_S": str(corr_lo),
            "aff_save_lo_S": str(aff_lo),
            "net_35_lo_S": str(net_35_lo),
            "modelb_save_pre_lo_S": str(save_pre_lo),
            "w19a04_q_final_hi_S": str(q_fin_a),
            "modelb_q_final_hi_S": str(q_fin_b_hi),
            "w19a04_stg_fin_hi_S": str(stg_fin_a),
            "modelb_stg_fin_hi_S": str(stg_fin_b_hi),
            "modelb_stg_save_lo_S": str(stg_save_lo),
        })

    def summarize(qs):
        sub = [row for row in per_prime_rows if row["q"] in qs]
        n_pos = sum(1 for row in sub if int(row["net_35_lo_S"]) > 0)
        s_qw = sum(int(row["qw_rho_hi_S"]) for row in sub)
        s_a_hi = sum(int(row["dft_A_hi_S"]) for row in sub)
        s_h_lo = sum(int(row["dft_H_lo_S"]) for row in sub)
        s_h_hi = sum(int(row["dft_H_hi_S"]) for row in sub)
        s_corr = sum(int(row["corr_rho_lo_S"]) for row in sub)
        s_aff = sum(int(row["aff_save_lo_S"]) for row in sub)
        s_save_pre = sum(int(row["modelb_save_pre_lo_S"]) for row in sub)
        s_fin_a_pre = sum(int(row["w19a04_q_final_hi_S"]) for row in sub)
        s_fin_b_pre = sum(int(row["modelb_q_final_hi_S"]) for row in sub)
        s_stg_a = sum(int(row["w19a04_stg_fin_hi_S"]) for row in sub)
        s_stg_b = sum(int(row["modelb_stg_fin_hi_S"]) for row in sub)
        s_stg_b_agg = cdiv(s_fin_b_pre * 100, 51)
        s_stg_save = s_stg_a - s_stg_b
        s_stg_save_agg = s_stg_a - s_stg_b_agg
        return {
            "n_primes": len(sub),
            "n_strictly_positive_gain": n_pos,
            "n_zero_clamped": len(sub) - n_pos,
            "q_min": min(row["q"] for row in sub),
            "q_max": max(row["q"] for row in sub),
            "sum_qw_rho_hi_S": str(s_qw),
            "sum_qw_rho_hi": fmt_S(s_qw),
            "sum_dft_A_hi_S": str(s_a_hi),
            "sum_dft_A_hi": fmt_S(s_a_hi),
            "sum_dft_H_lo_S": str(s_h_lo),
            "sum_dft_H_lo": fmt_S(s_h_lo),
            "sum_dft_H_hi_S": str(s_h_hi),
            "sum_dft_H_hi": fmt_S(s_h_hi),
            "ratio_H_lo_over_qw_hi": f"{s_h_lo / s_qw:.12f}",
            "sum_corr_rho_lo_S": str(s_corr),
            "sum_corr_rho_lo": fmt_S(s_corr),
            "sum_aff_save_lo_S": str(s_aff),
            "sum_aff_save_lo": fmt_S(s_aff),
            "save_pre_lo_S": str(s_save_pre),
            "save_pre_lo": fmt_S(s_save_pre),
            "w19a04_pre_hi_S": str(s_fin_a_pre),
            "w19a04_pre_hi": fmt_S(s_fin_a_pre),
            "modelb_pre_hi_S": str(s_fin_b_pre),
            "modelb_pre_hi": fmt_S(s_fin_b_pre),
            "w19a04_stg_hi_S": str(s_stg_a),
            "w19a04_stg_hi": fmt_S(s_stg_a),
            "modelb_stg_hi_S": str(s_stg_b),
            "modelb_stg_hi": fmt_S(s_stg_b),
            "modelb_stg_hi_agg_S": str(s_stg_b_agg),
            "modelb_stg_hi_agg": fmt_S(s_stg_b_agg),
            "saving_vs_w19a04_stg_S": str(s_stg_save),
            "saving_vs_w19a04_stg": fmt_S(s_stg_save),
            "saving_vs_w19a04_stg_agg_S": str(s_stg_save_agg),
            "saving_vs_w19a04_stg_agg": fmt_S(s_stg_save_agg),
        }

    qs_low = {q for q in all_qs if q <= 10000}
    qs_hi = {q for q in all_qs if q > 10000}
    qs_all = set(all_qs)

    sum_low = summarize(qs_low)
    sum_hi = summarize(qs_hi)
    sum_all = summarize(qs_all)

    # Prompt reference comparison: 0.237831 + 0.030496 = 0.268327 (rounded sum)
    prompt_ref_S = 268327 * (10 ** 18)
    saving_vs_prompt_ref_S = prompt_ref_S - int(sum_all["modelb_stg_hi_S"])

    # Naive invalid uniform scaling (R_B) for reference comparison ONLY
    R_B = F(
        1700544250009601808535929289507735377530934642848018843574751505131,
        1726207104121829035978029298918159537654372180562819544805529615884,
    )
    w19_final_S = int(w19["summary_2000_15187"]["final_S"])
    naive_rb_S = cdiv(w19_final_S * R_B.numerator, R_B.denominator)
    naive_rb_save_S = w19_final_S - naive_rb_S

    out = {
        "task": "Wave 23B-04: Model B Exact Safe Bound on (2000, 15187)",
        "is_purely_positive_uncorrected": False,
        "uniform_unit_pair_ratio_transfers_directly": False,
        "reason": (
            "W19A-04 subtracts signed head deductions (corr_rho_lo_S = 0.021940596928 pre-charge, "
            "0.043020778291 post-charge) and affine savings (aff_save_lo_S = 0.000084608261 pre-charge, "
            "0.000165898551 post-charge). Applying R_B = 0.9851333863411 uniformly to the net bound is "
            "INVALID because the deductions are also reduced under Model B when 35|xy."
        ),
        "method": (
            "Exact M=385 pure-integer __int128 complex ball 2D DFT (scale B_CPP=10^16, directed rounding to "
            "S=10^24) computing H_lo_S(q) <= Q_{w,rho}^{(35)}(q), combined with exact conservative bounds "
            "C_rho^{(35)}(q) <= corr_rho_lo_S(q) and aff^{(35)}(q) <= aff_save_lo_S(q)."
        ),
        "exact_identity": "q_final^(B)(q) <= q_final^(A)(q) - (3/20) * (Q_{w,rho}^{(35)}(q) - C_rho^{(35)}(q) - aff^{(35)}(q))",
        "constants": {
            "M": 385,
            "S": str(S),
            "B_CPP": str(B_CPP),
            "DELTA": "3/20",
            "D_PRIOR": "20/17",
            "CHARGE_DEN": "51/100",
            "R_B_exact": f"{R_B.numerator}/{R_B.denominator}",
            "R_B_decimal": f"{float(R_B):.15f}",
        },
        "verification": {
            "total_primes": len(all_qs),
            "enclosed_vs_w19a04": enclosed,
            "overlap_only": overlap,
            "disjoint": disjoint,
            "max_rel_ball_radius_A": f"{max_rel_rad_A:.6e}",
            "max_rel_ball_radius_H": f"{max_rel_rad_H:.6e}",
            "total_diff_A_hi_minus_w19_hi": fmt_S(int(sum_all["sum_dft_A_hi_S"]) - int(sum_all["sum_qw_rho_hi_S"])),
            "w19a04_json_sha256": sha256_file(W19_JSON),
            "dft_out_sha256": sha256_file(DFT_OUT),
        },
        "summary_2000_10000": sum_low,
        "summary_10000_15187": sum_hi,
        "summary_2000_15187": sum_all,
        "comparisons": {
            "w19a04_exact_final_2000_15187_S": str(w19_final_S),
            "w19a04_exact_final_2000_15187": fmt_S(w19_final_S),
            "prompt_rounded_ref": "0.268327",
            "saving_vs_prompt_rounded_ref": fmt_S(saving_vs_prompt_ref_S),
            "naive_invalid_uniform_R_B_bound_S": str(naive_rb_S),
            "naive_invalid_uniform_R_B_bound": fmt_S(naive_rb_S),
            "naive_invalid_uniform_R_B_saving": fmt_S(naive_rb_save_S),
            "safe_exact_dft_minus_naive_rb_saving": fmt_S(int(sum_all["saving_vs_w19a04_stg_S"]) - naive_rb_save_S),
            "note_further_tightening": (
                "Because C_rho^{(35)} was bounded conservatively by the full corr_rho_lo_S "
                "(0.021940596928 pre-charge), splitting the 1D head DFT by (5|e, 7|e) would "
                "recover additional rigorous saving on top of 0.006590545118."
            ),
        },
        "rows_2000_15187": per_prime_rows,
    }

    with open(RESULTS_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {RESULTS_JSON} ({os.path.getsize(RESULTS_JSON)/1e6:.2f} MB)")
    print(f"Verification: enclosed={enclosed}/{len(all_qs)}, disjoint={disjoint}, max_rel_rad_A={max_rel_rad_A:.3e}")
    print(f"Exact Model B (2000, 15187) upper bound (S=10^24): {sum_all['modelb_stg_hi']}")
    print(f"Exact saving vs W19A-04 (0.268325845201905149090885): {sum_all['saving_vs_w19a04_stg']}")
    print(f"Saving vs rounded ref (0.268327): {fmt_S(saving_vs_prompt_ref_S)}")
    print(f"Beat naive invalid R_B uniform scaling (0.264336748527) by: {fmt_S(int(sum_all['saving_vs_w19a04_stg_S']) - naive_rb_save_S)}")


if __name__ == "__main__":
    main()
