#!/usr/bin/env python3
"""Build Wave 24C-02 certified JSON from pure-integer __int128 C++ 1D head DFT split."""
import hashlib
import json
import os

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W23_JSON = "/working_dir/c_7335db7a2a867720/w23b04_modelb_2000_15187_results.json"
W19_JSON = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-04/w19a04_upper_mid_results.json"
DFT_OUT = os.path.join(OUT_DIR, "w24c02_head_dft_6000_15187_out.txt")
RESULTS_JSON = os.path.join(OUT_DIR, "w24c02_head_dft_6000_15187_results.json")

S = 10 ** 24
B_CPP = 10 ** 16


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
    with open(W23_JSON) as f:
        w23 = json.load(f)
    w23_rows = {r["q"]: r for r in w23["rows_2000_15187"] if r["q"] > 6000}

    with open(W19_JSON) as f:
        w19 = json.load(f)
    w19_rows = {r["q"]: r for r in w19["rows_2000_15187"] if r["q"] > 6000}

    dft = {}
    with open(DFT_OUT) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            q = int(parts[0])
            c_lo, c_hi, c35_lo, c35_hi = map(int, parts[1:5])
            n_bad, n_divs = map(int, parts[5:7])
            dft[q] = (c_lo, c_hi, c35_lo, c35_hi, n_bad, n_divs)

    all_qs = sorted(w23_rows.keys())
    if sorted(dft.keys()) != all_qs:
        raise RuntimeError("Prime set mismatch between W23B-04 (q>6000) and C++ DFT output")

    enclosed_w19 = 0
    above_w19_lo = 0
    below_w19_lo = 0
    max_bad_diff = 0
    max_rel_width_full_num = 0
    max_rel_width_full_den = 1
    max_rel_width_35_num = 0
    max_rel_width_35_den = 1

    per_prime_rows = []
    for q in all_qs:
        c_lo, c_hi, c35_lo, c35_hi, n_bad, n_divs = dft[q]
        r23 = w23_rows[q]
        r19 = w19_rows[q]

        corr_w19_lo = int(r23["corr_rho_lo_S"])
        if c_lo <= corr_w19_lo <= c_hi:
            enclosed_w19 += 1
        elif corr_w19_lo < c_lo:
            below_w19_lo += 1
        else:
            above_w19_lo += 1
            diff = corr_w19_lo - c_hi
            if diff > max_bad_diff:
                max_bad_diff = diff

        if c_hi > 0:
            w_f = c_hi - c_lo
            if w_f * max_rel_width_full_den > max_rel_width_full_num * c_hi:
                max_rel_width_full_num = w_f
                max_rel_width_full_den = c_hi
        if c35_hi > 0:
            w_35 = c35_hi - c35_lo
            if w_35 * max_rel_width_35_den > max_rel_width_35_num * c35_hi:
                max_rel_width_35_num = w_35
                max_rel_width_35_den = c35_hi

        h_lo = int(r23["dft_H_lo_S"])
        aff_lo = int(r23["aff_save_lo_S"])
        q_fin_a = int(r23["w19a04_q_final_hi_S"])
        stg_fin_a = int(r23["w19a04_stg_fin_hi_S"])
        w23_q_fin_b = int(r23["modelb_q_final_hi_S"])
        w23_stg_fin_b = int(r23["modelb_stg_fin_hi_S"])
        w23_save_pre = int(r23["modelb_save_pre_lo_S"])
        w23_stg_save = int(r23["modelb_stg_save_lo_S"])

        # Exact sound bound with (5|e, 7|e) split upper bound C_rho_35_hi_S
        net_35_lo_new = h_lo - c35_hi - aff_lo
        save_pre_lo_new = fdiv(net_35_lo_new * 3, 20) if net_35_lo_new > 0 else 0
        q_fin_b_new = q_fin_a - save_pre_lo_new
        stg_fin_b_new = cdiv(q_fin_b_new * 100, 51)
        stg_save_total = stg_fin_a - stg_fin_b_new
        add_save_pre = save_pre_lo_new - w23_save_pre
        add_stg_save = w23_stg_fin_b - stg_fin_b_new

        per_prime_rows.append({
            "q": q,
            "dft_H_lo_S": str(h_lo),
            "corr_rho_w19_lo_S": str(corr_w19_lo),
            "C_rho_lo_S": str(c_lo),
            "C_rho_hi_S": str(c_hi),
            "C_rho_35_lo_S": str(c35_lo),
            "C_rho_35_hi_S": str(c35_hi),
            "aff_save_lo_S": str(aff_lo),
            "net_35_lo_new_S": str(net_35_lo_new),
            "save_pre_lo_new_S": str(save_pre_lo_new),
            "w19a04_q_final_hi_S": str(q_fin_a),
            "w23b04_q_final_hi_S": str(w23_q_fin_b),
            "w24c02_q_final_hi_S": str(q_fin_b_new),
            "w19a04_stg_fin_hi_S": str(stg_fin_a),
            "w23b04_stg_fin_hi_S": str(w23_stg_fin_b),
            "w24c02_stg_fin_hi_S": str(stg_fin_b_new),
            "w23b04_stg_save_lo_S": str(w23_stg_save),
            "w24c02_stg_save_lo_S": str(stg_save_total),
            "add_save_pre_vs_w23b04_S": str(add_save_pre),
            "add_stg_save_vs_w23b04_S": str(add_stg_save),
            "n_bad_orders": n_bad,
            "n_divs": n_divs,
        })

    def summarize(qs):
        sub = [row for row in per_prime_rows if row["q"] in qs]
        s_h_lo = sum(int(row["dft_H_lo_S"]) for row in sub)
        s_corr_w19 = sum(int(row["corr_rho_w19_lo_S"]) for row in sub)
        s_c_lo = sum(int(row["C_rho_lo_S"]) for row in sub)
        s_c_hi = sum(int(row["C_rho_hi_S"]) for row in sub)
        s_c35_lo = sum(int(row["C_rho_35_lo_S"]) for row in sub)
        s_c35_hi = sum(int(row["C_rho_35_hi_S"]) for row in sub)
        s_aff = sum(int(row["aff_save_lo_S"]) for row in sub)
        s_save_pre_new = sum(int(row["save_pre_lo_new_S"]) for row in sub)
        s_fin_a_pre = sum(int(row["w19a04_q_final_hi_S"]) for row in sub)
        s_fin_23_pre = sum(int(row["w23b04_q_final_hi_S"]) for row in sub)
        s_fin_24_pre = sum(int(row["w24c02_q_final_hi_S"]) for row in sub)
        s_stg_a = sum(int(row["w19a04_stg_fin_hi_S"]) for row in sub)
        s_stg_23 = sum(int(row["w23b04_stg_fin_hi_S"]) for row in sub)
        s_stg_24 = sum(int(row["w24c02_stg_fin_hi_S"]) for row in sub)
        s_stg_24_agg = cdiv(s_fin_24_pre * 100, 51)
        s_add_pre = s_fin_23_pre - s_fin_24_pre
        s_add_stg = s_stg_23 - s_stg_24
        s_tot_save_stg = s_stg_a - s_stg_24
        s_w23_save_stg = s_stg_a - s_stg_23
        s_c_red = s_corr_w19 - s_c35_hi
        return {
            "n_primes": len(sub),
            "q_min": min(row["q"] for row in sub),
            "q_max": max(row["q"] for row in sub),
            "sum_dft_H_lo_S": str(s_h_lo),
            "sum_dft_H_lo": fmt_S(s_h_lo),
            "sum_corr_rho_w19_lo_S": str(s_corr_w19),
            "sum_corr_rho_w19_lo": fmt_S(s_corr_w19),
            "sum_C_rho_lo_S": str(s_c_lo),
            "sum_C_rho_lo": fmt_S(s_c_lo),
            "sum_C_rho_hi_S": str(s_c_hi),
            "sum_C_rho_hi": fmt_S(s_c_hi),
            "sum_C_rho_35_lo_S": str(s_c35_lo),
            "sum_C_rho_35_lo": fmt_S(s_c35_lo),
            "sum_C_rho_35_hi_S": str(s_c35_hi),
            "sum_C_rho_35_hi": fmt_S(s_c35_hi),
            "corr_reduction_pre_S": str(s_c_red),
            "corr_reduction_pre": fmt_S(s_c_red),
            "sum_aff_save_lo_S": str(s_aff),
            "sum_aff_save_lo": fmt_S(s_aff),
            "save_pre_lo_new_S": str(s_save_pre_new),
            "save_pre_lo_new": fmt_S(s_save_pre_new),
            "w19a04_pre_hi_S": str(s_fin_a_pre),
            "w19a04_pre_hi": fmt_S(s_fin_a_pre),
            "w23b04_pre_hi_S": str(s_fin_23_pre),
            "w23b04_pre_hi": fmt_S(s_fin_23_pre),
            "w24c02_pre_hi_S": str(s_fin_24_pre),
            "w24c02_pre_hi": fmt_S(s_fin_24_pre),
            "w19a04_stg_hi_S": str(s_stg_a),
            "w19a04_stg_hi": fmt_S(s_stg_a),
            "w23b04_stg_hi_S": str(s_stg_23),
            "w23b04_stg_hi": fmt_S(s_stg_23),
            "w24c02_stg_hi_S": str(s_stg_24),
            "w24c02_stg_hi": fmt_S(s_stg_24),
            "w24c02_stg_hi_agg_S": str(s_stg_24_agg),
            "w24c02_stg_hi_agg": fmt_S(s_stg_24_agg),
            "w23b04_saving_vs_w19a04_stg_S": str(s_w23_save_stg),
            "w23b04_saving_vs_w19a04_stg": fmt_S(s_w23_save_stg),
            "w24c02_saving_vs_w19a04_stg_S": str(s_tot_save_stg),
            "w24c02_saving_vs_w19a04_stg": fmt_S(s_tot_save_stg),
            "add_saving_vs_w23b04_pre_S": str(s_add_pre),
            "add_saving_vs_w23b04_pre": fmt_S(s_add_pre),
            "add_saving_vs_w23b04_stg_S": str(s_add_stg),
            "add_saving_vs_w23b04_stg": fmt_S(s_add_stg),
        }

    qs_low = {q for q in all_qs if q <= 10000}
    qs_hi = {q for q in all_qs if q > 10000}
    qs_all = set(all_qs)

    sum_low = summarize(qs_low)
    sum_hi = summarize(qs_hi)
    sum_all = summarize(qs_all)

    # Full (2000, 15187) combined: W23B-04 on (2000, 6000] + W24C-02 on (6000, 15187)
    w23_2000_6000_stg = sum(int(r["modelb_stg_fin_hi_S"]) for r in w23["rows_2000_15187"] if r["q"] <= 6000)
    w23_2000_15187_stg = int(w23["summary_2000_15187"]["modelb_stg_hi_S"])
    w24_2000_15187_stg = w23_2000_6000_stg + int(sum_all["w24c02_stg_hi_S"])

    # Exact integer ratio strings (zero floats)
    def fmt_ratio(num, den, digits=12):
        sc = 10 ** digits
        val = (num * sc) // den
        return f"{val // sc}.{val % sc:0{digits}d}"

    max_rel_full_str = fmt_ratio(max_rel_width_full_num, max_rel_width_full_den, 12)
    max_rel_35_str = fmt_ratio(max_rel_width_35_num, max_rel_width_35_den, 12)
    c35_over_full_str = fmt_ratio(int(sum_all["sum_C_rho_35_hi_S"]), int(sum_all["sum_C_rho_hi_S"]), 12)

    out = {
        "task": "Wave 24C-02: Exact 1D Head DFT (5|e, 7|e) Split on (6000, 15187) for Model B",
        "method": (
            "Pure-integer __int128 C++ (ZERO floats) exact M=385 complex ball 1D head DFT "
            "(scale B_CPP=10^16, directed rounding to S=10^24) splitting both bad orders x_{d,u,s} "
            "and full 1D DFT M_{d,u,s} by s = (5|e, 7|e) in {0,1}^2 and keeping only pairs with (s|t) == 3."
        ),
        "exact_identity": "q_final^(B)(q) <= q_final^(A)(q) - (3/20) * (H_lo(q) - C_rho^{(35)}_hi(q) - aff_lo(q))",
        "constants": {
            "M": 385,
            "S": str(S),
            "B_CPP": str(B_CPP),
            "E_CUT": 5000000,
            "DMAX": 500,
            "DELTA": "3/20",
            "D_PRIOR": "20/17",
            "CHARGE_DEN": "51/100",
        },
        "verification": {
            "total_primes": len(all_qs),
            "enclosed_w19a04_corr_rho_lo": enclosed_w19,
            "w19a04_corr_rho_lo_below_C_rho_lo": below_w19_lo,
            "w19a04_corr_rho_lo_above_C_rho_hi": above_w19_lo,
            "max_above_w19_diff_S": str(max_bad_diff),
            "max_rel_width_C_rho_full": max_rel_full_str,
            "max_rel_width_C_rho_35": max_rel_35_str,
            "ratio_C_rho_35_hi_over_C_rho_hi": c35_over_full_str,
            "w23b04_json_sha256": sha256_file(W23_JSON),
            "dft_out_sha256": sha256_file(DFT_OUT),
        },
        "summary_6000_10000": sum_low,
        "summary_10000_15187": sum_hi,
        "summary_6000_15187": sum_all,
        "combined_2000_15187": {
            "w23b04_stg_hi_2000_15187_S": str(w23_2000_15187_stg),
            "w23b04_stg_hi_2000_15187": fmt_S(w23_2000_15187_stg),
            "w24c02_stg_hi_2000_15187_S": str(w24_2000_15187_stg),
            "w24c02_stg_hi_2000_15187": fmt_S(w24_2000_15187_stg),
            "add_saving_vs_w23b04_stg_S": str(w23_2000_15187_stg - w24_2000_15187_stg),
            "add_saving_vs_w23b04_stg": fmt_S(w23_2000_15187_stg - w24_2000_15187_stg),
        },
        "rows_6000_15187": per_prime_rows,
    }

    with open(RESULTS_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print(f"Wrote {RESULTS_JSON} ({os.path.getsize(RESULTS_JSON)/1e6:.2f} MB)")
    print(f"Verification ({len(all_qs)} primes): enclosed={enclosed_w19}, below={below_w19_lo}, above={above_w19_lo}")
    print(f"  max_rel_width C_rho_full={max_rel_full_str}, C_rho_35={max_rel_35_str}")
    print(f"  sum C_rho_w19_lo:  {sum_all['sum_corr_rho_w19_lo']}")
    print(f"  sum C_rho_full_lo: {sum_all['sum_C_rho_lo']}")
    print(f"  sum C_rho_full_hi: {sum_all['sum_C_rho_hi']}")
    print(f"  sum C_rho_35_lo:   {sum_all['sum_C_rho_35_lo']}")
    print(f"  sum C_rho_35_hi:   {sum_all['sum_C_rho_35_hi']} (ratio vs full: {c35_over_full_str})")
    print(f"  corr reduction pre-charge: {sum_all['corr_reduction_pre']}")
    print(f"--- (6000, 15187) Model B post-charge ---")
    print(f"  W19A-04:            {sum_all['w19a04_stg_hi']}")
    print(f"  W23B-04:            {sum_all['w23b04_stg_hi']} (save vs W19: {sum_all['w23b04_saving_vs_w19a04_stg']})")
    print(f"  W24C-02:            {sum_all['w24c02_stg_hi']} (save vs W19: {sum_all['w24c02_saving_vs_w19a04_stg']})")
    print(f"  Add. save vs W23B-04: {sum_all['add_saving_vs_w23b04_stg']} (pre-charge: {sum_all['add_saving_vs_w23b04_pre']})")
    print(f"--- (2000, 15187) combined ---")
    print(f"  W23B-04: {out['combined_2000_15187']['w23b04_stg_hi_2000_15187']}")
    print(f"  W24C-02: {out['combined_2000_15187']['w24c02_stg_hi_2000_15187']}")


if __name__ == "__main__":
    main()
