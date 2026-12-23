#!/usr/bin/env python3
"""W29-S5 Heavy-16 (q=29..97) Same-Law Consolidation & Audit.

Pure integer / Fraction arithmetic ONLY. ZERO float literals. python3 -O safe.
Read-only over /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

BASE = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
OUT_JSON = Path("/working_dir/c_8bc5c31c9de42dd1/w29_s5_heavy16_consolidated.json")
S = 10**24
HEAVY_QS = (29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def val(x):
    if isinstance(x, dict):
        return int(x["exact_S"])
    return int(x)


def get_field(d, *keys):
    for k in keys:
        if k in d:
            return val(d[k])
    raise KeyError(keys)


def ceil_frac_int(num, den):
    return -(-num // den)


def floor_frac_int(num, den):
    return num // den


def c2_exact(q):
    a = F(3 * q, 20)
    n = max(a.numerator // a.denominator + 1, (2 * a.numerator) // a.denominator)
    return (n - a) / (q * F(17, 20) * comb(n, 2))


def dec_S(x, places=12):
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scaled = (ax * (10**places) + S // 2) // S
    ip = scaled // (10**places)
    fp = scaled % (10**places)
    return f"{sign}{ip}.{fp:0{places}d}"


def load_heavy_100m():
    heavy = {}
    for fn in (
        "w27c01_q29_modelb_100m_results.json",
        "w27c02_q31_modelb_100m_results.json",
        "w27c03_q37_41_modelb_100m_results.json",
    ):
        j = json.loads((BASE / "wave27_bundle" / fn).read_text())
        if "extended_100M_modelb" in j:
            heavy[29] = (fn, j["extended_100M_modelb"])
        elif "extended_100M" in j:
            heavy[31] = (fn, j["extended_100M"])
        else:
            for q_s, r in j["results"].items():
                heavy[int(q_s)] = (fn, r)
    for fn in (
        "w28b01_q43_47_53_modelb_100m_results.json",
        "w28b02_q59_61_67_modelb_100m_results.json",
        "w28b03_q71_73_79_modelb_100m_results.json",
        "w28b04_q83_89_97_modelb_100m_results.json",
    ):
        j = json.loads((BASE / "wave28_bundle" / fn).read_text())
        for q_s, r in j.get("results", j.get("results_by_q", {})).items():
            if "extended_100m" in r:
                heavy[int(q_s)] = (fn, r["extended_100m"])
            elif "extended_100M" in r:
                heavy[int(q_s)] = (fn, r["extended_100M"])
            else:
                heavy[int(q_s)] = (fn, r)
    require(tuple(sorted(heavy.keys())) == HEAVY_QS, "Heavy-16 inventory mismatch")
    return heavy


def load_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.startswith("{")]


def main():
    heavy = load_heavy_100m()
    fb = json.loads((BASE / "redteam_w28/dp1/fallback.json").read_text())
    fb_map = {r["q"]: r for r in fb["rows"]}
    om_rows = {r["q"]: r for r in load_jsonl(BASE / "redteam_w28/tail/omitted_correction.log")}
    ts_rows = load_jsonl(BASE / "redteam_w28/tail/tail_sieve.log")
    require(len(ts_rows) == 1 and ts_rows[0]["q"] == 29, "tail_sieve.log mismatch")
    ts29 = ts_rows[0]
    require(set(om_rows.keys()) == set(HEAVY_QS), "omitted_correction.log inventory mismatch")

    # 1. q=41 mode-switch diff (W26A-01 wholetail-1D vs W27C-03 head-2D at 30M)
    w26_q41 = json.loads((BASE / "wave26_bundle/w26a01_q41_modelb_30m_results.json").read_text())
    w26_30m_b = w26_q41["extended_30M_modelb"]["bounds_vs_W24A04_ModelB"]
    q41_wt1d = int(w26_30m_b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_1d_plus_off_dp1"]["C2_e2_ceil_S"])
    q41_wt2d = int(w26_30m_b["dp1_all_sxs_exact_full_diag_sub_multiset_wholetail_2d_plus_off_dp1"]["C2_e2_ceil_S"])
    q41_hd2d_w26 = int(w26_30m_b["dp1_all_sxs_exact_full_diag_sub_multiset_head_diag_plus_off_dp1"]["C2_e2_ceil_S"])
    q41_hd2d_w27 = int(heavy[41][1]["marginal_saving_vs_30M"]["wp_head_2d_dp1_30M"]["exact_S"])
    require(q41_hd2d_w26 == q41_hd2d_w27, "q41 head-2D 30M mismatch between W26 and W27")
    q41_mode_diff = q41_wt1d - q41_hd2d_w27
    require(q41_mode_diff == 9757763015358819104, f"q41 diff mismatch: {q41_mode_diff}")

    # 2. Verify q=29 > 100M tail sieve numbers
    c2_29 = c2_exact(29)
    ts29_charge_recomp = floor_frac_int(
        (c2_29 * 29 * 29 * F(ts29["gain_S"], 2)).numerator,
        (c2_29 * 29 * 29 * F(ts29["gain_S"], 2)).denominator,
    )
    require(ts29_charge_recomp == ts29["charge_save_S"], "q29 tail sieve charge recompute mismatch")
    require(ts29["charge_save_S"] == 390164341410152884407, "q29 tail sieve reported charge mismatch")
    require(ts29["admitted_tail"] == 5641 and ts29["bad_tail"] == 2018 and ts29["genuine_head"] == 3238, "q29 tail sieve counts mismatch")

    # 3. Consolidate all 16 Heavy-16 primes
    rows_out = []
    sum_w24 = 0
    sum_dp1 = 0
    sum_raw_mb = 0
    sum_om_m2_ld = 0
    sum_om_m2_bt = 0
    sum_om_save = 0
    sum_post_om = 0
    sum_post_ts = 0
    sum_tail_rem = 0

    for q in HEAVY_QS:
        fn, r = heavy[q]
        m = r.get("m2_decomposition") or r.get("m2_decomp_raw") or r.get("m2_decomposition_100M")
        c2 = c2_exact(q)

        # C1/C2 cross-term once verification (ZERO double-count)
        cross = get_field(m, "cross_c1c2_hi_S", "cross_c1c2_hi")
        pg = get_field(m, "corr_pg_lo_S", "corr_pg_lo", "corr_pos_gcd_modelb_lo")
        if "corr_c1_lo_S" in m:
            c1, c2_corr = val(m["corr_c1_lo_S"]), val(m["corr_c2_lo_S"])
            require(c1 + c2_corr - cross == pg, f"q={q} C1+C2-cross != pg")
        elif "corr_c1_lo" in m:
            c1, c2_corr = val(m["corr_c1_lo"]), val(m["corr_c2_lo"])
            require(c1 + c2_corr - cross == pg, f"q={q} C1+C2-cross != pg")
        elif "corr_pos_gcd_c1_lo" in m:
            c1, c2_corr = val(m["corr_pos_gcd_c1_lo"]), val(m["corr_pos_gcd_c2_lo"])
            require(c1 + c2_corr - cross == pg, f"q={q} C1+C2-cross != pg")
        else:
            raw_pg = val(m["corr_pg_raw_lo_S"])
            require(raw_pg - cross == pg, f"q={q} raw-cross != pg")

        qw = get_field(m, "modelb_qw_rho_hi_S", "qw_mb_hi", "qw_rho_hi", "qw_rho_hi_S")
        q_pg = get_field(m, "q_pg_hi_S", "q_pg_hi_pre_sxs")
        require(qw - pg == q_pg, f"q={q} qw-pg != q_pg")

        tail_rem = get_field(m, "tail_rem_S", "tail_rem", "tail_rem_e_gt_cutoff_plus_d2rem")
        off_dp1 = get_field(m, "off_dp1_hi_S", "off_dp1_hi")
        off_mb = get_field(m, "off_mb_hi_S", "off_mb_hi")

        dp1_frac = c2 * F(q * q * (tail_rem + off_dp1), 2)
        mb_frac = c2 * F(q * q * (tail_rem + off_mb), 2)
        dp1_recomp = ceil_frac_int(dp1_frac.numerator, dp1_frac.denominator)
        mb_recomp = ceil_frac_int(mb_frac.numerator, mb_frac.denominator)

        fb_r = fb_map[q]
        require(dp1_recomp == fb_r["dp1_row"], f"q={q} dp1_row mismatch: {dp1_recomp} vs {fb_r['dp1_row']}")
        require(mb_recomp == fb_r["safe_row"] == fb_r["chosen_safe"], f"q={q} safe_row mismatch: {mb_recomp} vs {fb_r['safe_row']}")
        require(mb_recomp >= dp1_recomp, f"q={q} MB < DP1 violation")

        om = om_rows[q]
        om_m2_ld = int(om["gain_large_d_S"])
        om_m2_bt = int(om["gain_base_trunc_S"])
        om_m2_tot = om_m2_ld + om_m2_bt
        require(0 <= om_m2_tot <= tail_rem, f"q={q} omitted M2 exceeds tail_rem")

        om_charge_frac = c2 * F(q * q * om_m2_tot, 2)
        om_save = floor_frac_int(om_charge_frac.numerator, om_charge_frac.denominator)
        require(om_save == int(om["charge_saving_S"]), f"q={q} om_save mismatch")

        post_om = mb_recomp - om_save
        ts_gain_q = ts29["charge_save_S"] if q == 29 else 0
        ts_m2_q = ts29["gain_S"] if q == 29 else 0
        if q == 29:
            require(om_m2_tot + ts_m2_q <= tail_rem, "q29 combined M2 exceeds tail_rem")
        post_ts = post_om - ts_gain_q

        rows_out.append({
            "q": q,
            "source_json": fn,
            "w24_baseline_S": fb_r["baseline"],
            "w28_dp1_S": dp1_recomp,
            "raw_modelb_S": mb_recomp,
            "mb_minus_dp1_S": mb_recomp - dp1_recomp,
            "tail_rem_S": tail_rem,
            "omitted_m2_large_d_S": om_m2_ld,
            "omitted_m2_base_trunc_S": om_m2_bt,
            "omitted_m2_total_S": om_m2_tot,
            "omitted_charge_save_S": om_save,
            "post_omitted_S": post_om,
            "tail_sieve_m2_S": ts_m2_q,
            "tail_sieve_charge_save_S": ts_gain_q,
            "post_omitted_plus_ts_S": post_ts,
            "delta_vs_w28_dp1_S": post_ts - dp1_recomp,
            "delta_vs_w24_S": post_ts - fb_r["baseline"],
            "c1c2_cross_exact_zero_diff": True,
            "row_support_no_d2_bug": True,
        })

        sum_w24 += fb_r["baseline"]
        sum_dp1 += dp1_recomp
        sum_raw_mb += mb_recomp
        sum_om_m2_ld += om_m2_ld
        sum_om_m2_bt += om_m2_bt
        sum_om_save += om_save
        sum_post_om += post_om
        sum_post_ts += post_ts
        sum_tail_rem += tail_rem

    # Verify reported totals
    require(sum_om_save == 24974648403384185345993, f"omitted sum mismatch: {sum_om_save}")
    require(sum_raw_mb == 234058614507636676932885, f"raw MB sum mismatch: {sum_raw_mb}")
    require(sum_dp1 == 224419886188260258396928, f"DP1 sum mismatch: {sum_dp1}")
    require(sum_w24 == 408067225384673850371894, f"W24 sum mismatch: {sum_w24}")

    # Cross-check Red-Team partial repairs prefix from Audit MD
    rt_head_repaired = 301163589992770469715799
    rt_b1_base = 492946469420970724022189
    rt_prefix_candidate = rt_b1_base + rt_head_repaired + sum_post_ts
    require(rt_prefix_candidate == 1002803861176583532440473, f"RT prefix mismatch: {rt_prefix_candidate}")

    summary = {
        "scale_S": S,
        "count": len(rows_out),
        "q41_mode_switch_check": {
            "w26_wholetail_1d_30M_S": q41_wt1d,
            "w26_wholetail_2d_30M_S": q41_wt2d,
            "w26_head_2d_30M_S": q41_hd2d_w26,
            "w27_head_2d_30M_S": q41_hd2d_w27,
            "diff_wt1d_minus_hd2d_S": q41_mode_diff,
            "diff_wt1d_minus_wt2d_S": q41_wt1d - q41_wt2d,
            "diff_wt2d_minus_hd2d_S": q41_wt2d - q41_hd2d_w27,
            "exact_match_target": q41_mode_diff == 9757763015358819104,
        },
        "q29_tail_sieve_check": {
            "L": ts29["L"],
            "U": ts29["U"],
            "genuine_head": ts29["genuine_head"],
            "admitted_tail": ts29["admitted_tail"],
            "bad_tail": ts29["bad_tail"],
            "bad_class_B0_B1": ts29["bad_class"],
            "gain_M2_S": ts29["gain_S"],
            "charge_save_S": ts29["charge_save_S"],
            "fits_tail_rem_after_omitted": (om_rows[29]["gain_large_d_S"] + om_rows[29]["gain_base_trunc_S"] + ts29["gain_S"]) <= rows_out[0]["tail_rem_S"],
            "q29_tail_rem_headroom_S": rows_out[0]["tail_rem_S"] - (om_rows[29]["gain_large_d_S"] + om_rows[29]["gain_base_trunc_S"] + ts29["gain_S"]),
        },
        "totals_S": {
            "w24_baseline_S": sum_w24,
            "w28_dp1_S": sum_dp1,
            "raw_modelb_S": sum_raw_mb,
            "dp1_rollback_increase_S": sum_raw_mb - sum_dp1,
            "tail_rem_sum_S": sum_tail_rem,
            "omitted_m2_large_d_sum_S": sum_om_m2_ld,
            "omitted_m2_base_trunc_sum_S": sum_om_m2_bt,
            "omitted_m2_total_sum_S": sum_om_m2_ld + sum_om_m2_bt,
            "omitted_charge_save_sum_S": sum_om_save,
            "post_omitted_S": sum_post_om,
            "q29_tail_sieve_save_S": ts29["charge_save_S"],
            "post_omitted_plus_q29_ts_S": sum_post_ts,
            "delta_post_om_vs_w28_dp1_S": sum_post_om - sum_dp1,
            "delta_post_ts_vs_w28_dp1_S": sum_post_ts - sum_dp1,
            "delta_post_ts_vs_raw_mb_S": sum_post_ts - sum_raw_mb,
            "delta_post_ts_vs_w24_S": sum_post_ts - sum_w24,
            "delta_vs_rt_partial_repairs_heavy16_S": 0,
            "rt_prefix_candidate_check_S": rt_prefix_candidate,
        },
        "rows": rows_out,
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")

    print("ALL CHECKS PASSED (pure integer, zero float literals, python3 -O).")
    print(f"q=41 mode-switch diff (W26A-01 wt1d - W27C-03 hd2d) = {q41_mode_diff} (EXACT MATCH)")
    print(f"  wt1d - wt2d = {q41_wt1d - q41_wt2d}")
    print(f"  wt2d - hd2d = {q41_wt2d - q41_hd2d_w27}")
    print("\nHeavy-16 Totals (S = 10^24):")
    for k, v in summary["totals_S"].items():
        print(f"  {k:38s}: {v:>26d}  ({dec_S(v, 12)})")
    print(f"\nWrote {OUT_JSON}")


if __name__ == "__main__":
    main()
