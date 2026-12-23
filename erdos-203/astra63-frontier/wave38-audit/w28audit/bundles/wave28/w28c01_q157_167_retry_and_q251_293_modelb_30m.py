#!/usr/bin/env python3
"""Wave 28C-01: Model B-native 30M weighted C_2 * E[e_2] for:
  - Retry NO-GO primes from W27B-02 at DMAX=5000: q in [157, 167]
  - New slice [251, 293]: q in [251, 257, 263, 269, 271, 277, 281, 283, 293]

Exact pure-integer / fractions.Fraction arithmetic (0 floats, 0 bare asserts, python3 -O safe).
Uses joint {5, 7} D_{5,7}=20/17 block with w22c.compute_pos_gcd_correction_lo_fast_modelb
and deterministic Miller-Rabin (bases 2..37, exact < 3.317e24).
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from time import perf_counter
import hashlib
import json
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18_DIR = "/working_dir/c_f1747e554a7d588a/wave18_council"
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"
W22C01_DIR = "/working_dir/c_50968745d710d33f"
W25A02_DIR = "/working_dir/c_f3fe55c70c271870"

RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W24A01_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle/w24a01_verify_ab_rho_101_250_results.json"
W24A02_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave24_bundle/w24a02_verify_ab_rho_250_500_results.json"
W22C01_JSON = "/working_dir/c_50968745d710d33f/w22c01_modelb_exact_101_250_results.json"
W23B01_JSON = "/working_dir/c_602e86d6c48ff48b/w23b01_modelb_exact_250_500_results.json"
W27B02_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave27_bundle/w27b02_q137_167_modelb_30m_results.json"

for _p in (W17_DIR, W15B03_DIR, W18_DIR, W21A02_DIR, W22B02_DIR, W22C01_DIR, W25A02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w21a02_modelb_heavy16 as w21
import w22b02_q31_weighted_pilot as w22b
import w22c01_modelb_exact_101_250 as w22c
import w25a02_q31_modelb_30m as w25

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
RETRY_QS = [157, 167]
NEW_QS = [251, 257, 263, 269, 271, 277, 281, 283, 293]
TARGET_QS = RETRY_QS + NEW_QS

DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
M_WHEEL = 385            # 5 * 7 * 11
DMAX_DEFAULT = 5000
S_MAX_GLOBAL = 17        # 2^17 * 157 = 20.6M <= 30M < 2^18 * 157
T_MAX_GLOBAL = 11        # 3^11 * 167 = 29.6M <= 30M < 3^11 * 251
S = 10 ** 24
B = 10 ** 40
CUTOFF_EXTEND = 30_000_000

require = w25.require
sha256_file = w25.sha256_file
is_prime_det = w25.is_prime_det
v_p = w25.v_p
frac_str = w25.frac_str
frac_dec_str = w25.frac_dec_str
fmt_dec_S = w25.fmt_dec_S
pack_frac = w25.pack_frac
pack_S = w25.pack_S


def max_pow_leq(base, limit):
    e = 0
    val = 1
    while val * base <= limit:
        val *= base
        e += 1
    return e


def compute_head_joint57_mr(q, M, cutoff, d_max):
    """Exact Model B joint {5,7} D_{5,7}=20/17 head enumeration with deterministic MR."""
    delta_abd = defaultdict(F)
    h_odd_map = {1: F(1)}
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    tail_d_odd_orders = 0
    max_a_bad = 0
    max_b_bad = 0
    d_odd_set = set()

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        odd_w = F(1)
        if 5 in v or 7 in v:
            odd_w *= D_PRIOR
        for r, _ in fac:
            if r >= 11:
                odd_w *= D_PRIOR
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if not is_prime_det(p):
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                survivors.append((p, e, i, a, b, fac, odd_w))
        n_bad += k_bad
        if not k_bad:
            continue
        if a > max_a_bad:
            max_a_bad = a
        if b > max_b_bad:
            max_b_bad = b
        u_odd = e // ((1 << a) * (3 ** b))
        w = F(k_bad, u_odd) * odd_w
        dlist = w22c.odd_divisor_weights_modelb(fac, d_max)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        for d_odd, hd in dlist:
            delta_abd[(a, b, d_odd)] += w
            h_odd_map[d_odd] = hd
            d_odd_set.add(d_odd)

    return delta_abd, h_odd_map, sorted(d_odd_set), survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_odd_orders": tail_d_odd_orders,
        "max_a_bad": max_a_bad,
        "max_b_bad": max_b_bad,
    }


def compute_vq_excess_modelb_q(q, survivors, rho_map):
    """Exact Model B check of v_q >= 2 multiset excess: w_p = v_q * I_p vs I_p."""
    n_surv = len(survivors)
    vq_counts = Counter()
    exc_unif = F(0)
    exc_rho = F(0)
    exc_mb = F(0)
    for p, e, i, a, b, fac, odd_w in survivors:
        vq = v_p(e, q)
        vq_counts[vq] += 1
        if vq >= 2:
            mult = vq * (vq - 1)
            e_no_q = e // (q ** vq)
            p_unif = F(1, e_no_q * (q ** (2 * vq)))
            rho_g = rho_map[(min(a, 4), min(b, 2))]
            exc_unif += mult * p_unif
            exc_rho += mult * rho_g * p_unif
            exc_mb += mult * rho_g * odd_w * p_unif
    n_ge2 = sum(v for k, v in vq_counts.items() if k >= 2)
    return {
        "n_surv": n_surv,
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "n_vq_ge_2": n_ge2,
        "frac_vq_ge_2": pack_frac(F(n_ge2, n_surv), places=6) if n_surv else {"exact": "0", "dec": "0.000000"},
        "diag_excess_unif": pack_frac(exc_unif, places=10),
        "diag_excess_rho": pack_frac(exc_rho, places=10),
        "diag_excess_mb": pack_frac(exc_mb, places=10),
    }


def summarize_slice(rows):
    n = len(rows)
    w24_all = 0
    ip_all = 0
    wp_all = 0
    w24_pass_ip = 0
    ip_pass = 0
    delta_ip_pass = 0
    w24_pass_wp = 0
    wp_pass = 0
    delta_wp_pass = 0
    n_pass_ip = 0
    n_pass_wp = 0
    pass_qs_ip = []
    nogo_qs_ip = []
    pass_qs_wp = []
    nogo_qs_wp = []
    for r in rows:
        q = r["q"]
        w24_s = int(r["baseline"]["stg_exact_ab_hi_S"])
        nip_s = int(r["new_Ip_S"])
        nwp_s = int(r["new_wp_S"])
        w24_all += w24_s
        ip_all += nip_s
        wp_all += nwp_s
        if r["status_Ip"] == "PASS":
            n_pass_ip += 1
            pass_qs_ip.append(q)
            w24_pass_ip += w24_s
            ip_pass += nip_s
            delta_ip_pass += (nip_s - w24_s)
        else:
            nogo_qs_ip.append(q)
        if r["status_wp"] == "PASS":
            n_pass_wp += 1
            pass_qs_wp.append(q)
            w24_pass_wp += w24_s
            wp_pass += nwp_s
            delta_wp_pass += (nwp_s - w24_s)
        else:
            nogo_qs_wp.append(q)

    return {
        "n_primes": n,
        "n_pass_Ip": n_pass_ip,
        "n_nogo_Ip": n - n_pass_ip,
        "pass_qs_Ip": pass_qs_ip,
        "nogo_qs_Ip": nogo_qs_ip,
        "n_pass_wp": n_pass_wp,
        "n_nogo_wp": n - n_pass_wp,
        "pass_qs_wp": pass_qs_wp,
        "nogo_qs_wp": nogo_qs_wp,
        "all_sum_w24_S": str(w24_all),
        "all_sum_w24_dec12": fmt_dec_S(w24_all, S, 12),
        "all_sum_new_Ip_S": str(ip_all),
        "all_sum_new_Ip_dec12": fmt_dec_S(ip_all, S, 12),
        "all_sum_delta_Ip_S": str(ip_all - w24_all),
        "all_sum_delta_Ip_dec12": fmt_dec_S(ip_all - w24_all, S, 12),
        "all_sum_delta_Ip_pct": w21.fmt_pct_num(ip_all - w24_all, w24_all, 4) if w24_all else "N/A",
        "all_sum_new_wp_S": str(wp_all),
        "all_sum_new_wp_dec12": fmt_dec_S(wp_all, S, 12),
        "all_sum_delta_wp_S": str(wp_all - w24_all),
        "all_sum_delta_wp_dec12": fmt_dec_S(wp_all - w24_all, S, 12),
        "all_sum_delta_wp_pct": w21.fmt_pct_num(wp_all - w24_all, w24_all, 4) if w24_all else "N/A",
        "pass_only_Ip_sum_w24_S": str(w24_pass_ip),
        "pass_only_Ip_sum_w24_dec12": fmt_dec_S(w24_pass_ip, S, 12),
        "pass_only_Ip_sum_new_S": str(ip_pass),
        "pass_only_Ip_sum_new_dec12": fmt_dec_S(ip_pass, S, 12),
        "pass_only_Ip_sum_delta_S": str(delta_ip_pass),
        "pass_only_Ip_sum_delta_dec12": fmt_dec_S(delta_ip_pass, S, 12),
        "pass_only_Ip_sum_delta_pct": w21.fmt_pct_num(delta_ip_pass, w24_pass_ip, 4) if w24_pass_ip else "0.0000%",
        "pass_only_wp_sum_w24_S": str(w24_pass_wp),
        "pass_only_wp_sum_w24_dec12": fmt_dec_S(w24_pass_wp, S, 12),
        "pass_only_wp_sum_new_S": str(wp_pass),
        "pass_only_wp_sum_new_dec12": fmt_dec_S(wp_pass, S, 12),
        "pass_only_wp_sum_delta_S": str(delta_wp_pass),
        "pass_only_wp_sum_delta_dec12": fmt_dec_S(delta_wp_pass, S, 12),
        "pass_only_wp_sum_delta_pct": w21.fmt_pct_num(delta_wp_pass, w24_pass_wp, 4) if w24_pass_wp else "0.0000%",
    }


def main():
    t_start = perf_counter()
    script_dir = Path(__file__).resolve().parent
    cache_dir = script_dir / "cache_w28c01"
    cache_dir.mkdir(exist_ok=True)

    args = sys.argv[1:]
    dmax = DMAX_DEFAULT
    if "--dmax" in args:
        dmax = int(args[args.index("--dmax") + 1])

    merge_only = "--merge" in args
    if merge_only:
        run_qs = []
    elif "--qs" in args:
        idx = args.index("--qs")
        run_qs = [int(x.strip()) for x in args[idx + 1].split(",") if x.strip()]
        for q in run_qs:
            require(q in TARGET_QS, f"Unknown q={q}")
    else:
        run_qs = list(TARGET_QS)

    print("=" * 100)
    print("WAVE 28C-01: MODEL B-NATIVE 30M WEIGHTED C_2 * E[e_2] FOR RETRY {157,167} + [251,293]")
    print(f"Targets: {TARGET_QS} | run_qs={run_qs} | merge_only={merge_only}")
    print(f"Params: CUTOFF={CUTOFF_EXTEND:,d}, DMAX={dmax}, S_MAX_GLOBAL={S_MAX_GLOBAL}, T_MAX_GLOBAL={T_MAX_GLOBAL}, M={M_WHEEL}")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | deterministic MR < 3.317e24 | joint D_{5,7}=20/17")
    print("=" * 100, flush=True)

    if not merge_only and run_qs:
        rho_map, lam_fn, _n_tele = w21.verify_and_build_lambda(RHO_JSON)
        lam_mat = {(s, t): lam_fn(s, t) for s in range(S_MAX_GLOBAL + 1) for t in range(T_MAX_GLOBAL + 1)}

        w24a01_j = json.loads(Path(W24A01_JSON).read_text(encoding="utf-8"))
        w24a02_j = json.loads(Path(W24A02_JSON).read_text(encoding="utf-8"))
        w22c01_j = json.loads(Path(W22C01_JSON).read_text(encoding="utf-8"))
        w23b01_j = json.loads(Path(W23B01_JSON).read_text(encoding="utf-8"))
        w27b02_j = json.loads(Path(W27B02_JSON).read_text(encoding="utf-8"))

        w24a01_map = {r["q"]: r for r in w24a01_j["rows"]}
        w24a02_map = {r["q"]: r for r in w24a02_j["rows"]}
        w22c01_map = {r["q"]: r for r in w22c01_j["rows"]}
        w23b01_map = {r["q"]: r for r in w23b01_j["rows"]}
        w27b02_map = {r["q"]: r for r in w27b02_j["rows"]}

        psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
        pref_vecs = w21.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX_GLOBAL, T_MAX_GLOBAL)

        max_q = max(run_qs)
        all_ps_ge11 = [r for r in h16.primes_upto(max_q - 1) if r >= 11]
        f0_cache_ge11 = {
            r: [w17.local_f_1d_ball(r, 0, psi[c][r % M_WHEEL], D_PRIOR) for c in range(M_WHEEL)]
            for r in all_ps_ge11
        }
        fv_cache_ge11 = {}
        f5_1_cache = {}
        f7_1_cache = {}
        f57_cache = {}
        alpha_cache = {}
        h2_cache = {}
        h3_cache = {}

        for q in run_qs:
            t0 = perf_counter()
            if q in RETRY_QS:
                b_src = "W24A-01"
                w24_r = w24a01_map[q]
                wb_r = w22c01_map[q]
                w24_stg_ab_S = int(w24_r["stg_exact_ab_hi_S"])
                require(w24_stg_ab_S == int(wb_r["stg_d2d4d6_ratscarf_hi_S"]), f"q={q}: W24A-01 != W22C-01")
                scarf_mode = w24_r["scarf_mode_exact_ab"]
                n_surv_base = int(w24_r["n_surv"])
                prev_w27 = {
                    "dmax": 2000,
                    "new_Ip_S": w27b02_map[q]["comparison"]["new_Ip_S"],
                    "new_Ip_dec12": w27b02_map[q]["comparison"]["new_Ip_dec12"],
                    "delta_Ip_pct": w27b02_map[q]["comparison"]["delta_Ip_pct"],
                    "status_Ip": w27b02_map[q]["comparison"]["status_Ip"],
                }
            else:
                b_src = "W24A-02"
                w24_r = w24a02_map[q]
                wb_r = w23b01_map[q]
                w24_stg_ab_S = int(w24_r["stg_exact_ab_hi_S"])
                require(w24_stg_ab_S == int(wb_r["stg_d2d4d6_ratscarf_hi_S"]), f"q={q}: W24A-02 != W23B-01")
                scarf_mode = w24_r["scarf_mode_ab"]
                n_surv_base = int(wb_r["n_surv_used"])
                prev_w27 = None

            qw_mb_hi_S = int(wb_r["ball_qw_rho_hi_S"])
            qw_mb_lo_S = int(wb_r["ball_qw_rho_lo_S"])
            require(qw_mb_hi_S - qw_mb_lo_S <= 1, f"q={q}: ball width > 1")
            wb_corr_lo_S = int(wb_r["corr_d2d6_lo_S"])

            s_max_q = max_pow_leq(2, CUTOFF_EXTEND // q)
            t_max_q = max_pow_leq(3, CUTOFF_EXTEND // q)
            require(s_max_q <= S_MAX_GLOBAL and t_max_q <= T_MAX_GLOBAL,
                    f"q={q}: grid ({s_max_q},{t_max_q}) exceeds global ({S_MAX_GLOBAL},{T_MAX_GLOBAL})")

            lem_c2 = w22b.factorial_lemma_params(q, DELTA, 2)["C_t"]
            half_q2 = F(q * q, 2)

            def eval_bound(m2_eff_S):
                m2_fr = F(m2_eff_S, S)
                e2_fr = half_q2 * m2_fr
                chg_fr = lem_c2 * e2_fr
                chg_ceil_S = w21.ceil_S_frac(chg_fr)
                delta_S = chg_ceil_S - w24_stg_ab_S
                return {
                    "M2_eff": pack_S(m2_eff_S, None, 8),
                    "E_e2_upper": pack_frac(e2_fr, None, 6),
                    "C2_times_E_e2_upper": pack_frac(chg_fr, F(w24_stg_ab_S, S), 12),
                    "C2_times_E_e2_ceil_S": str(chg_ceil_S),
                    "C2_times_E_e2_ceil_dec12": fmt_dec_S(chg_ceil_S, S, 12),
                    "delta_vs_W24_S": str(delta_S),
                    "delta_vs_W24_dec12": fmt_dec_S(delta_S, S, 12),
                    "delta_vs_W24_pct": w21.fmt_pct_num(delta_S, w24_stg_ab_S, 4),
                    "status": "PASS" if delta_S < 0 else "NO-GO",
                }

            delta_abd, h_odd_map, d_odd_list, survivors, stats = compute_head_joint57_mr(
                q, M_WHEEL, CUTOFF_EXTEND, dmax
            )
            require(stats["max_a_bad"] <= s_max_q and stats["max_b_bad"] <= t_max_q,
                    f"q={q}: exponent overflow a={stats['max_a_bad']}>{s_max_q} or b={stats['max_b_bad']}>{t_max_q}")
            t_enum = perf_counter()

            prior_ps = [r for r in h16.primes_upto(q - 1) if r < q]
            corr_pg_lo_S, n_cls, _lin_lo_S, _d2_hi_S, n_c1, n_c2 = w22c.compute_pos_gcd_correction_lo_fast_modelb(
                q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
                pref_vecs, lam_mat, s_max_q, t_max_q,
                f0_cache_ge11, fv_cache_ge11, f5_1_cache, f7_1_cache, f57_cache,
            )
            require(corr_pg_lo_S >= 0, f"q={q}: corr_pg_lo_S < 0")
            t_d2 = perf_counter()

            sxs = w25.compute_sxs_modelb_dp1_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
            t_sxs = perf_counter()

            q_pg_hi_S = qw_mb_hi_S - corr_pg_lo_S
            require(q_pg_hi_S >= 0, f"q={q}: q_pg_hi_S < 0")

            m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
            m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
            m2_exact_full_diag_sub_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
            require(0 <= m2_exact_full_diag_sub_S, f"q={q}: m2_exact_full_diag_sub_S < 0")
            tail_rem_S = m2_exact_full_diag_sub_S - sxs["off_dp1_hi_S"]
            require(tail_rem_S >= 0, f"q={q}: tail_rem_S < 0")

            vq_info = compute_vq_excess_modelb_q(q, survivors, rho_map)
            exc_mb_ceil_S = w21.ceil_S_frac(F(vq_info["diag_excess_mb"]["exact"]))
            m2_wp_exact_full_diag_sub_S = m2_exact_full_diag_sub_S + exc_mb_ceil_S

            bounds = {
                "Ip_mb_rule_no_diag": eval_bound(m2_mb_rule_S),
                "Ip_dp1_all_sxs_no_diag": eval_bound(m2_dp1_rule_S),
                "Ip_dp1_all_sxs_exact_full_diag_sub": eval_bound(m2_exact_full_diag_sub_S),
                "wp_multiset_dp1_exact_full_diag_sub": eval_bound(m2_wp_exact_full_diag_sub_S),
            }

            b_ip = bounds["Ip_dp1_all_sxs_exact_full_diag_sub"]
            b_wp = bounds["wp_multiset_dp1_exact_full_diag_sub"]
            new_ip_S = int(b_ip["C2_times_E_e2_ceil_S"])
            new_wp_S = int(b_wp["C2_times_E_e2_ceil_S"])
            delta_ip_S = new_ip_S - w24_stg_ab_S
            delta_wp_S = new_wp_S - w24_stg_ab_S
            dt_ms = int((perf_counter() - t0) * 1000)

            row = {
                "q": q,
                "slice": "retry_q157_167" if q in RETRY_QS else "new_q251_293",
                "runtime_ms": dt_ms,
                "params_q": {
                    "cutoff_e": CUTOFF_EXTEND,
                    "dmax": dmax,
                    "s_max": s_max_q,
                    "t_max": t_max_q,
                    "C_2": pack_frac(lem_c2, places=12),
                    "half_q2": frac_str(half_q2),
                },
                "baseline": {
                    "source": b_src,
                    "stg_exact_ab_hi_S": str(w24_stg_ab_S),
                    "dec12": fmt_dec_S(w24_stg_ab_S, S, 12),
                    "scarf_mode": scarf_mode,
                    "ball_qw_rho_hi_S": str(qw_mb_hi_S),
                    "ball_qw_rho_lo_S": str(qw_mb_lo_S),
                    "ball_width_S": qw_mb_hi_S - qw_mb_lo_S,
                    "corr_d2d6_base_lo_S": str(wb_corr_lo_S),
                    "n_surv_base": n_surv_base,
                },
                "previous_w27b02": prev_w27,
                "stats_30M": stats,
                "n_c1_d_odd": n_c1,
                "n_c2_d_odd": n_c2,
                "n_std_classes_used": n_cls,
                "vq_analysis": vq_info,
                "m2_decomposition": {
                    "qw_mb_hi_S": str(qw_mb_hi_S),
                    "corr_pg_30M_lo_S": str(corr_pg_lo_S),
                    "d2p_gain_over_base_S": str(corr_pg_lo_S - wb_corr_lo_S),
                    "q_pg_hi_pre_sxs_S": str(q_pg_hi_S),
                    "comb_mb_all_save_lo_S": str(sxs["comb_mb_all_save_lo_S"]),
                    "comb_dp1_all_save_lo_S": str(sxs["comb_dp1_all_save_lo_S"]),
                    "diag_gen_mb_lo_S": str(sxs["diag_gen_mb_lo_S"]),
                    "off_gen_mb_lo_S": str(sxs["off_gen_mb_lo_S"]),
                    "off_dp1_hi_S": str(sxs["off_dp1_hi_S"]),
                    "tail_rem_S": str(tail_rem_S),
                },
                "e2_bounds": bounds,
                "new_Ip_S": str(new_ip_S),
                "new_Ip_dec12": b_ip["C2_times_E_e2_ceil_dec12"],
                "delta_Ip_S": str(delta_ip_S),
                "delta_Ip_dec12": b_ip["delta_vs_W24_dec12"],
                "delta_Ip_pct": b_ip["delta_vs_W24_pct"],
                "status_Ip": b_ip["status"],
                "new_wp_S": str(new_wp_S),
                "new_wp_dec12": b_wp["C2_times_E_e2_ceil_dec12"],
                "delta_wp_S": str(delta_wp_S),
                "delta_wp_dec12": b_wp["delta_vs_W24_dec12"],
                "delta_wp_pct": b_wp["delta_vs_W24_pct"],
                "status_wp": b_wp["status"],
            }
            (cache_dir / f"q{q}.json").write_text(json.dumps(row, indent=2) + "\n", encoding="utf-8")
            print(
                f"q={q:3d} ({b_src}) | dmax={dmax} (s={s_max_q},t={t_max_q}) | "
                f"W24={fmt_dec_S(w24_stg_ab_S, S, 12)} | "
                f"Ip={b_ip['C2_times_E_e2_ceil_dec12']} ({b_ip['delta_vs_W24_pct']}) [{b_ip['status']}] | "
                f"wp={b_wp['C2_times_E_e2_ceil_dec12']} ({b_wp['delta_vs_W24_pct']}) [{b_wp['status']}] | "
                f"surv={stats['n_surv']:,d} vq>=2:{vq_info['n_vq_ge_2']} | "
                f"enum={t_enum-t0:.1f}s d2={t_d2-t_enum:.1f}s sxs={t_sxs-t_d2:.1f}s ({dt_ms}ms)",
                flush=True,
            )

        if "--qs" in args:
            print(f"\nSaved {len(run_qs)} cached prime(s) to {cache_dir}")
            return

    # Merge all cached rows
    rows = []
    for q in TARGET_QS:
        cf = cache_dir / f"q{q}.json"
        require(cf.exists(), f"Missing cached result for q={q}: {cf}")
        rows.append(json.loads(cf.read_text(encoding="utf-8")))

    retry_rows = [r for r in rows if r["q"] in RETRY_QS]
    new_rows = [r for r in rows if r["q"] in NEW_QS]

    sum_retry = summarize_slice(retry_rows)
    sum_new = summarize_slice(new_rows)
    sum_all = summarize_slice(rows)
    total_ms = sum(int(r["runtime_ms"]) for r in rows)

    this_script = str(Path(__file__).resolve())
    out_path = script_dir / "w28c01_q157_167_retry_and_q251_293_modelb_30m_results.json"

    payload = {
        "wave": "28C-01",
        "title": "Model B-Native 30M Weighted C_2 * E[e_2] — Retry {157, 167} (DMAX=5000) + New Slice [251, 293]",
        "retry_primes": RETRY_QS,
        "new_primes": NEW_QS,
        "target_primes": TARGET_QS,
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "delta": frac_str(DELTA),
            "eta": frac_str(ETA),
            "D0": frac_str(D0),
            "D_prior_global": frac_str(D_PRIOR),
            "D_prior_SxS": "1",
            "joint_57_block": "D_{5,7}=20/17",
            "CHARGE_DEN": frac_str(CHARGE_DEN),
            "M_wheel": M_WHEEL,
            "dmax_default": DMAX_DEFAULT,
            "S_MAX_GLOBAL": S_MAX_GLOBAL,
            "T_MAX_GLOBAL": T_MAX_GLOBAL,
            "S": str(S),
            "B": str(B),
            "cutoff_extended": CUTOFF_EXTEND,
            "primality_test": "Deterministic Miller-Rabin bases (2,3,5,7,11,13,17,19,23,29,31,37), exact < 3.317e24",
        },
        "summary_retry_q157_167": sum_retry,
        "summary_new_q251_293": sum_new,
        "summary_combined_11": sum_all,
        "rows": rows,
        "input_sha256": {
            "w28c01_script": sha256_file(this_script),
            "w25a02_script": sha256_file(str(Path(W25A02_DIR) / "w25a02_q31_modelb_30m.py")),
            "w22c01_script": sha256_file(str(Path(W22C01_DIR) / "w22c01_modelb_exact_101_250.py")),
            "W24A01_JSON": sha256_file(W24A01_JSON),
            "W24A02_JSON": sha256_file(W24A02_JSON),
            "W22C01_JSON": sha256_file(W22C01_JSON),
            "W23B01_JSON": sha256_file(W23B01_JSON),
            "W27B02_JSON": sha256_file(W27B02_JSON),
            "rho_table": sha256_file(RHO_JSON),
        },
    }

    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("=" * 100)
    print(f"WROTE: {out_path}")
    print(f"RETRY {{157,167}} PASS-only Ip: {sum_retry['n_pass_Ip']}/2 | delta_S={sum_retry['pass_only_Ip_sum_delta_S']} ({sum_retry['pass_only_Ip_sum_delta_dec12']})")
    print(f"RETRY {{157,167}} PASS-only wp: {sum_retry['n_pass_wp']}/2 | delta_S={sum_retry['pass_only_wp_sum_delta_S']} ({sum_retry['pass_only_wp_sum_delta_dec12']})")
    print(f"NEW   [251,293] PASS-only Ip: {sum_new['n_pass_Ip']}/9 | delta_S={sum_new['pass_only_Ip_sum_delta_S']} ({sum_new['pass_only_Ip_sum_delta_dec12']})")
    print(f"NEW   [251,293] PASS-only wp: {sum_new['n_pass_wp']}/9 | delta_S={sum_new['pass_only_wp_sum_delta_S']} ({sum_new['pass_only_wp_sum_delta_dec12']})")
    print(f"Total sum runtime across 11 primes: {total_ms} ms")
    print("=" * 100)


if __name__ == "__main__":
    main()
