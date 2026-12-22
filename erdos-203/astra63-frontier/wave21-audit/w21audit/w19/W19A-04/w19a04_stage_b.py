#!/usr/bin/env python3
"""Wave 19A-04 Stage B: Pure-integer 1D ball DFT (206 conj orbits) + exact head deduction
+ exact bucketed rho_exact + exact D2 surviving-head affine-line savings on (Z/144Z)^2
for ALL 1,469 primes in (2000, 15187) at E_CUT = 5,000,000, DMAX = 500.

Zero numpy, zero complex128, zero float arithmetic in any certified bound, zero bare asserts.
"""
from collections import defaultdict
from multiprocessing import Pool
from time import perf_counter
import hashlib
import json
import os
import sys

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W17A02_JSON = os.path.join(W17_DIR, "w17a02_midband_results.json")
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, OUT_DIR)

import w17a01_heavy16_m385 as h16b
import w15b03_heavy16 as h16
import w19a04_upper_mid_ball_closure as w19

M = w19.M
PRIMES_M = w19.PRIMES_M
Q_LOW = w19.Q_LOW
Q_MID = w19.Q_MID
Q_HIGH = w19.Q_HIGH
E_CUT = w19.E_CUT
DMAX = w19.DMAX
S = w19.S
B = w19.B
BM1 = w19.BM1
D_PRIOR = w19.D_PRIOR
BUCKETS = w19.BUCKETS
BALL_ONE = w19.BALL_ONE
RHO_EXACT_LO_S = w19.RHO_EXACT_LO_S
b_mul = w19.b_mul
cdiv = w19.cdiv
fdiv = w19.fdiv
check = w19.check
fmt_S = w19.fmt_S
fmt_ms = w19.fmt_ms
sha256_file = w19.sha256_file

# Shared fork globals
_G_IS_PRIME = None
_G_PSI = None
_G_C1 = None
_G_C2 = None
_G_ORBS_1D = None
_G_ORB_CHARS = None
_G_SMALL_ODD_PS = None
_G_ALL_PS_UP_TO_HIGH = None
_G_F0_SMALL = None
_G_QW_BOUNDS = None


def _run_stage_b_worker(args):
    wid, q_list = args
    is_prime = _G_IS_PRIME
    psi = _G_PSI
    c1 = _G_C1
    c2 = _G_C2
    orb_chars = _G_ORB_CHARS
    n_orb = len(orb_chars)
    small_odd_ps = _G_SMALL_ODD_PS
    all_ps = _G_ALL_PS_UP_TO_HIGH
    f0_small = _G_F0_SMALL
    qw_bounds = _G_QW_BOUNDS
    B_val = B
    Bm1_val = BM1
    S_val = S

    # Build initial tail_odd up to q_list[0] on the 206 conjugate orbits
    q_first = q_list[0]
    tail_odd = [BALL_ONE] * n_orb
    for r in all_ps:
        if r <= DMAX:
            continue
        if r >= q_first:
            break
        rmod = r % M
        for oi in range(n_orb):
            c = orb_chars[oi]
            tail_odd[oi] = b_mul(tail_odd[oi], h16b.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR))

    small_full = [BALL_ONE] * n_orb
    for r in small_odd_ps:
        arr = f0_small[r]
        for oi in range(n_orb):
            small_full[oi] = b_mul(small_full[oi], arr[oi])

    small_excl_cache = {(): small_full}
    fv_cache = {}
    base_bkt_cache = {}
    alpha_cache_S = {}
    h2_cache = {}
    h3_cache = {}
    gen_lo_cache = {}
    gen_hi_cache = {}

    # Precompute weighted 4-tuple base bucket vectors on the 206 orbits
    orbs_1d = _G_ORBS_1D

    def get_bvec4(a_d, b_d, ac, bc):
        bkey = (a_d, b_d, ac, bc)
        if bkey not in base_bkt_cache:
            raw = h16b.build_base_1d_bucket_ball(psi, c1, c2, a_d, b_d, ac, bc)
            arr = []
            for c, w in orbs_1d:
                rr, ii, ee = raw[c]
                if w == 2:
                    rr *= 2
                    ii *= 2
                    ee *= 2
                mm = (rr if rr >= 0 else -rr) + (ii if ii >= 0 else -ii)
                arr.append((rr, ii, ee, mm))
            base_bkt_cache[bkey] = tuple(arr)
        return base_bkt_cache[bkey]

    rows = []
    t0 = perf_counter()
    prev_q = q_first
    all_ps_idx = 0
    while all_ps_idx < len(all_ps) and all_ps[all_ps_idx] < q_first:
        all_ps_idx += 1

    for iq, q in enumerate(q_list):
        # Advance tail_odd for any primes in [prev_q, q)
        while all_ps_idx < len(all_ps) and all_ps[all_ps_idx] < q:
            r = all_ps[all_ps_idx]
            all_ps_idx += 1
            if r <= DMAX:
                continue
            rmod = r % M
            for oi in range(n_orb):
                c = orb_chars[oi]
                tail_odd[oi] = b_mul(tail_odd[oi], h16b.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR))
        prev_q = q

        f_lo, f_hi, r_lo, r_hi, f_re, f_rad, r_re, r_rad, m_rad = qw_bounds[q]
        dtot_S, dbkt_S, hmap_lo_S, survivors, stats = w19.compute_head_delta_and_survivors_exact(
            q, E_CUT, DMAX, is_prime
        )

        # Compute 1D ball DFT on the 206 orbits
        qmod = q % M
        tail_q = [b_mul(tail_odd[oi], h16b.local_f_1d_q_ball(q, psi[orb_chars[oi]][qmod])) for oi in range(n_orb)]

        odd_tab_cache = {}
        mtot_lo_S = {}
        mbkt_lo_S = {}
        for d in dtot_S:
            fac_d = dict(h16.factors(d))
            a_d = fac_d.pop(2, 0)
            b_d = fac_d.pop(3, 0)
            odd_items = tuple(sorted(fac_d.items()))
            if odd_items not in odd_tab_cache:
                odd_primes = tuple(r for r, _ in odd_items)
                if odd_primes not in small_excl_cache:
                    excl = set(odd_primes)
                    tab_s = [BALL_ONE] * n_orb
                    for r in small_odd_ps:
                        if r not in excl:
                            arr = f0_small[r]
                            for oi in range(n_orb):
                                tab_s[oi] = b_mul(tab_s[oi], arr[oi])
                    small_excl_cache[odd_primes] = tab_s
                tab_s = small_excl_cache[odd_primes]
                tab = [b_mul(tab_s[oi], tail_q[oi]) for oi in range(n_orb)]
                if odd_items:
                    for r, v in odd_items:
                        if (r, v) not in fv_cache:
                            rmod = r % M
                            fv_cache[(r, v)] = [
                                h16b.local_f_1d_ball(r, v, psi[orb_chars[oi]][rmod], D_PRIOR)
                                for oi in range(n_orb)
                            ]
                        arr = fv_cache[(r, v)]
                        for oi in range(n_orb):
                            tab[oi] = b_mul(tab[oi], arr[oi])
                odd_tab_cache[odd_items] = tuple(
                    (tr, ti, te, (tr if tr >= 0 else -tr) + (ti if ti >= 0 else -ti))
                    for tr, ti, te in tab
                )
            tab_c = odd_tab_cache[odd_items]

            b_dict = {}
            tot_lo = 0
            for u in BUCKETS:
                ac, bc = u
                if (ac < 3 and ac < a_d) or (bc < 2 and bc < b_d):
                    continue
                bvec4 = get_bvec4(a_d, b_d, ac, bc)
                re_sum = 0
                rad_sum = 0
                for oi in range(n_orb):
                    br, bi, be, bm = bvec4[oi]
                    tr, ti, te, tm = tab_c[oi]
                    re_sum += (br * tr - bi * ti) // B_val
                    rad_sum += (be * tm + te * bm + be * te + Bm1_val) // B_val + 2
                val_lo = ((re_sum - rad_sum) * S_val) // B_val
                if val_lo > 0:
                    b_dict[u] = val_lo
                    tot_lo += val_lo
            mtot_lo_S[d] = tot_lo
            mbkt_lo_S[d] = b_dict

        # Exact certified lower bounds on corrections
        corr_flat_lo_S = 0
        corr_rho_lo_S = 0
        for d, x_lo_S in dtot_S.items():
            m_lo_S = mtot_lo_S[d]
            check(x_lo_S <= m_lo_S, f"q={q}, d={d}: x_lo_S={x_lo_S} > m_lo_S={m_lo_S}")
            h_S = hmap_lo_S[d]
            t_flat = fdiv(x_lo_S * (2 * m_lo_S - x_lo_S), S_val)
            corr_flat_lo_S += fdiv(h_S * t_flat, S_val)

            bd = dbkt_S[d]
            bm = mbkt_lo_S[d]
            s_r_lo_S = 0
            for u, xu_S in bd.items():
                mu_S = bm.get(u, 0)
                check(xu_S <= mu_S, f"q={q}, d={d}, u={u}: xu_S={xu_S} > mu_S={mu_S}")
                for v, mv_S in bm.items():
                    xv_S = bd.get(v, 0)
                    check(xv_S <= mv_S, f"q={q}, d={d}, v={v}: xv_S={xv_S} > mv_S={mv_S}")
                    if xu_S == 0 and xv_S == 0:
                        continue
                    pair_w_S = fdiv(xu_S * mv_S + mu_S * xv_S - xu_S * xv_S, S_val)
                    A_uv = u[0] if u[0] > v[0] else v[0]
                    B_uv = u[1] if u[1] > v[1] else v[1]
                    s_r_lo_S += fdiv(RHO_EXACT_LO_S[(A_uv, B_uv)] * pair_w_S, S_val)
            corr_rho_lo_S += fdiv(h_S * s_r_lo_S, S_val)

        check(corr_flat_lo_S <= f_hi, f"q={q}: corr_flat_lo_S > qw_flat_hi_S")
        check(corr_rho_lo_S <= r_hi, f"q={q}: corr_rho_lo_S > qw_rho_hi_S")
        q_comb_flat_hi_S = f_hi - corr_flat_lo_S
        q_comb_rho_hi_S = r_hi - corr_rho_lo_S

        # Exact D2 surviving-head affine-line intersection savings on (Z/144Z)^2
        aff_save_lo_S, gen_head_hi_S, aff_head_hi_S, n_imp = w19.compute_affine_savings_exact(
            survivors, alpha_cache_S, h2_cache, h3_cache, gen_lo_cache, gen_hi_cache
        )
        check(aff_save_lo_S <= q_comb_rho_hi_S, f"q={q}: aff_save_lo_S > q_comb_rho_hi_S")
        q_final_hi_S = q_comb_rho_hi_S - aff_save_lo_S

        # Stage charges with directed rounding (charge_den = 51/100)
        stg_qw_rho_hi_S = cdiv(r_hi * 100, 51)
        stg_78_hi_S = cdiv(cdiv(q_comb_flat_hi_S * 4536, 2257) * 100, 51)
        stg_756_hi_S = cdiv(cdiv(q_comb_flat_hi_S * 756, 383) * 100, 51)
        stg_rho_hi_S = cdiv(q_comb_rho_hi_S * 100, 51)
        aff_sav_lo_stg_S = fdiv(aff_save_lo_S * 100, 51)
        stg_fin_hi_S = cdiv(q_final_hi_S * 100, 51)

        rows.append({
            "q": q,
            "qw_flat_lo_S": str(f_lo),
            "qw_flat_hi_S": str(f_hi),
            "qw_flat_width_S": f_hi - f_lo,
            "qw_rho_lo_S": str(r_lo),
            "qw_rho_hi_S": str(r_hi),
            "qw_rho_width_S": r_hi - r_lo,
            "ball_max_mat_rad_B": str(m_rad),
            "corr_flat_lo_S": str(corr_flat_lo_S),
            "corr_rho_lo_S": str(corr_rho_lo_S),
            "q_comb_flat_hi_S": str(q_comb_flat_hi_S),
            "q_comb_rho_hi_S": str(q_comb_rho_hi_S),
            "aff_save_lo_S": str(aff_save_lo_S),
            "q_final_hi_S": str(q_final_hi_S),
            "gen_head_hi_S": str(gen_head_hi_S),
            "aff_head_hi_S": str(aff_head_hi_S),
            "stg_qw_rho_hi_S": str(stg_qw_rho_hi_S),
            "stg_78_hi_S": str(stg_78_hi_S),
            "stg_756_hi_S": str(stg_756_hi_S),
            "stg_rho_hi_S": str(stg_rho_hi_S),
            "aff_sav_lo_stg_S": str(aff_sav_lo_stg_S),
            "stg_fin_hi_S": str(stg_fin_hi_S),
            "n_surv": stats["n_surv"],
            "n_adm": stats["n_adm"],
            "n_bad": stats["n_bad"],
            "n_gen": stats["n_gen"],
            "n_d": len(dtot_S),
            "tail_d_orders": stats["tail_d_orders"],
            "n_pairs_improved": n_imp,
        })

        if (iq + 1) % 100 == 0 or (iq + 1) == len(q_list):
            print(f"  [worker {wid}] {iq + 1}/{len(q_list)} primes (last q={q}, elapsed={fmt_ms(perf_counter() - t0)}s)", flush=True)

    return rows


def summarize(sub_rows):
    n = len(sub_rows)
    sum_qw_rho = sum(int(r["stg_qw_rho_hi_S"]) for r in sub_rows)
    sum_78 = sum(int(r["stg_78_hi_S"]) for r in sub_rows)
    sum_756 = sum(int(r["stg_756_hi_S"]) for r in sub_rows)
    sum_rho = sum(int(r["stg_rho_hi_S"]) for r in sub_rows)
    sum_aff = sum(int(r["aff_sav_lo_stg_S"]) for r in sub_rows)
    sum_fin = sum(int(r["stg_fin_hi_S"]) for r in sub_rows)
    sum_surv = sum(r["n_surv"] for r in sub_rows)
    max_w_f = max(r["qw_flat_width_S"] for r in sub_rows)
    max_w_r = max(r["qw_rho_width_S"] for r in sub_rows)
    return {
        "n_primes": n,
        "q_min": sub_rows[0]["q"],
        "q_max": sub_rows[-1]["q"],
        "wheel_rho_exact_S": str(sum_qw_rho),
        "wheel_rho_exact_str": fmt_S(sum_qw_rho),
        "deep_78_S": str(sum_78),
        "deep_78_str": fmt_S(sum_78),
        "deep_756_S": str(sum_756),
        "deep_756_str": fmt_S(sum_756),
        "deep_rho_exact_noaff_S": str(sum_rho),
        "deep_rho_exact_noaff_str": fmt_S(sum_rho),
        "aff_save_lo_stg_S": str(sum_aff),
        "aff_save_lo_stg_str": fmt_S(sum_aff),
        "final_S": str(sum_fin),
        "final_str": fmt_S(sum_fin),
        "total_surv": sum_surv,
        "max_qw_flat_width_S": max_w_f,
        "max_qw_rho_width_S": max_w_r,
    }


def main():
    global _G_IS_PRIME, _G_PSI, _G_C1, _G_C2, _G_ORBS_1D, _G_ORB_CHARS
    global _G_SMALL_ODD_PS, _G_ALL_PS_UP_TO_HIGH, _G_F0_SMALL, _G_QW_BOUNDS

    t_start = perf_counter()
    print("=== Wave 19A-04 Stage B (2 workers, 206 1D conj orbits, E_CUT=5M, DMAX=500) ===")

    h16b.verify_constants()
    is_prime = w19.build_is_prime_bytearray(6 * E_CUT + 10)
    all_ps = [p for p in range(2, Q_HIGH) if is_prime[p]]
    target_qs = [q for q in all_ps if Q_LOW < q < Q_HIGH]
    small_odd_ps = [r for r in all_ps if 5 <= r <= DMAX]

    stage_a_json = os.path.join(OUT_DIR, "stage_a_qw_bounds.json")
    with open(stage_a_json) as f:
        sa = json.load(f)
    check(sa["M"] == M and sa["B"] == str(B) and sa["S"] == str(S), "Stage A constants mismatch")
    check(sa["n_primes"] == len(target_qs), "Stage A prime count mismatch")
    dt_sweep_s = sa["stage_a_ball_2d_dft_s"]
    qw_bounds = {int(k): tuple(int(x) for x in v) for k, v in sa["qw_bounds"].items()}
    print(f"Loaded Stage A checkpoint ({len(qw_bounds)} primes, sweep_s={dt_sweep_s})", flush=True)

    psi, c1, c2 = h16b.build_mod_basis_ball(PRIMES_M)
    conj_idx = w19.build_conj_map(PRIMES_M)
    orbs_1d = []
    seen = set()
    for c in range(M):
        cc = conj_idx[c]
        if c not in seen and cc not in seen:
            seen.add(c)
            orbs_1d.append((c, 1 if c == cc else 2))
    check(sum(w for _, w in orbs_1d) == M, "1D orbit weight sum mismatch")
    orb_chars = [c for c, _ in orbs_1d]
    f0_small = {
        r: [h16b.local_f_1d_ball(r, 0, psi[c][r % M], D_PRIOR) for c in orb_chars]
        for r in small_odd_ps
    }

    _G_IS_PRIME = is_prime
    _G_PSI = psi
    _G_C1 = c1
    _G_C2 = c2
    _G_ORBS_1D = orbs_1d
    _G_ORB_CHARS = orb_chars
    _G_SMALL_ODD_PS = small_odd_ps
    _G_ALL_PS_UP_TO_HIGH = all_ps
    _G_F0_SMALL = f0_small
    _G_QW_BOUNDS = qw_bounds

    # Split target_qs by balanced cost (early primes have more divisors d <= 500)
    # Give worker 0 first 550 primes (2003..~6000) and worker 1 remaining 919 primes
    split_idx = 550
    q_chunks = [(0, target_qs[:split_idx]), (1, target_qs[split_idx:])]
    t_head = perf_counter()
    with Pool(processes=2) as pool:
        parts = pool.map(_run_stage_b_worker, q_chunks)
    dt_head = perf_counter() - t_head
    rows = parts[0] + parts[1]
    rows.sort(key=lambda r: r["q"])
    check(len(rows) == len(target_qs), f"Expected {len(target_qs)} rows, got {len(rows)}")
    print(f"Stage B finished in {fmt_ms(dt_head)}s", flush=True)

    r_2k_10k = [r for r in rows if r["q"] <= Q_MID]
    r_10k_15187 = [r for r in rows if r["q"] > Q_MID]
    s_2k_10k = summarize(r_2k_10k)
    s_10k_15187 = summarize(r_10k_15187)
    s_all = summarize(rows)
    check(int(s_2k_10k["final_S"]) + int(s_10k_15187["final_S"]) == int(s_all["final_S"]),
          "Sum mismatch between sub-bands and full band")

    # Compare against w17a02_midband_results.json on all 926 primes in (2000, 10000]
    with open(W17A02_JSON) as f:
        w17 = json.load(f)
    w17_rows = {r["q"]: r for r in w17["rows_2000_10000"]}
    check(len(w17_rows) == 926, f"Expected 926 rows in w17a02, got {len(w17_rows)}")

    all_c128_qw_flat_geq_ball = True
    all_c128_qw_rho_geq_ball = True
    all_c128_fin_geq_ball = True
    n_c128_qw_flat_lt = 0
    n_c128_qw_rho_lt = 0
    n_c128_fin_lt = 0
    min_diff_f = max_diff_f = min_diff_r = max_diff_r = min_diff_fin = max_diff_fin = None

    for r in r_2k_10k:
        q = r["q"]
        wr = w17_rows[q]
        df = int(wr["qw_flat_hi_S"]) - int(r["qw_flat_hi_S"])
        dr = int(wr["qw_rho_hi_S"]) - int(r["qw_rho_hi_S"])
        dfin = int(wr["stg_fin_hi_S"]) - int(r["stg_fin_hi_S"])
        if df < 0:
            all_c128_qw_flat_geq_ball = False
            n_c128_qw_flat_lt += 1
        if dr < 0:
            all_c128_qw_rho_geq_ball = False
            n_c128_qw_rho_lt += 1
        if dfin < 0:
            all_c128_fin_geq_ball = False
            n_c128_fin_lt += 1
        min_diff_f = df if min_diff_f is None else min(min_diff_f, df)
        max_diff_f = df if max_diff_f is None else max(max_diff_f, df)
        min_diff_r = dr if min_diff_r is None else min(min_diff_r, dr)
        max_diff_r = dr if max_diff_r is None else max(max_diff_r, dr)
        min_diff_fin = dfin if min_diff_fin is None else min(min_diff_fin, dfin)
        max_diff_fin = dfin if max_diff_fin is None else max(max_diff_fin, dfin)

    w17_2k_10k_fin_S = int(w17["summary_2000_10000"]["final_S"])
    w16_10k_17483_S = 42417 * (10 ** 18)  # 0.042417 * S
    w17_ref_combined_S = w17_2k_10k_fin_S + w16_10k_17483_S
    diff_2k_10k_S = int(s_2k_10k["final_S"]) - w17_2k_10k_fin_S
    diff_10k_S = int(s_10k_15187["final_S"]) - w16_10k_17483_S
    diff_all_S = int(s_all["final_S"]) - w17_ref_combined_S

    w17_comparison = {
        "w17_2000_10000_final_S": str(w17_2k_10k_fin_S),
        "w17_2000_10000_final_str": fmt_S(w17_2k_10k_fin_S),
        "w16_10000_17483_approx_S": str(w16_10k_17483_S),
        "w16_10000_17483_approx_str": fmt_S(w16_10k_17483_S),
        "w17_combined_ref_S": str(w17_ref_combined_S),
        "w17_combined_ref_str": fmt_S(w17_ref_combined_S),
        "delta_ball_minus_w17_2000_10000_S": str(diff_2k_10k_S),
        "delta_ball_minus_w17_2000_10000_str": fmt_S(diff_2k_10k_S),
        "delta_ball_10000_15187_minus_w16_10000_17483_S": str(diff_10k_S),
        "delta_ball_10000_15187_minus_w16_10000_17483_str": fmt_S(diff_10k_S),
        "delta_ball_all_minus_w17_combined_S": str(diff_all_S),
        "delta_ball_all_minus_w17_combined_str": fmt_S(diff_all_S),
        "all_c128_qw_flat_geq_ball": all_c128_qw_flat_geq_ball,
        "all_c128_qw_rho_geq_ball": all_c128_qw_rho_geq_ball,
        "all_c128_stg_fin_geq_ball": all_c128_fin_geq_ball,
        "n_c128_qw_flat_lt_ball": n_c128_qw_flat_lt,
        "n_c128_qw_rho_lt_ball": n_c128_qw_rho_lt,
        "n_c128_stg_fin_lt_ball": n_c128_fin_lt,
        "min_diff_qw_flat_c128_minus_ball_S": str(min_diff_f),
        "max_diff_qw_flat_c128_minus_ball_S": str(max_diff_f),
        "min_diff_qw_rho_c128_minus_ball_S": str(min_diff_r),
        "max_diff_qw_rho_c128_minus_ball_S": str(max_diff_r),
        "min_diff_stg_fin_c128_minus_ball_S": str(min_diff_fin),
        "max_diff_stg_fin_c128_minus_ball_S": str(max_diff_fin),
    }

    total_dt = perf_counter() - t_start
    main_script = os.path.join(OUT_DIR, "w19a04_upper_mid_ball_closure.py")
    stage_b_script = os.path.abspath(__file__)
    main_sha = sha256_file(main_script)
    stage_b_sha = sha256_file(stage_b_script)
    stage_a_sha = sha256_file(stage_a_json)
    out_json = os.path.join(OUT_DIR, "w19a04_upper_mid_results.json")

    payload = {
        "task": "Wave 19A-04 Mid-Band (2000, 15187) Pure-Integer Ball DFT Closure + D2 Gap Seal",
        "script": main_script,
        "script_sha256": main_sha,
        "stage_b_script": stage_b_script,
        "stage_b_script_sha256": stage_b_sha,
        "stage_a_checkpoint_sha256": stage_a_sha,
        "constants": {
            "M": M,
            "primes_M": PRIMES_M,
            "B": str(B),
            "S": str(S),
            "E_CUT": E_CUT,
            "DMAX": DMAX,
            "Q_LOW": Q_LOW,
            "Q_MID": Q_MID,
            "Q_HIGH_exclusive": Q_HIGH,
            "D_PRIOR": "20/17",
            "DELTA": "3/20",
            "CHARGE_DEN": "51/100",
            "D0": "5184/2257",
            "CAP_78": "4536/2257",
            "MAX_RHO": "756/383",
            "zero_numpy": True,
            "zero_complex128": True,
            "zero_float_in_bounds": True,
            "zero_bare_asserts": True,
        },
        "runtime": {
            "stage_a_ball_2d_dft_s": dt_sweep_s,
            "stage_b_head_1d_ball_aff_s": fmt_ms(dt_head),
            "stage_b_total_s": fmt_ms(total_dt),
        },
        "summary_2000_10000": s_2k_10k,
        "summary_10000_15187": s_10k_15187,
        "summary_2000_15187": s_all,
        "w17_comparison": w17_comparison,
        "rows_2000_15187": rows,
    }
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)
    json_sha = sha256_file(out_json)

    print("\n=== WAVE 19A-04 EXACT CERTIFIED TOTALS (scale S = 10^24, B = 10^40) ===")
    print(f"(2000, 10000]  ({s_2k_10k['n_primes']:3d} primes): final = {s_2k_10k['final_str']}  (S={s_2k_10k['final_S']})")
    print(f"  wheel={s_2k_10k['wheel_rho_exact_str']} | noaff={s_2k_10k['deep_rho_exact_noaff_str']} | aff_sav={s_2k_10k['aff_save_lo_stg_str']}")
    print(f"(10000, 15187) ({s_10k_15187['n_primes']:3d} primes): final = {s_10k_15187['final_str']}  (S={s_10k_15187['final_S']})")
    print(f"  wheel={s_10k_15187['wheel_rho_exact_str']} | noaff={s_10k_15187['deep_rho_exact_noaff_str']} | aff_sav={s_10k_15187['aff_save_lo_stg_str']}")
    print(f"(2000, 15187)  ({s_all['n_primes']:4d} primes): final = {s_all['final_str']}  (S={s_all['final_S']})")
    print(f"  wheel={s_all['wheel_rho_exact_str']} | noaff={s_all['deep_rho_exact_noaff_str']} | aff_sav={s_all['aff_save_lo_stg_str']}")
    print("\n=== COMPARISON VS WAVE 17 / WAVE 16 ===")
    print(f"w17 (2000, 10000]     : {fmt_S(w17_2k_10k_fin_S)}  (ball - w17 = {fmt_S(diff_2k_10k_S)})")
    print(f"w16 (10000, 17483)    : {fmt_S(w16_10k_17483_S)}  (ball_15187 - w16 = {fmt_S(diff_10k_S)})")
    print(f"combined ref 0.280247 : {fmt_S(w17_ref_combined_S)}  (ball - ref = {fmt_S(diff_all_S)})")
    print(f"c128 >= ball (qw_flat): {all_c128_qw_flat_geq_ball} (lt={n_c128_qw_flat_lt}, min={min_diff_f}, max={max_diff_f})")
    print(f"c128 >= ball (qw_rho) : {all_c128_qw_rho_geq_ball} (lt={n_c128_qw_rho_lt}, min={min_diff_r}, max={max_diff_r})")
    print(f"c128 >= ball (stg_fin): {all_c128_fin_geq_ball} (lt={n_c128_fin_lt}, min={min_diff_fin}, max={max_diff_fin})")
    print(f"\nMain script SHA-256 : {main_sha}")
    print(f"Stage B     SHA-256 : {stage_b_sha}")
    print(f"Stage A JSON SHA-256: {stage_a_sha}")
    print(f"Results JSON SHA-256: {json_sha}")
    print(f"Stage B runtime     : {fmt_ms(dt_head)}s")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
