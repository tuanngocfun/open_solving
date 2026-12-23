#!/usr/bin/env python3
"""Wave 24B-01: q=37 Multiset v_q(v_q-1) Excess Audit & Tighter S x S Affine Check.

Audits the exact v_q(v_q - 1) diagonal excess on all 116 / 1,102 genuine B0b q=37
survivors with v_q(e) >= 2 (104 at v_q = 2, 12 at v_q = 3), AND tightens the S x S
off-diagonal upper bound using W20A-02's exact (Z/144Z)^2 affine surviving density
alpha_H (with D_PRIOR = 1 exact odd-prime CRT and full exact CRT), to determine
rigorously whether q=37 beats W20A-02 Scarf (0.030783) under BOTH:
  (A) indicator weighting I_p in {0, 1}, and
  (B) multiset weighting w_p = v_q(e) * I_p.

Arithmetic: pure int and fractions.Fraction ONLY (0 floats, 0 bare asserts, python3 -O).
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb, gcd
from time import perf_counter
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W20_DIR = "/working_dir/c_f1747e554a7d588a/wave20_pkg/W20A-02_heavy16"
W19_JSON = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-01/w19a01_heavy16_d2d4_results.json"
W20_JSON = "/working_dir/c_f1747e554a7d588a/wave20_pkg/W20A-02_heavy16/w20a02_heavy16_d6_scarf_results.json"
W22B04_JSON = "/working_dir/c_10fdf4694bd4e343/w22b04_threshold_split_results.json"
W23A03_JSON = "/working_dir/c_c50ef740ccc713b6/w23a03_q37_whole_stage_results.json"

sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W20_DIR)

import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w20a02_heavy16_d6_scarf as w20

Q = 37
Q2 = Q * Q
S = 10 ** 24
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D0_NUM = D0.numerator
D0_DEN = D0.denominator
CUTOFF = 5_000_000
M_WHEEL = 385


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def cdiv(a, b):
    return -((-a) // b)


def fmt_dec_S(scaled_int, scale=S, places=6):
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    p10 = 10 ** places
    n = (2 * v * p10 + scale) // (2 * scale)
    q_part, r_part = divmod(n, p10)
    sign = "-" if neg and n != 0 else ""
    return f"{sign}{q_part}.{r_part:0{places}d}"


def fmt_pct_num(num, den, places=4):
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    p10 = 10 ** places
    scaled = (2 * an * 100 * p10 + ad) // (2 * ad)
    q_part, r_part = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q_part}.{r_part:0{places}d}%"


def frac_record(fr):
    return {
        "exact": f"{fr.numerator}/{fr.denominator}",
        "ceil_S": str(cdiv(fr.numerator * S, fr.denominator)),
        "floor_S": str((fr.numerator * S) // fr.denominator),
        "dec6_ceil": fmt_dec_S(cdiv(fr.numerator * S, fr.denominator)),
        "dec6_floor": fmt_dec_S((fr.numerator * S) // fr.denominator),
    }


def C_t_lemma(q, delta, t):
    a = q * delta
    k = (a.numerator // a.denominator) + 1
    need(2 <= t <= k, f"t={t} out of range [2, {k}]")
    ta = t * a / (t - 1)
    n_star = max(k, ta.numerator // ta.denominator)
    c_val = (n_star - a) / (q * (1 - delta) * comb(n_star, t))
    return a, k, n_star, c_val


def main():
    t_start = perf_counter()

    with open(W19_JSON, "r", encoding="utf-8") as fh:
        w19_row = [r for r in json.load(fh)["rows"] if r["q"] == Q][0]
    with open(W20_JSON, "r", encoding="utf-8") as fh:
        w20_row = [r for r in json.load(fh)["rows"] if r["q"] == Q][0]
    with open(W22B04_JSON, "r", encoding="utf-8") as fh:
        w22_st = [s for s in json.load(fh)["stages"] if s["q"] == Q][0]
    with open(W23A03_JSON, "r", encoding="utf-8") as fh:
        w23 = json.load(fh)

    _, _, n2_star, C2 = C_t_lemma(Q, DELTA, 2)
    need(C2 == F(w22_st["unsplit_factorial_C_t_and_breakeven_e_t"]["t=2"]["C_t_full"]["exact"]),
         "C2 mismatch vs W22B-04")

    w20_scarf_S = int(w20_row["stg_w20_scf_unif_ceil_S"])
    w20_m2_hi_S = int(w20_row["q_d2p_d4all_hi_S"])
    w19_gen_lo_S = int(w19_row["gen_head_lo_S"])
    w20_comb_all_save_lo_S = int(w20_row["comb_all_save_lo_S"])
    w20_q_pg_hi_S = int(w20_row["q_pos_gcd_noaff_hi_S"])

    q2_m2_hi_S = Q2 * w20_m2_hi_S
    w20_sxs_rem_S = Q2 * (w19_gen_lo_S - w20_comb_all_save_lo_S)
    w20_non_sxs_res_S = Q2 * (w20_q_pg_hi_S - w19_gen_lo_S)
    need(w20_sxs_rem_S + w20_non_sxs_res_S == q2_m2_hi_S, "M2 decomposition mismatch")
    need(str(w20_non_sxs_res_S) == w23["w20a02_q37_exact_parity"]["q2_non_SxS_residual_S"],
         "non-(SxS) residual mismatch vs W23A-03")

    rho_map, _, _, _ = w20.verify_and_build_lambda(w20.RHO_JSON)
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))

    # Reconstruct all 1,102 genuine B0b q=37 survivors matching W20A-02 and W23A-03.
    survs = []
    for e, fac in h16.smooth_orders(Q, CUTOFF):
        v = dict(fac)
        a_exp, b_exp = v.get(2, 0), v.get(3, 0)
        for i in h16.branches(a_exp, b_exp):
            p = i * e + 1
            if gcd(p, M_WHEEL) != 1 or p not in ps_set:
                continue
            if pow(2, e, p) != 1 or pow(3, e, p) != 1:
                continue
            if any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((Q, 1),))):
                continue
            vq = 0
            tmp = e
            while tmp % Q == 0:
                tmp //= Q
                vq += 1
            d = e // Q
            need(vq >= 1 and d * Q == e, f"unexpected v_q={vq} for p={p}, e={e}")
            g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
            g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
            dirs = {}
            od = {}
            d_odd = 1
            for r, rv in fac:
                if r != Q:
                    dirs[r] = w20.get_direction_at_prime_power(p, e, r, rv)
                    if r >= 5:
                        od[r] = rv
                        d_odd *= r ** rv
            survs.append({
                "p": p, "e": e, "d": d, "vq": vq, "i": i,
                "a": a_exp, "b": b_exp, "g2": g2, "g3": g3,
                "od": od, "d_odd": d_odd, "dirs": dirs, "fac": fac,
            })

    n_surv = len(survs)
    need(n_surv == int(w20_row["stats"]["n_surv"]), f"n_surv mismatch: {n_surv}")

    # =====================================================================
    # PART 1: EXACT v_q(v_q - 1) DIAGONAL EXCESS AUDIT ON v_q >= 2 SURVIVORS
    # =====================================================================
    vq_counts = Counter(s["vq"] for s in survs)
    need(vq_counts[1] == 986 and vq_counts[2] == 104 and vq_counts[3] == 12,
         f"unexpected v_q counts: {dict(vq_counts)}")

    # Compute exact diagonal W20A-02 single-row surviving upper bound (for comparison)
    # and exact uniform probability 1/d = q/e, and exact D0/d = (1/eta)/d.
    # For a single prime p, W20A-02's contribution to E_surv[I_p] is bounded by:
    #   (a) unif/eta: D0 / d = D0 * q / e  (where d = e/q, so for vq=2, d is div by q)
    #   (b) rho_g / (2^a * 3^b * d_odd * q^(vq-1)): (Wait: in W20A-02, M_2 has q^2 * (1/q^(2*vq))
    #       = 1 / q^(2*(vq-1)) on the diagonal, NOT 1 / q^(vq-1)!)
    # CAREFUL! Check the exact exponent of q for a single survivor p with v_q >= 2!
    #   In the prime-stage model, a prime p with ord_p(2,3) = e has E_unif[I_p] = 1/e.
    #   In W20A-02's q-weighted sum W = q * sum_{p} I_p, E_unif[W] = q * sum 1/e = sum 1/d (d = e/q).
    #   On the diagonal of W^2, W20A-02 uses q^2 * (1/e_odd * 1/q^(2*vq)) = 1/(d_odd * 2^a * 3^b * q^(2*vq - 2)).
    #   WAIT: Why does W20A-02 have q^(2*vq) in the denominator of w_odd_bounds(p, p)?
    #   Because in W20A-02, the diagonal of (sum_p I_p)^2 is bounded by sum_p I_p * (1/q^(vq) * 1/q^(vq))?
    #   NO! Because for the SAME prime p, the lcm of two copies of e is e, NOT e*q^vq; W20A-02 puts q^(vq1+vq2)
    #   in the denominator of w_odd_bounds because it's the independence model on the q-part!
    #   For our audit, we MUST use the TRUE exact single-prime probability:
    #     E_unif[I_p] = q / e = 1 / d   (NO extra q^(vq-1) suppression!)
    #   AND the TRUE exact single-prime surviving density upper bound:
    #     E_surv[I_p] <= D0 * alpha_H(p,p) * (|H2|*|H3|)/(256*81*tail_den) * (1 / (d_odd * q^(vq-1)))
    #     = min(D0 / d,  D0 * alpha_H_single(p) * ... / (d_odd * q^(vq-1))).
    #   WAIT: let's check both D0 / d AND the tighter single-prime affine bound!
    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    def get_alpha_H(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = aff.compute_exact_alpha_for_H(pts2, pts3)
        return len(pts2), len(pts3), alpha_cache[akey]

    excess_unif_by_vq = {2: F(0), 3: F(0)}
    excess_surv_D0_by_vq = {2: F(0), 3: F(0)}
    excess_surv_tight_by_vq = {2: F(0), 3: F(0)}
    sum_ip_unif_by_vq = {2: F(0), 3: F(0)}
    sum_ip_surv_D0_by_vq = {2: F(0), 3: F(0)}
    sum_ip_surv_tight_by_vq = {2: F(0), 3: F(0)}

    # Also track the W20A-02 diagonal remaining term ONLY on vq=1 (to audit if W23A-03 subtracted
    # any vq>=2 diagonal incorrectly, which it would if w_p = v_q * I_p!).
    diag_w20_rem_vq1_S = 0
    diag_w20_rem_vqge2_S = 0
    diag_w20_rem_all_S = 0

    for s in survs:
        kk1 = w20.compute_affine_and_dir_kk_exact(
            Q, [(s["p"], s["e"], s["i"], s["a"], s["b"], s["fac"], F(1))],
            rho_map, alpha_cache, h2_cache, h3_cache
        )
        rem_p = kk1["gen_lo_S"] - kk1["comb_all_save_lo_S"]
        diag_w20_rem_all_S += rem_p
        if s["vq"] == 1:
            diag_w20_rem_vq1_S += rem_p
        else:
            diag_w20_rem_vqge2_S += rem_p

        if s["vq"] >= 2:
            vq = s["vq"]
            mult_exc = vq * (vq - 1)  # 2 for vq=2, 6 for vq=3
            p_unif = F(1, s["d"])     # = q / e
            p_surv_d0 = D0 * p_unif

            # Tighter single-prime surviving upper bound using exact alpha_H(p, p) and rho_g:
            a, b = s["a"], s["b"]
            rho_g = rho_map[(a if a < 4 else 4, b if b < 2 else 2)]
            den23 = (1 << a) * (3 ** b)
            odd_q_den = s["d_odd"] * (Q ** (vq - 1))
            sz2, sz3, alpha_H = get_alpha_H(s["g2"], s["g2"], s["g3"], s["g3"])
            tail_den = (1 << (a - 4 if a > 4 else 0)) * (3 ** (b - 2 if b > 2 else 0))
            p_surv_rho = rho_g / (den23 * odd_q_den)
            p_surv_aff = (D0 * alpha_H * sz2 * sz3) / (256 * 81 * tail_den * odd_q_den)
            p_surv_tight = min(p_surv_d0, p_surv_rho, p_surv_aff)

            sum_ip_unif_by_vq[vq] += p_unif
            sum_ip_surv_D0_by_vq[vq] += p_surv_d0
            sum_ip_surv_tight_by_vq[vq] += p_surv_tight
            excess_unif_by_vq[vq] += mult_exc * p_unif
            excess_surv_D0_by_vq[vq] += mult_exc * p_surv_d0
            excess_surv_tight_by_vq[vq] += mult_exc * p_surv_tight

    tot_excess_unif = excess_unif_by_vq[2] + excess_unif_by_vq[3]
    tot_excess_surv_D0 = excess_surv_D0_by_vq[2] + excess_surv_D0_by_vq[3]
    tot_excess_surv_tight = excess_surv_tight_by_vq[2] + excess_surv_tight_by_vq[3]

    # Note: e_2(w) = (W^2 - W)/2 adds excess/2 to E[e_2(w)]!
    e2_excess_unif = tot_excess_unif / 2
    e2_excess_surv_D0 = tot_excess_surv_D0 / 2
    e2_excess_surv_tight = tot_excess_surv_tight / 2

    # Sanity check vs W23A-03 diag_rem_lo_S:
    q2_diag_rem_all_S = Q2 * diag_w20_rem_all_S
    q2_diag_rem_vq1_S = Q2 * diag_w20_rem_vq1_S
    q2_diag_rem_vqge2_S = Q2 * diag_w20_rem_vqge2_S
    need(str(q2_diag_rem_all_S) == w23["w20a02_q37_exact_parity"]["q2_diag_rem_lo_S"],
         "q2_diag_rem_lo_S mismatch vs W23A-03")

    # =====================================================================
    # PART 2: TIGHTER S x S OFF-DIAGONAL BOUND WITH EXACT alpha_H & D_PRIOR=1
    # =====================================================================
    # Precompute alpha_H per gradient pair (g2, g3) x (g2', g3') — very fast!
    by_grad = defaultdict(list)
    for idx, s in enumerate(survs):
        by_grad[(s["g2"], s["g3"])].append(idx)
    grad_keys = list(by_grad.keys())

    # Cache (sz2*sz3, alpha_H.numerator*D0_NUM, alpha_H.denominator*D0_DEN) per grad-key pair
    grad_pair_info = {}
    for i1, gk1 in enumerate(grad_keys):
        for i2 in range(i1, len(grad_keys)):
            gk2 = grad_keys[i2]
            sz2, sz3, alpha_H = get_alpha_H(gk1[0], gk2[0], gk1[1], gk2[1])
            info = (sz2 * sz3, alpha_H.numerator * D0_NUM, alpha_H.denominator * D0_DEN)
            grad_pair_info[(gk1, gk2)] = info
            grad_pair_info[(gk2, gk1)] = info

    # Exact sums across all C(1102, 2) = 606,651 off-diagonal pairs (p1 < p2)
    off_crt_unif_S = 0
    off_crt_surv_D0_S = 0
    off_d1_rho23_S = 0
    off_d1_alphaH_S = 0
    off_min_w23_S = 0          # min(crt_surv_D0, d1_rho23) — reproduces W23A-03
    off_min_w24_S = 0          # min(crt_surv_D0, d1_rho23, d1_alphaH)

    # Also compute multiset-weighted off-diagonal S x S (weight vq1 * vq2):
    off_mult_min_w24_S = 0
    off_mult_excess_min_w24_S = 0  # sum (vq1*vq2 - 1) * pair_min_w24_S

    # Winner counts for min_w24
    win_counts = Counter()

    # Fast local arrays
    d_arr = [s["d"] for s in survs]
    vq_arr = [s["vq"] for s in survs]
    a_arr = [s["a"] for s in survs]
    b_arr = [s["b"] for s in survs]
    gk_arr = [(s["g2"], s["g3"]) for s in survs]
    dodd_arr = [s["d_odd"] for s in survs]
    dirs_arr = [s["dirs"] for s in survs]

    n_pairs = 0
    for i in range(n_surv):
        d1 = d_arr[i]
        vq1 = vq_arr[i]
        a1 = a_arr[i]
        b1 = b_arr[i]
        gk1 = gk_arr[i]
        d1_odd = dodd_arr[i]
        dd1 = dirs_arr[i]
        for j in range(i + 1, n_surv):
            d2 = d_arr[j]
            vq2 = vq_arr[j]
            a2 = a_arr[j]
            b2 = b_arr[j]
            gk2 = gk_arr[j]
            d2_odd = dodd_arr[j]
            dd2 = dirs_arr[j]

            A = a1 if a1 >= a2 else a2
            B_exp = b1 if b1 >= b2 else b2
            rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
            den23 = (1 << A) * (3 ** B_exp)

            # Exact CRT gcd factors
            g_odd = 1
            for r, g1 in dd1.items():
                if r >= 5:
                    g2 = dd2.get(r)
                    if g2 is not None:
                        x1, y1, m1 = g1
                        x2, y2, m2 = g2
                        mt = m1 if m1 <= m2 else m2
                        g_odd *= gcd((x1 * y2 - x2 * y1) % mt, mt)
            g_23 = 1
            for r in (2, 3):
                g1 = dd1.get(r)
                g2 = dd2.get(r)
                if g1 is not None and g2 is not None:
                    x1, y1, m1 = g1
                    x2, y2, m2 = g2
                    mt = m1 if m1 <= m2 else m2
                    g_23 *= gcd((x1 * y2 - x2 * y1) % mt, mt)
            g_q = 1
            if vq1 > 1 and vq2 > 1:
                mv = vq1 - 1 if vq1 <= vq2 else vq2 - 1
                g_q = Q ** mv

            den_q = Q ** (vq1 + vq2 - 2)
            odd_den = d1_odd * d2_odd * den_q
            g_odd_q = g_odd * g_q

            # (1) D0 * P_unif_exact_CRT
            p_unif_S = cdiv(g_23 * g_odd_q * S, d1 * d2)
            p_crt_S = cdiv(g_23 * g_odd_q * D0_NUM * S, d1 * d2 * D0_DEN)

            # (2) D_PRIOR=1 rho_g (2,3) x exact odd CRT
            p_rho_S = cdiv(rho_g.numerator * g_odd_q * S, rho_g.denominator * den23 * odd_den)

            # (3) D_PRIOR=1 exact (Z/144Z)^2 affine alpha_H x exact odd CRT
            num_n, an, ad = grad_pair_info[(gk1, gk2)]
            tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
            p_aff_S = cdiv(an * num_n * g_odd_q * S, ad * 256 * 81 * tail_den * odd_den)

            p_min23 = p_rho_S if p_rho_S < p_crt_S else p_crt_S
            if p_aff_S <= p_rho_S and p_aff_S <= p_crt_S:
                p_min24 = p_aff_S
                win_counts["d1_alphaH"] += 1
            elif p_rho_S <= p_crt_S:
                p_min24 = p_rho_S
                win_counts["d1_rho23"] += 1
            else:
                p_min24 = p_crt_S
                win_counts["crt_D0"] += 1

            off_crt_unif_S += p_unif_S
            off_crt_surv_D0_S += p_crt_S
            off_d1_rho23_S += p_rho_S
            off_d1_alphaH_S += p_aff_S
            off_min_w23_S += p_min23
            off_min_w24_S += p_min24

            w_pair = vq1 * vq2
            off_mult_min_w24_S += w_pair * p_min24
            if w_pair > 1:
                off_mult_excess_min_w24_S += (w_pair - 1) * p_min24
            n_pairs += 1

    need(n_pairs == 606651, f"pair count mismatch: {n_pairs}")
    need(str(off_min_w23_S) == w23["exact_crt_sxs_offdiag"]["e2_SxS_min_crt_dprior1_surv_hi_S"],
         "W23A-03 off_min_w23_S parity mismatch")

    # =====================================================================
    # PART 3: WHOLE-STAGE E[e_2] & C_2 * E[e_2] COMPARISON VS W20A-02 SCARF
    # =====================================================================
    half_res_S = cdiv(w20_non_sxs_res_S, 2)

    # (A) Indicator weighting I_p in {0, 1}
    e2_Ip_w23_S = off_min_w23_S + half_res_S
    c2_Ip_w23_S = cdiv((C2 * F(e2_Ip_w23_S, S)).numerator * S, (C2 * F(e2_Ip_w23_S, S)).denominator)

    e2_Ip_w24_S = off_min_w24_S + half_res_S
    c2_Ip_w24_S = cdiv((C2 * F(e2_Ip_w24_S, S)).numerator * S, (C2 * F(e2_Ip_w24_S, S)).denominator)

    # (B) Multiset weighting w_p = v_q * I_p (adding EXACT v_q(v_q-1)/2 diagonal excess
    #     AND (v_q1*v_q2 - 1) off-diagonal excess on S x S!)
    #     Also show "diag excess only" vs "diag + off-diag S x S excess" clearly.
    e2_exc_D0_half_S = cdiv(e2_excess_surv_D0.numerator * S, e2_excess_surv_D0.denominator)
    e2_exc_tight_half_S = cdiv(e2_excess_surv_tight.numerator * S, e2_excess_surv_tight.denominator)

    # B1: I_p whole-stage + diagonal v_q(v_q-1)/2 excess (using tight single-prime bound)
    e2_wp_diag_only_tight_S = e2_Ip_w24_S + e2_exc_tight_half_S
    c2_wp_diag_only_tight_S = cdiv((C2 * F(e2_wp_diag_only_tight_S, S)).numerator * S,
                                   (C2 * F(e2_wp_diag_only_tight_S, S)).denominator)

    # B2: I_p whole-stage + diagonal v_q(v_q-1)/2 excess (using conservative D0/d bound)
    e2_wp_diag_only_D0_S = e2_Ip_w24_S + e2_exc_D0_half_S
    c2_wp_diag_only_D0_S = cdiv((C2 * F(e2_wp_diag_only_D0_S, S)).numerator * S,
                                (C2 * F(e2_wp_diag_only_D0_S, S)).denominator)

    # B3: Full S x S multiset weighting (off_mult_min_w24 + diag_exc_tight/2 + half_res_S)
    #     NOTE: non-(S x S) residual is still from W20A-02 (I_p weighting on tail e > 5e6).
    e2_wp_sxs_mult_tight_S = off_mult_min_w24_S + e2_exc_tight_half_S + half_res_S
    c2_wp_sxs_mult_tight_S = cdiv((C2 * F(e2_wp_sxs_mult_tight_S, S)).numerator * S,
                                  (C2 * F(e2_wp_sxs_mult_tight_S, S)).denominator)

    elapsed_ms = int((perf_counter() - t_start) * 1000)

    print("=" * 108)
    print("WAVE 24B-01: q=37 MULTISET v_q(v_q-1) EXCESS AUDIT & TIGHTER S x S AFFINE CHECK (0 floats, python3 -O)")
    print("=" * 108)
    print(f"Survivors: n={n_surv} | v_q=1: {vq_counts[1]} | v_q=2: {vq_counts[2]} | v_q=3: {vq_counts[3]} | v_q>=2: {vq_counts[2]+vq_counts[3]}")
    print(f"W20A-02 Scarf (Unif/BBMST)   = {fmt_dec_S(w20_scarf_S)} ({w20_scarf_S})")
    print(f"W23A-03 best C_2*E[e_2] (I_p)= {fmt_dec_S(c2_Ip_w23_S)} ({fmt_pct_num(c2_Ip_w23_S - w20_scarf_S, w20_scarf_S, 4)} vs Scarf)")
    print("-" * 108)
    print("PART 1: v_q(v_q-1) DIAGONAL EXCESS ON 116 SURVIVORS WITH v_q >= 2")
    print(f"  v_q=2 (104 rows, mult=2): sum I_p unif={fmt_dec_S(cdiv(sum_ip_unif_by_vq[2].numerator*S, sum_ip_unif_by_vq[2].denominator))}, "
          f"D0/d={fmt_dec_S(cdiv(sum_ip_surv_D0_by_vq[2].numerator*S, sum_ip_surv_D0_by_vq[2].denominator))}, "
          f"tight={fmt_dec_S(cdiv(sum_ip_surv_tight_by_vq[2].numerator*S, sum_ip_surv_tight_by_vq[2].denominator))}")
    print(f"  v_q=3 ( 12 rows, mult=6): sum I_p unif={fmt_dec_S(cdiv(sum_ip_unif_by_vq[3].numerator*S, sum_ip_unif_by_vq[3].denominator))}, "
          f"D0/d={fmt_dec_S(cdiv(sum_ip_surv_D0_by_vq[3].numerator*S, sum_ip_surv_D0_by_vq[3].denominator))}, "
          f"tight={fmt_dec_S(cdiv(sum_ip_surv_tight_by_vq[3].numerator*S, sum_ip_surv_tight_by_vq[3].denominator))}")
    print(f"  TOTAL sum v_q(v_q-1) E[I_p]: unif={fmt_dec_S(cdiv(tot_excess_unif.numerator*S, tot_excess_unif.denominator))} | "
          f"D0/d={fmt_dec_S(cdiv(tot_excess_surv_D0.numerator*S, tot_excess_surv_D0.denominator))} | "
          f"tight={fmt_dec_S(cdiv(tot_excess_surv_tight.numerator*S, tot_excess_surv_tight.denominator))}")
    print(f"  e_2 = (W^2-W)/2 excess / 2 : unif={fmt_dec_S(cdiv(e2_excess_unif.numerator*S, e2_excess_unif.denominator))} | "
          f"D0/d={fmt_dec_S(e2_exc_D0_half_S)} | tight={fmt_dec_S(e2_exc_tight_half_S)}")
    print(f"  W20A-02 q^2*diag_rem_lo_S  : all={fmt_dec_S(q2_diag_rem_all_S)} (vq=1: {fmt_dec_S(q2_diag_rem_vq1_S)}, vq>=2: {fmt_dec_S(q2_diag_rem_vqge2_S)})")
    print("-" * 108)
    print("PART 2: TIGHTER S x S OFF-DIAGONAL (606,651 PAIRS)")
    print(f"  CRT unif                    : {fmt_dec_S(off_crt_unif_S)}")
    print(f"  CRT D0 (W23A-03 #2)         : {fmt_dec_S(off_crt_surv_D0_S)}")
    print(f"  D=1 rho_g (2,3)             : {fmt_dec_S(off_d1_rho23_S)}")
    print(f"  D=1 exact alpha_H (Z/144Z)^2: {fmt_dec_S(off_d1_alphaH_S)}")
    print(f"  min(CRT D0, D=1 rho_g) [W23]: {fmt_dec_S(off_min_w23_S)}")
    print(f"  min(CRT D0, rho_g, alpha_H) : {fmt_dec_S(off_min_w24_S)}  (delta vs W23: {fmt_dec_S(off_min_w24_S - off_min_w23_S)})")
    print(f"  Pair winner counts          : {dict(win_counts)}")
    print(f"  Multiset (vq1*vq2-1) excess : {fmt_dec_S(off_mult_excess_min_w24_S)}")
    print("-" * 108)
    print("PART 3: WHOLE-STAGE C_2 * E[e_2] VERDICT VS W20A-02 SCARF (0.030783)")
    print(f"  [I_p  W23A-03]       E[e_2]<={fmt_dec_S(e2_Ip_w23_S)} | C_2*E[e_2]<={fmt_dec_S(c2_Ip_w23_S)} | {fmt_pct_num(c2_Ip_w23_S - w20_scarf_S, w20_scarf_S, 4)} | BEATS={c2_Ip_w23_S < w20_scarf_S}")
    print(f"  [I_p  W24B-01 affH]  E[e_2]<={fmt_dec_S(e2_Ip_w24_S)} | C_2*E[e_2]<={fmt_dec_S(c2_Ip_w24_S)} | {fmt_pct_num(c2_Ip_w24_S - w20_scarf_S, w20_scarf_S, 4)} | BEATS={c2_Ip_w24_S < w20_scarf_S}")
    print(f"  [w_p  +diag tight]   E[e_2]<={fmt_dec_S(e2_wp_diag_only_tight_S)} | C_2*E[e_2]<={fmt_dec_S(c2_wp_diag_only_tight_S)} | {fmt_pct_num(c2_wp_diag_only_tight_S - w20_scarf_S, w20_scarf_S, 4)} | BEATS={c2_wp_diag_only_tight_S < w20_scarf_S}")
    print(f"  [w_p  +diag D0/d]    E[e_2]<={fmt_dec_S(e2_wp_diag_only_D0_S)} | C_2*E[e_2]<={fmt_dec_S(c2_wp_diag_only_D0_S)} | {fmt_pct_num(c2_wp_diag_only_D0_S - w20_scarf_S, w20_scarf_S, 4)} | BEATS={c2_wp_diag_only_D0_S < w20_scarf_S}")
    print(f"  [w_p  +diag+offSxS]  E[e_2]<={fmt_dec_S(e2_wp_sxs_mult_tight_S)} | C_2*E[e_2]<={fmt_dec_S(c2_wp_sxs_mult_tight_S)} | {fmt_pct_num(c2_wp_sxs_mult_tight_S - w20_scarf_S, w20_scarf_S, 4)} | BEATS={c2_wp_sxs_mult_tight_S < w20_scarf_S}")
    print(f"Elapsed: {elapsed_ms} ms")

    out = {
        "wave": "24B-01",
        "title": "q=37 Multiset v_q(v_q-1) Excess Audit & Tighter S x S Affine Check",
        "arithmetic": "Exact int and fractions.Fraction only (0 floats, 0 bare asserts, python3 -O)",
        "scale_S": str(S),
        "parameters": {
            "q": Q,
            "delta": frac_record(DELTA),
            "eta": frac_record(ETA),
            "D0": frac_record(D0),
            "cutoff": CUTOFF,
            "M_wheel": M_WHEEL,
            "n_surv": n_surv,
            "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
            "pairs_SxS": n_pairs,
            "C_2": frac_record(C2),
            "W20A02_Scarf_ceil_S": str(w20_scarf_S),
            "W20A02_Scarf_dec6": fmt_dec_S(w20_scarf_S),
            "q2_non_SxS_residual_S": str(w20_non_sxs_res_S),
            "half_non_SxS_residual_S": str(half_res_S),
        },
        "part1_vq_diagonal_excess_audit": {
            "vq2_count": vq_counts[2],
            "vq3_count": vq_counts[3],
            "vq_ge2_count": vq_counts[2] + vq_counts[3],
            "vq2_sum_Ip_unif": frac_record(sum_ip_unif_by_vq[2]),
            "vq2_sum_Ip_surv_D0": frac_record(sum_ip_surv_D0_by_vq[2]),
            "vq2_sum_Ip_surv_tight": frac_record(sum_ip_surv_tight_by_vq[2]),
            "vq3_sum_Ip_unif": frac_record(sum_ip_unif_by_vq[3]),
            "vq3_sum_Ip_surv_D0": frac_record(sum_ip_surv_D0_by_vq[3]),
            "vq3_sum_Ip_surv_tight": frac_record(sum_ip_surv_tight_by_vq[3]),
            "total_vq_vq_minus_1_excess_unif": frac_record(tot_excess_unif),
            "total_vq_vq_minus_1_excess_surv_D0": frac_record(tot_excess_surv_D0),
            "total_vq_vq_minus_1_excess_surv_tight": frac_record(tot_excess_surv_tight),
            "e2_half_excess_unif": frac_record(e2_excess_unif),
            "e2_half_excess_surv_D0": frac_record(e2_excess_surv_D0),
            "e2_half_excess_surv_tight": frac_record(e2_excess_surv_tight),
            "w20_q2_diag_rem_all_S": str(q2_diag_rem_all_S),
            "w20_q2_diag_rem_vq1_S": str(q2_diag_rem_vq1_S),
            "w20_q2_diag_rem_vqge2_S": str(q2_diag_rem_vqge2_S),
        },
        "part2_tighter_sxs_offdiag": {
            "pairs_count": n_pairs,
            "off_crt_unif_S": str(off_crt_unif_S),
            "off_crt_unif_dec6": fmt_dec_S(off_crt_unif_S),
            "off_crt_surv_D0_S": str(off_crt_surv_D0_S),
            "off_crt_surv_D0_dec6": fmt_dec_S(off_crt_surv_D0_S),
            "off_d1_rho23_S": str(off_d1_rho23_S),
            "off_d1_rho23_dec6": fmt_dec_S(off_d1_rho23_S),
            "off_d1_alphaH_S": str(off_d1_alphaH_S),
            "off_d1_alphaH_dec6": fmt_dec_S(off_d1_alphaH_S),
            "off_min_w23_S": str(off_min_w23_S),
            "off_min_w23_dec6": fmt_dec_S(off_min_w23_S),
            "off_min_w24_S": str(off_min_w24_S),
            "off_min_w24_dec6": fmt_dec_S(off_min_w24_S),
            "delta_w24_minus_w23_S": str(off_min_w24_S - off_min_w23_S),
            "delta_w24_minus_w23_dec6": fmt_dec_S(off_min_w24_S - off_min_w23_S),
            "pair_winner_counts": dict(win_counts),
            "off_mult_min_w24_S": str(off_mult_min_w24_S),
            "off_mult_min_w24_dec6": fmt_dec_S(off_mult_min_w24_S),
            "off_mult_excess_min_w24_S": str(off_mult_excess_min_w24_S),
            "off_mult_excess_min_w24_dec6": fmt_dec_S(off_mult_excess_min_w24_S),
        },
        "part3_whole_stage_verdicts": {
            "Ip_w23a03_baseline": {
                "e2_hi_S": str(e2_Ip_w23_S),
                "e2_hi_dec6": fmt_dec_S(e2_Ip_w23_S),
                "charge_C2_e2_ceil_S": str(c2_Ip_w23_S),
                "charge_C2_e2_dec6": fmt_dec_S(c2_Ip_w23_S),
                "beats_W20A02_Scarf": c2_Ip_w23_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(c2_Ip_w23_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "Ip_w24b01_alphaH": {
                "e2_hi_S": str(e2_Ip_w24_S),
                "e2_hi_dec6": fmt_dec_S(e2_Ip_w24_S),
                "charge_C2_e2_ceil_S": str(c2_Ip_w24_S),
                "charge_C2_e2_dec6": fmt_dec_S(c2_Ip_w24_S),
                "beats_W20A02_Scarf": c2_Ip_w24_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(c2_Ip_w24_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "wp_diag_excess_only_tight": {
                "e2_hi_S": str(e2_wp_diag_only_tight_S),
                "e2_hi_dec6": fmt_dec_S(e2_wp_diag_only_tight_S),
                "charge_C2_e2_ceil_S": str(c2_wp_diag_only_tight_S),
                "charge_C2_e2_dec6": fmt_dec_S(c2_wp_diag_only_tight_S),
                "beats_W20A02_Scarf": c2_wp_diag_only_tight_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(c2_wp_diag_only_tight_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "wp_diag_excess_only_D0": {
                "e2_hi_S": str(e2_wp_diag_only_D0_S),
                "e2_hi_dec6": fmt_dec_S(e2_wp_diag_only_D0_S),
                "charge_C2_e2_ceil_S": str(c2_wp_diag_only_D0_S),
                "charge_C2_e2_dec6": fmt_dec_S(c2_wp_diag_only_D0_S),
                "beats_W20A02_Scarf": c2_wp_diag_only_D0_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(c2_wp_diag_only_D0_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "wp_diag_and_sxs_offdiag_multiset_tight": {
                "e2_hi_S": str(e2_wp_sxs_mult_tight_S),
                "e2_hi_dec6": fmt_dec_S(e2_wp_sxs_mult_tight_S),
                "charge_C2_e2_ceil_S": str(c2_wp_sxs_mult_tight_S),
                "charge_C2_e2_dec6": fmt_dec_S(c2_wp_sxs_mult_tight_S),
                "beats_W20A02_Scarf": c2_wp_sxs_mult_tight_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(c2_wp_sxs_mult_tight_S - w20_scarf_S, w20_scarf_S, 4),
                "caveat": "Non-(S x S) residual is still W20A-02's I_p-weighted bound on e > 5,000,000 tail; rigorous full multiset w_p tail bound requires re-weighting the M=385 tail envelope for v_q >= 2."
            },
        },
        "elapsed_ms": elapsed_ms,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w24b01_q37_vq_audit_results.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"PASS: saved {out_path}")


if __name__ == "__main__":
    main()
