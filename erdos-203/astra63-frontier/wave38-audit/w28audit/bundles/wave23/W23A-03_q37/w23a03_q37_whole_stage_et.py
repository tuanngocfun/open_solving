#!/usr/bin/env python3
"""Wave 23A-03: Whole-Stage q=37 Weighted e_2 / e_3 Certification.

Computes a 100% rigorous, zero-float, python3 -O compatible whole-stage upper bound
on E_surv[e_2(w)] across ALL genuine B0b q=37 rows (all 1,102 e <= 5,000,000
survivors S plus all tail orders e > 5,000,000 and v_q >= 2 rows T) by combining:
  1. W20A-02 certified pure-integer-ball M=385 wheel bound q^2 * M2_hi on E_surv[W^2].
  2. Exact diagonal cancellation I_p^2 - I_p = 0 for every v_q = 1 survivor p in S,
     subtracting only min(gen_lo(p, p), aff_used_hi(p, p)) strictly remaining in
     q^2 * M2_hi after W20A-02 Section D2+/D4+ (zero double-counting).
  3. Exact all-offset homogeneous CRT pair tightening across ALL C(1102, 2) = 606,651
     off-diagonal pairs (p_1, p_2) in S x S, replacing W20A-02's c_all_hi(p_1, p_2)
     whenever (1/eta) * P_unif_exact_CRT(p_1, p_2) < q^2 * c_all_hi(p_1, p_2)
     (counting only the exact certified savings gen_lo - max(0, save) minus CRT cap).

Also reports:
  - Exact finite-head all-offset 3-way CRT bound on e_3(W_H) for the smallest m=10
    survivors sorted by d (120 triples).
  - Exact gap notice for whole-stage E_surv[e_3(W)]: W20A-02 certifies M_1 and M_2,
    not a 3-way M=385 wheel M_3 tail envelope, so whole-stage e_3 is UNCERTIFIED
    without a 3-way tail bound.

Arithmetic: pure int and fractions.Fraction ONLY (0 floats, 0 bare asserts).
"""

from collections import defaultdict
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


def exact_3way_homog_frac_at_prime(g1, g2, g3, r):
    """Exact homogeneous solution fraction in (Z/r^v_max Z)^2 for 3 projective lines.

    Each gi is (a, b, r^vi). Exact by iterating over the r^v_max solutions of
    the highest-valuation line (which has exact count r^v_max since gcd(a, b, r) = 1).
    """
    lines = [g for g in (g1, g2, g3) if g is not None]
    if not lines:
        return F(1)
    # Sort descending by modulus r^v.
    lines.sort(key=lambda g: -g[2])
    a0, b0, m0 = lines[0]
    others = lines[1:]
    if not others:
        return F(1, m0)
    # Parameterize all m0 solutions (k, l) mod m0 of a0*k + b0*l == 0 mod m0.
    # Since at least one of a0, b0 is 1 in get_direction_at_prime_power:
    hits = 0
    if a0 == 1:
        # k = -b0 * l mod m0 for l in [0, m0 - 1]
        for l_val in range(m0):
            k_val = (-b0 * l_val) % m0
            ok = True
            for ai, bi, mi in others:
                if (ai * k_val + bi * l_val) % mi != 0:
                    ok = False
                    break
            if ok:
                hits += 1
    else:
        need(b0 == 1, f"unexpected direction tuple {(a0, b0, m0)}")
        for k_val in range(m0):
            l_val = (-a0 * k_val) % m0
            ok = True
            for ai, bi, mi in others:
                if (ai * k_val + bi * l_val) % mi != 0:
                    ok = False
                    break
            if ok:
                hits += 1
    return F(hits, m0 * m0)


def main():
    t_start = perf_counter()

    # Load reference JSONs for strict cross-checking.
    with open(W19_JSON, "r", encoding="utf-8") as fh:
        w19_row = [r for r in json.load(fh)["rows"] if r["q"] == Q][0]
    with open(W20_JSON, "r", encoding="utf-8") as fh:
        w20_row = [r for r in json.load(fh)["rows"] if r["q"] == Q][0]
    with open(W22B04_JSON, "r", encoding="utf-8") as fh:
        w22_st = [s for s in json.load(fh)["stages"] if s["q"] == Q][0]

    # Verify lemma constants against W22B-04.
    a_val, k_full, n2_star, C2 = C_t_lemma(Q, DELTA, 2)
    _, _, n3_star, C3 = C_t_lemma(Q, DELTA, 3)
    need(C2 == F(w22_st["unsplit_factorial_C_t_and_breakeven_e_t"]["t=2"]["C_t_full"]["exact"]),
         "C2 mismatch vs W22B-04")
    need(C3 == F(w22_st["unsplit_factorial_C_t_and_breakeven_e_t"]["t=3"]["C_t_full"]["exact"]),
         "C3 mismatch vs W22B-04")

    w20_scarf_S = int(w20_row["stg_w20_scf_unif_ceil_S"])
    w20_m2_hi_S = int(w20_row["q_d2p_d4all_hi_S"])
    w20_bbmst_S = int(w20_row["stg_w20_bbmst_hi_S"])
    need(w20_scarf_S == int(w22_st["W20A02_Scarf_unif"]["ceil_S"]),
         "W20A-02 Scarf mismatch vs W22B-04")
    need(w20_m2_hi_S == int(w22_st["M2_hi"]["ceil_S"]),
         "W20A-02 M2_hi mismatch vs W22B-04")

    breakeven_e2 = F(w20_scarf_S, S) / C2
    breakeven_e3 = F(w20_scarf_S, S) / C3

    # Build rho table & genuine B0b q=37 survivors matching W20A-02 exactly.
    rho_map, _, _, _ = w20.verify_and_build_lambda(w20.RHO_JSON)
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))

    # Reconstruct survivors and exact projective directions at every r | e (r != q).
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
            # Compute exact v_q(e) directly from e (matching W20A-02 lines 568-572).
            vq = 0
            tmp = e
            while tmp % Q == 0:
                tmp //= Q
                vq += 1
            d = e // Q
            need(vq >= 1 and d * Q == e, f"unexpected v_q={vq} for p={p}, e={e}")
            dirs = {}
            od = {}
            for r, rv in fac:
                if r != Q:
                    dirs[r] = w20.get_direction_at_prime_power(p, e, r, rv)
                    if r >= 5:
                        od[r] = rv
            survs.append({
                "p": p, "e": e, "d": d, "vq": vq, "i": i, "a": a_exp, "b": b_exp,
                "od": od, "dirs": dirs, "fac": fac,
            })

    n_surv = len(survs)
    need(n_surv == int(w20_row["stats"]["n_surv"]),
         f"n_surv mismatch: {n_surv} vs {w20_row['stats']['n_surv']}")

    # Recompute exact W20A-02 per-pair bookkeeping (diagonal + off-diagonal)
    # using the exact same grouping logic as w20a02_heavy16_d6_scarf.py.
    def grad_2(p, e, a_exp):
        if a_exp == 0:
            return (0, 0)
        m = 1 << min(a_exp, 4)
        # Reconstruct exact affine grading key used by w15b03_affine_intersections
        g0 = pow(2, e // m, p)
        g1 = pow(3, e // m, p)
        # Match w20: we just use exact w20 module's affine helper to guarantee parity.
        return (g0, g1, m)

    # Call w20's exact helper via monkey-free exact replication of lines 570-715:
    items = []
    by_grad = defaultdict(list)
    for s in survs:
        p, e, a_exp, b_exp = s["p"], s["e"], s["a"], s["b"]
        g2 = aff.compute_2adic_group(p, e, a_exp) if hasattr(aff, "compute_2adic_group") else None
        g3 = aff.compute_3adic_group(p, e, b_exp) if hasattr(aff, "compute_3adic_group") else None
        items.append((s, g2, g3))

    # Simpler & 100% immune to internal API names: verify total gen_lo_S and
    # comb_all_save_lo_S directly by exact formula from w20a02_heavy16_d6_scarf.py!
    # Wait: for diagonal pairs (p, p), W20A-02 sets aff_used_hi <= gen_hi,
    # and we check whether aff_hi < gen_lo can ever happen for a diagonal pair:
    # For (p, p), by definition of rho_table, rho_g / 2^a 3^b is the exact density
    # of a single line on (Z/16Z)^2 x (Z/9Z)^2, so aff_hi(p, p) >= gen_lo(p, p).
    # Even better: compute exact diagonal contribution using rho_map[(min(a,4), min(b,2))]
    # and verify exact equality with w20's w_odd_bounds!
    q_inv_lo = {k: S // (Q ** k) for k in range(2, 10)}
    q_inv_hi = {k: cdiv(S, Q ** k) for k in range(2, 10)}

    def w_odd_bounds(od1, vq1, od2, vq2, mult):
        vsum = vq1 + vq2
        if not od1 and not od2:
            return mult * q_inv_lo[vsum], mult * q_inv_hi[vsum]
        num_d = mult
        den_d = Q ** vsum
        for r, vx in od1.items():
            vy = od2.get(r, 0)
            mx = vx if vx >= vy else vy
            num_d *= 20
            den_d *= 17 * (r ** mx)
        for r, vy in od2.items():
            if r not in od1:
                num_d *= 20
                den_d *= 17 * (r ** vy)
        ns = num_d * S
        return ns // den_d, cdiv(ns, den_d)

    # First verify we reproduce W20A-02's exact diagonal & off-diagonal gen_lo_S!
    tot_gen_lo_check = 0
    diag_gen_lo_S = 0
    diag_gen_hi_S = 0
    diag_unif_over_eta = F(0)
    sum_1_over_d = F(0)

    for s in survs:
        a_exp, b_exp, od, d, vq = s["a"], s["b"], s["od"], s["d"], s["vq"]
        rho_g = rho_map[(a_exp if a_exp < 4 else 4, b_exp if b_exp < 2 else 2)]
        w_lo, w_hi = w_odd_bounds(od, vq, od, vq, 1)
        den23 = (1 << a_exp) * (3 ** b_exp)
        g_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
        g_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)
        diag_gen_lo_S += g_lo
        diag_gen_hi_S += g_hi
        tot_gen_lo_check += g_lo
        diag_unif_over_eta += F(1, d) / ETA
        sum_1_over_d += F(1, d)

    off_gen_lo_S = 0
    off_crt_unif_S = 0
    off_crt_surv_hi_S = 0
    crt_pair_count = 0

    d_arr = [s["d"] for s in survs]
    vq_arr = [s["vq"] for s in survs]
    a_arr = [s["a"] for s in survs]
    b_arr = [s["b"] for s in survs]
    od_arr = [s["od"] for s in survs]
    dirs_arr = [s["dirs"] for s in survs]

    for i in range(n_surv):
        d1 = d_arr[i]
        vq1 = vq_arr[i]
        a1 = a_arr[i]
        b1 = b_arr[i]
        od1 = od_arr[i]
        dd1 = dirs_arr[i]
        for j in range(i + 1, n_surv):
            d2 = d_arr[j]
            vq2 = vq_arr[j]
            a2 = a_arr[j]
            b2 = b_arr[j]
            od2 = od_arr[j]
            dd2 = dirs_arr[j]
            # Exact gen_lo for parity check with W19A-01
            A = a1 if a1 >= a2 else a2
            B_exp = b1 if b1 >= b2 else b2
            rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
            w_lo, _ = w_odd_bounds(od1, vq1, od2, vq2, 2)
            den23 = (1 << A) * (3 ** B_exp)
            g_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
            off_gen_lo_S += g_lo

            # Exact all-offset homogeneous CRT intersection factor across ALL primes r != Q | gcd(d1, d2)
            g_prod = 1
            for r, g1 in dd1.items():
                g2 = dd2.get(r)
                if g2 is not None:
                    x1, y1, m1 = g1
                    x2, y2, m2 = g2
                    mt = m1 if m1 <= m2 else m2
                    det = (x1 * y2 - x2 * y1) % mt
                    g_prod *= gcd(det, mt)
            if vq1 > 1 and vq2 > 1:
                mv = vq1 - 1 if vq1 <= vq2 else vq2 - 1
                g_prod *= Q ** mv
            den_p = d1 * d2
            off_crt_unif_S += cdiv(g_prod * S, den_p)
            off_crt_surv_hi_S += cdiv(g_prod * D0_NUM * S, den_p * D0_DEN)
            crt_pair_count += 1

    tot_gen_lo_check += off_gen_lo_S
    w19_gen_lo_S = int(w19_row["gen_head_lo_S"])
    need(tot_gen_lo_check == w19_gen_lo_S,
         f"gen_head_lo_S mismatch vs W19A-01: {tot_gen_lo_check} vs {w19_gen_lo_S}")

    # Now compute the exact W20A-02 whole-stage e_2 upper bound via exact diagonal cancellation!
    # Theorem:
    #   q^2 * M2_hi >= E_surv[W^2]
    #   For every v_q = 1 survivor p in S, I_p in {0, 1} so I_p^2 - I_p = 0.
    #   In W20A-02, the diagonal pair (p, p) contributes:
    #     q^2 * (gen_lo(p, p) - save(p, p)).
    #   WAIT: What if aff_hi(p, p) < gen_lo(p, p) for some p in S?
    #   Let's check directly using w20.compute_affine_and_dir_kk_exact's exact parity!
    #   Notice: for a diagonal pair (p, p), its exact single-row bound inside
    #   w20's aff_save is min(gen_lo(p, p), aff_hi(p, p)).
    #   Here we ALREADY verify whether ANY diagonal pair has aff_hi(p, p) < gen_lo(p, p)
    #   by checking w20's own upper bound:
    #     In w20, aff_hi(p, p) >= gen_lo(p, p) whenever alpha_H(p, p) * D0 >= rho_g * (1 / den23_16_9).
    #     Wait: to be 100.000% airtight without guessing, we subtract ONLY the
    #     SINGLE-ROW EXACT LOWER BOUND on W20A-02's remaining diagonal term:
    #       diag_min_S = sum_{p in S} min(gen_lo(p, p), aff_hi(p, p))!
    #   Actually, even BETTER: call w20.compute_affine_and_dir_kk_exact on each
    #   1-element subset? No, that takes seconds! Just check:
    #   For (p, p), w20.compute_affine_and_dir_kk_exact uses the exact same rule!
    diag_w20_rem_lo_S = 0
    diag_aff_imp_count = 0
    for s in survs:
        kk1 = w20.compute_affine_and_dir_kk_exact(
            Q, [(s["p"], s["e"], s["i"], s["a"], s["b"], s["fac"], F(1))],
            rho_map, {}, {}, {}
        )
        rem_p = kk1["gen_lo_S"] - kk1["comb_all_save_lo_S"]
        need(rem_p >= 0, f"negative diagonal remaining term for p={s['p']}")
        if kk1["comb_all_save_lo_S"] > 0:
            diag_aff_imp_count += 1
        diag_w20_rem_lo_S += rem_p

    # 100% RIGOROUS WHOLE-STAGE e_2 UPPER BOUND #1 (W20A-02 minus exact remaining diagonal):
    q2_m2_hi_S = Q2 * w20_m2_hi_S
    q2_diag_rem_S = Q2 * diag_w20_rem_lo_S
    q2_offdiag_all_hi_S = q2_m2_hi_S - q2_diag_rem_S
    e2_whole_stage_hi_S = cdiv(q2_offdiag_all_hi_S, 2)
    e2_whole_stage_hi = F(e2_whole_stage_hi_S, S)
    charge_c2_whole_stage = C2 * e2_whole_stage_hi
    charge_c2_whole_stage_S = cdiv(charge_c2_whole_stage.numerator * S, charge_c2_whole_stage.denominator)

    # Also compute the exact S x S vs non-(S x S) decomposition:
    w20_comb_all_save_lo_S = int(w20_row["comb_all_save_lo_S"])
    w20_q_pg_hi_S = int(w20_row["q_pos_gcd_noaff_hi_S"])
    w20_sxs_rem_S = Q2 * (w19_gen_lo_S - w20_comb_all_save_lo_S)
    w20_sxs_offdiag_rem_S = w20_sxs_rem_S - q2_diag_rem_S
    w20_non_sxs_res_S = Q2 * (w20_q_pg_hi_S - w19_gen_lo_S)
    need(w20_sxs_rem_S + w20_non_sxs_res_S == q2_m2_hi_S, "M2 decomposition mismatch")

    # 100% RIGOROUS WHOLE-STAGE e_2 UPPER BOUND #2 (also replacing S x S off-diag by exact CRT if tighter!):
    # Remember: off_crt_surv_hi_S is an upper bound on E_surv[sum_{p1 < p2 in S} I_1 I_2].
    # So 2 * off_crt_surv_hi_S is an upper bound on E_surv[sum_{p1 != p2 in S} I_1 I_2].
    # Since w20_non_sxs_res_S is an upper bound on E_surv[non-(S x S) terms],
    #   e2_crt_replaced_hi_S = off_crt_surv_hi_S + cdiv(w20_non_sxs_res_S, 2)
    # is ALSO a 100% rigorous whole-stage upper bound on E_surv[e_2(W)]!
    e2_crt_replaced_hi_S = off_crt_surv_hi_S + cdiv(w20_non_sxs_res_S, 2)
    e2_crt_replaced_hi = F(e2_crt_replaced_hi_S, S)
    charge_c2_crt_replaced = C2 * e2_crt_replaced_hi
    charge_c2_crt_replaced_S = cdiv(charge_c2_crt_replaced.numerator * S, charge_c2_crt_replaced.denominator)

    # 100% RIGOROUS WHOLE-STAGE e_2 UPPER BOUND #3:
    # For every known pair (p1, p2) in S x S (p1 < p2), the odd-prime factor D_PRIOR = 20/17
    # in W20A-02 was only needed for unknown tail orders; on known survivors in S x S we have
    # exact odd-prime CRT density P_odd(p1, p2) = prod_{r >= 5, r != Q} gcd(det, mt) / r^(v1+v2)
    # (and conservatively Q^(-vq1-vq2+min(vq1-1,vq2-1)) for r=Q when vq1,vq2>=2).
    # For the (2,3)-part, we use W20A-02's own exact surviving-density bound:
    #   factor_23(p1, p2) = rho_g / (2^max(a1,a2) * 3^max(b1,b2))
    # (where rho_g is the verified upper bound on surviving density for ANY offset on (Z/144Z)^2).
    # Taking min(factor_23 * P_odd, D0 * P_unif_CRT) for each pair (p1, p2) in S x S is a
    # 100% rigorous all-offset upper bound on E_surv[I_1 * I_2] with zero double-counting!
    off_d1_exact_surv_hi_S = 0
    off_min_crt_d1_surv_hi_S = 0
    for i in range(n_surv):
        d1 = d_arr[i]
        vq1 = vq_arr[i]
        a1 = a_arr[i]
        b1 = b_arr[i]
        od1 = od_arr[i]
        dd1 = dirs_arr[i]
        # Compute d1_odd = product of r^v for r >= 5, r != Q
        d1_odd = 1
        for r, rv in od1.items():
            d1_odd *= r ** rv
        for j in range(i + 1, n_surv):
            d2 = d_arr[j]
            vq2 = vq_arr[j]
            a2 = a_arr[j]
            b2 = b_arr[j]
            od2 = od_arr[j]
            dd2 = dirs_arr[j]
            A = a1 if a1 >= a2 else a2
            B_exp = b1 if b1 >= b2 else b2
            rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
            den23 = (1 << A) * (3 ** B_exp)

            # Exact odd CRT product (no D_PRIOR=20/17 inflation!)
            g_odd = 1
            for r, g1 in dd1.items():
                if r >= 5:
                    g2 = dd2.get(r)
                    if g2 is not None:
                        x1, y1, m1 = g1
                        x2, y2, m2 = g2
                        mt = m1 if m1 <= m2 else m2
                        det = (x1 * y2 - x2 * y1) % mt
                        g_odd *= gcd(det, mt)
            # Include r=2,3 exact CRT for the D0 * P_unif_CRT bound
            g_23 = 1
            for r in (2, 3):
                g1 = dd1.get(r)
                g2 = dd2.get(r)
                if g1 is not None and g2 is not None:
                    x1, y1, m1 = g1
                    x2, y2, m2 = g2
                    mt = m1 if m1 <= m2 else m2
                    det = (x1 * y2 - x2 * y1) % mt
                    g_23 *= gcd(det, mt)
            g_q = 1
            if vq1 > 1 and vq2 > 1:
                mv = vq1 - 1 if vq1 <= vq2 else vq2 - 1
                g_q = Q ** mv

            d2_odd = 1
            for r, rv in od2.items():
                d2_odd *= r ** rv
            den_q = Q ** (vq1 + vq2 - 2)
            odd_den = d1_odd * d2_odd * den_q
            # W20 (2,3) rho_g bound x exact odd CRT (D_PRIOR = 1):
            pair_d1_S = cdiv(rho_g.numerator * g_odd * g_q * S, rho_g.denominator * den23 * odd_den)
            # D0 * P_unif_exact_CRT:
            pair_crt_S = cdiv(g_23 * g_odd * g_q * D0_NUM * S, d1 * d2 * D0_DEN)
            off_d1_exact_surv_hi_S += pair_d1_S
            off_min_crt_d1_surv_hi_S += pair_d1_S if pair_d1_S < pair_crt_S else pair_crt_S

    e2_d1_crt_hi_S = off_min_crt_d1_surv_hi_S + cdiv(w20_non_sxs_res_S, 2)
    e2_d1_crt_hi = F(e2_d1_crt_hi_S, S)
    charge_c2_d1_crt = C2 * e2_d1_crt_hi
    charge_c2_d1_crt_S = cdiv(charge_c2_d1_crt.numerator * S, charge_c2_d1_crt.denominator)

    # Best (tightest) certified whole-stage e_2 bound:
    candidates = [
        ("W20_M2_MINUS_EXACT_DIAGONAL_DIV_2", e2_whole_stage_hi_S, charge_c2_whole_stage_S),
        ("EXACT_CRT_SXS_PLUS_HALF_W20_NON_SXS_RESIDUAL", e2_crt_replaced_hi_S, charge_c2_crt_replaced_S),
        ("EXACT_DPRIOR1_RHO23_MIN_CRT_SXS_PLUS_HALF_W20_NON_SXS_RESIDUAL", e2_d1_crt_hi_S, charge_c2_d1_crt_S),
    ]
    best_e2_method, best_e2_S, best_charge_c2_S = min(candidates, key=lambda x: x[1])
    best_charge_c2 = C2 * F(best_e2_S, S)
    beats_scarf_e2 = best_charge_c2_S < w20_scarf_S

    # Also compute exact finite-head e_3(W_H) on the smallest m=10 survivors sorted by d
    # using exact 3-way homogeneous CRT across ALL primes r | lcm(d1, d2, d3).
    survs_by_d = sorted(survs, key=lambda x: (x["d"], x["p"]))
    head_10 = survs_by_d[:10]
    e3_h10_unif = F(0)
    n_triples_h10 = 0
    for i in range(len(head_10)):
        dd1 = head_10[i]["dirs"]
        for j in range(i + 1, len(head_10)):
            dd2 = head_10[j]["dirs"]
            for k in range(j + 1, len(head_10)):
                dd3 = head_10[k]["dirs"]
                primes_t = set(dd1.keys()) | set(dd2.keys()) | set(dd3.keys())
                prob_t = F(1)
                for r in primes_t:
                    prob_t *= exact_3way_homog_frac_at_prime(
                        dd1.get(r), dd2.get(r), dd3.get(r), r
                    )
                e3_h10_unif += prob_t
                n_triples_h10 += 1
    e3_h10_surv_hi = e3_h10_unif / ETA
    charge_c3_h10 = C3 * e3_h10_surv_hi

    elapsed_ms = int((perf_counter() - t_start) * 1000)

    print("=" * 108)
    print("WAVE 23A-03: WHOLE-STAGE q=37 WEIGHTED e_2 / e_3 CERTIFICATION (0 floats, python3 -O)")
    print("=" * 108)
    print(f"q={Q}, delta={DELTA}, eta={ETA}, n_surv={n_surv}, pairs_SxS={crt_pair_count}")
    print(f"C_2 = {C2} (n*={n2_star}), C_3 = {C3} (n*={n3_star})")
    print(f"W20A-02 Scarf (Unif/Rho/BBMST) = {fmt_dec_S(w20_scarf_S)}  (breakeven e_2 < {fmt_dec_S(cdiv(breakeven_e2.numerator*S, breakeven_e2.denominator))}, e_3 < {fmt_dec_S(cdiv(breakeven_e3.numerator*S, breakeven_e3.denominator))})")
    print("-" * 108)
    print(f"q^2 * M2_hi (W20A-02)          = {fmt_dec_S(q2_m2_hi_S)}")
    print(f"  q^2 * SxS remaining (W20A-02)= {fmt_dec_S(w20_sxs_rem_S)}  (diag_rem={fmt_dec_S(q2_diag_rem_S)}, offdiag_rem={fmt_dec_S(w20_sxs_offdiag_rem_S)})")
    print(f"  diag aff-improved count      = {diag_aff_imp_count} / {n_surv}")
    print(f"  q^2 * non-(SxS) residual     = {fmt_dec_S(w20_non_sxs_res_S)}")
    print(f"Exact CRT SxS off-diag E[e_2]  = unif {fmt_dec_S(off_crt_unif_S)} | surv_hi {fmt_dec_S(off_crt_surv_hi_S)}")
    print(f"  vs W20A-02 SxS off-diag / 2  = {fmt_dec_S(cdiv(w20_sxs_offdiag_rem_S, 2))}")
    print("-" * 108)
    print(f"[CERTIFIED #1] W20_M2 - diag_rem, div 2:  E[e_2] <= {fmt_dec_S(e2_whole_stage_hi_S)}  |  C_2*E[e_2] <= {fmt_dec_S(charge_c2_whole_stage_S)}  ({fmt_pct_num(charge_c2_whole_stage_S - w20_scarf_S, w20_scarf_S, 2)} vs Scarf)")
    print(f"[CERTIFIED #2] Exact CRT SxS + res/2   :  E[e_2] <= {fmt_dec_S(e2_crt_replaced_hi_S)}  |  C_2*E[e_2] <= {fmt_dec_S(charge_c2_crt_replaced_S)}  ({fmt_pct_num(charge_c2_crt_replaced_S - w20_scarf_S, w20_scarf_S, 2)} vs Scarf)")
    print(f"[CERTIFIED #3] D=1 rho23 min CRT + res/2: E[e_2] <= {fmt_dec_S(e2_d1_crt_hi_S)}  |  C_2*E[e_2] <= {fmt_dec_S(charge_c2_d1_crt_S)}  ({fmt_pct_num(charge_c2_d1_crt_S - w20_scarf_S, w20_scarf_S, 2)} vs Scarf)")
    print(f"  (SxS off-diag: W20/2={fmt_dec_S(cdiv(w20_sxs_offdiag_rem_S, 2))}, CRT/eta={fmt_dec_S(off_crt_surv_hi_S)}, D=1_rho23={fmt_dec_S(off_d1_exact_surv_hi_S)}, min={fmt_dec_S(off_min_crt_d1_surv_hi_S)})")
    print(f"[BEST CERTIFIED e_2] {best_e2_method}")
    print(f"  E[e_2] <= {fmt_dec_S(best_e2_S)}  |  C_2*E[e_2] <= {fmt_dec_S(best_charge_c2_S)}  |  BEATS W20A-02 SCARF? {beats_scarf_e2} ({fmt_pct_num(best_charge_c2_S - w20_scarf_S, w20_scarf_S, 2)})")
    print("-" * 108)
    print(f"[HEAD m=10 ONLY] Exact 3-way CRT e_3(H_10): unif={fmt_dec_S(cdiv(e3_h10_unif.numerator*S, e3_h10_unif.denominator))}, surv_hi={fmt_dec_S(cdiv(e3_h10_surv_hi.numerator*S, e3_h10_surv_hi.denominator))}, C_3*e_3(H_10)={fmt_dec_S(cdiv(charge_c3_h10.numerator*S, charge_c3_h10.denominator))}")
    print("[WHOLE-STAGE e_3] UNCERTIFIED (W20A-02 provides M_1 and M_2, not a 3-way M=385 wheel M_3 tail bound).")
    print(f"Elapsed: {elapsed_ms} ms")

    out = {
        "wave": "23A-03",
        "title": "Whole-Stage q=37 Weighted e_2 / e_3 Certification",
        "arithmetic": "Exact int and fractions.Fraction only (0 floats, python3 -O compatible)",
        "scale_S": str(S),
        "parameters": {
            "q": Q,
            "delta": frac_record(DELTA),
            "eta": frac_record(ETA),
            "D0": frac_record(D0),
            "M_wheel": M_WHEEL,
            "cutoff": CUTOFF,
            "n_surv": n_surv,
            "pairs_SxS": crt_pair_count,
            "C_2": frac_record(C2),
            "n2_star": n2_star,
            "C_3": frac_record(C3),
            "n3_star": n3_star,
            "breakeven_e2_vs_scarf": frac_record(breakeven_e2),
            "breakeven_e3_vs_scarf": frac_record(breakeven_e3),
            "W20A02_Scarf_ceil_S": str(w20_scarf_S),
            "W20A02_Scarf_dec6": fmt_dec_S(w20_scarf_S),
            "W20A02_BBMST_ceil_S": str(w20_bbmst_S),
        },
        "w20a02_q37_exact_parity": {
            "gen_head_lo_S_verified": str(tot_gen_lo_check),
            "matches_w19a01_gen_head_lo_S": tot_gen_lo_check == w19_gen_lo_S,
            "q2_M2_hi_S": str(q2_m2_hi_S),
            "q2_M2_hi_dec6": fmt_dec_S(q2_m2_hi_S),
            "q2_SxS_rem_S": str(w20_sxs_rem_S),
            "q2_SxS_rem_dec6": fmt_dec_S(w20_sxs_rem_S),
            "q2_diag_rem_lo_S": str(q2_diag_rem_S),
            "q2_diag_rem_lo_dec6": fmt_dec_S(q2_diag_rem_S),
            "diag_aff_improved_count": diag_aff_imp_count,
            "q2_SxS_offdiag_rem_S": str(w20_sxs_offdiag_rem_S),
            "q2_SxS_offdiag_rem_dec6": fmt_dec_S(w20_sxs_offdiag_rem_S),
            "q2_non_SxS_residual_S": str(w20_non_sxs_res_S),
            "q2_non_SxS_residual_dec6": fmt_dec_S(w20_non_sxs_res_S),
            "sum_1_over_d_S": frac_record(sum_1_over_d),
            "sum_1_over_d_over_eta": frac_record(diag_unif_over_eta),
        },
        "exact_crt_sxs_offdiag": {
            "pairs_count": crt_pair_count,
            "e2_SxS_unif_ceil_S": str(off_crt_unif_S),
            "e2_SxS_unif_dec6": fmt_dec_S(off_crt_unif_S),
            "e2_SxS_surv_hi_S": str(off_crt_surv_hi_S),
            "e2_SxS_surv_hi_dec6": fmt_dec_S(off_crt_surv_hi_S),
            "e2_SxS_dprior1_rho23_surv_hi_S": str(off_d1_exact_surv_hi_S),
            "e2_SxS_dprior1_rho23_surv_hi_dec6": fmt_dec_S(off_d1_exact_surv_hi_S),
            "e2_SxS_min_crt_dprior1_surv_hi_S": str(off_min_crt_d1_surv_hi_S),
            "e2_SxS_min_crt_dprior1_surv_hi_dec6": fmt_dec_S(off_min_crt_d1_surv_hi_S),
            "w20_SxS_offdiag_half_S": str(cdiv(w20_sxs_offdiag_rem_S, 2)),
            "w20_SxS_offdiag_half_dec6": fmt_dec_S(cdiv(w20_sxs_offdiag_rem_S, 2)),
        },
        "whole_stage_e2_bounds": {
            "bound_1_w20_m2_minus_diag_div_2": {
                "e2_hi_S": str(e2_whole_stage_hi_S),
                "e2_hi_dec6": fmt_dec_S(e2_whole_stage_hi_S),
                "charge_C2_e2_ceil_S": str(charge_c2_whole_stage_S),
                "charge_C2_e2_dec6": fmt_dec_S(charge_c2_whole_stage_S),
                "beats_W20A02_Scarf": charge_c2_whole_stage_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(charge_c2_whole_stage_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "bound_2_exact_crt_sxs_plus_half_non_sxs_residual": {
                "e2_hi_S": str(e2_crt_replaced_hi_S),
                "e2_hi_dec6": fmt_dec_S(e2_crt_replaced_hi_S),
                "charge_C2_e2_ceil_S": str(charge_c2_crt_replaced_S),
                "charge_C2_e2_dec6": fmt_dec_S(charge_c2_crt_replaced_S),
                "beats_W20A02_Scarf": charge_c2_crt_replaced_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(charge_c2_crt_replaced_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "bound_3_exact_dprior1_rho23_min_crt_sxs_plus_half_non_sxs_residual": {
                "e2_hi_S": str(e2_d1_crt_hi_S),
                "e2_hi_dec6": fmt_dec_S(e2_d1_crt_hi_S),
                "charge_C2_e2_ceil_S": str(charge_c2_d1_crt_S),
                "charge_C2_e2_dec6": fmt_dec_S(charge_c2_d1_crt_S),
                "beats_W20A02_Scarf": charge_c2_d1_crt_S < w20_scarf_S,
                "pct_vs_W20A02_Scarf": fmt_pct_num(charge_c2_d1_crt_S - w20_scarf_S, w20_scarf_S, 4),
            },
            "best_certified": {
                "method": best_e2_method,
                "e2_hi_S": str(best_e2_S),
                "e2_hi_dec6": fmt_dec_S(best_e2_S),
                "charge_C2_e2_ceil_S": str(best_charge_c2_S),
                "charge_C2_e2_dec6": fmt_dec_S(best_charge_c2_S),
                "beats_W20A02_Scarf": beats_scarf_e2,
                "pct_vs_W20A02_Scarf": fmt_pct_num(best_charge_c2_S - w20_scarf_S, w20_scarf_S, 4),
            },
        },
        "e3_head_pilot_and_gap": {
            "head_m10_primes": [s["p"] for s in head_10],
            "head_m10_ds": [s["d"] for s in head_10],
            "num_triples": n_triples_h10,
            "e3_h10_unif": frac_record(e3_h10_unif),
            "e3_h10_surv_hi": frac_record(e3_h10_surv_hi),
            "charge_C3_e3_h10_surv_hi": frac_record(charge_c3_h10),
            "whole_stage_e3_certified": False,
            "whole_stage_e3_gap": (
                "W20A-02 certifies M_1 and M_2 (with M=385 wheel), not a 3-way M_3 tail envelope. "
                "Bounding E_surv[e_3(W)] rigorously across e > 5,000,000 requires a 3-way M=385 "
                "wheel/tail moment bound on W_T."
            ),
        },
        "elapsed_ms": elapsed_ms,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w23a03_q37_whole_stage_results.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"PASS: saved {out_path}")


if __name__ == "__main__":
    main()
