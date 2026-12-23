#!/usr/bin/env python3
"""Wave 23B-03: Exact Joint w_joint = D^{1_{e5+e7>0}} Model B Pure-Integer-Ball DFT Reprice on (1000, 2000].

Replaces the separate-stage q=5, q=7 local factors F_5(20/17) * F_7(20/17) = 5819/1734
with the TRUE exact joint (5, 7) block factor inside the M = 385 pure-integer-ball DFT (B = 10^40):
  F_{5,7}^{joint}(x5, y5, x7, y7; D) = (1 - D) + D * F_5(x5, y5; 1) * F_7(x7, y7; 1)
  (trivial character: 166/51; ratio to separate product: 5644/5819).

Matched W19A-03 parameters on all 135 primes in (1000, 2000] (1009..1999) for apples-to-apples comparison:
  - S = 10^24, B = 10^40, DELTA = 3/20, D_PRIOR = 20/17, CHARGE_DEN = 51/100, D0 = 5184/2257
  - M_WHEEL = 385, DIR_PRIMES = (5, 7, 11)
  - s_max = 12, t_max = 7, dmax = 500, cutoff = 5_000_000

Directly computes:
  1. Exact Model B pure-integer-ball 2D DFT (B=10^40, S=10^24, M=385) using upper-triangular symmetry
     and 2-worker multiprocessing, initialized from F_{5,7}^{joint} ball table.
  2. Exact Model B C1/C2-split D2+D6 positive-gcd subtraction:
       - C1 (v5 == 0 and v7 == 0): f57_vec(0,0) = (1 - D) + D * f_5(0;1) * f_7(0;1)
       - C2 (v5 > 0 or v7 > 0):    f57_vec(v5,v7) = D * f_5(v5;1) * f_7(v7;1)
     with exact Mobius inversion weights h_{5,7}(5^{u5} * 7^{u7}), avoiding D^2 over-subtraction.
  3. Exact Model B surviving-head affine (Z/144Z)^2 + D4 deterministic direction buckets (r in {5,7,11}).
  4. Apples-to-apples comparison against W19A-03 Model A slice on (1000, 2000].

Guarantees: ZERO bare asserts, ZERO floats anywhere (even timing uses monotonic_ns), python3 -O clean.
Keep Erdos #203 OPEN and Pure/Cube separate.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd
from multiprocessing import Pool
from operator import mul
from time import monotonic_ns
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18_DIR = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations"
W19A02_DIR = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-02"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W19A03_JSON = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-03/w19a03_midband_500_2000_results.json"

sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18_DIR)
sys.path.insert(0, W19A02_DIR)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w18a06_pos_gcd_dir_buckets as w18
import w19a02_midband_101_500_d2d4 as w19

# ---------- Pinned Schedule Constants ----------
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
M_WHEEL = 385
PRIMES_M = [5, 7, 11]
DIR_PRIMES = (5, 7, 11)

# Exact matched W19A-03 parameters for (1000, 2000]
S_MAX = 12
T_MAX = 7
DMAX = 500
UNIFORM_CUTOFF = 5_000_000

BALL_ONE = w17.BALL_ONE
b_add = w17.b_add
b_mul = w17.b_mul
b_from_frac = w17.b_from_frac
b_scale_frac = w17.b_scale_frac
cdiv = w17.cdiv
fdiv = w17.fdiv
check = w19.check
q_to_stg_hi = w19.q_to_stg_hi
q_to_stg_lo = w19.q_to_stg_lo


def now_ms():
    return monotonic_ns() // 1_000_000


def fmt_dec_floor(scaled_int, scale=S, places=6):
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    q, r = divmod(v, scale)
    frac_scaled = (r * (10 ** places)) // scale
    return f"{'-' if neg else ''}{q}.{frac_scaled:0{places}d}"


def fmt_dec_ceil(scaled_int, scale=S, places=6):
    if scaled_int < 0:
        return "-" + fmt_dec_floor(-scaled_int, scale, places)
    p10 = 10 ** places
    n = cdiv(scaled_int * p10, scale)
    q, r = divmod(n, p10)
    return f"{q}.{r:0{places}d}"


def fmt_pct_num(num, den, places=4):
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    p10 = 10 ** places
    scaled = (2 * an * 100 * p10 + ad) // (2 * ad)
    q, r = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q}.{r:0{places}d}%"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------- Joint (5, 7) Mobius Inversion & Audit ----------
def h_57_joint(u5, u7, D):
    """Exact Mobius inversion of W(u5, u7) = 1 if (u5,u7)==(0,0) else 5^u5 * 7^u7 / D."""
    if u5 == 0 and u7 == 0:
        return F(1)
    inv_D = F(1) / D
    if u5 == 1 and u7 == 0:
        return inv_D * 5 - 1
    if u5 == 0 and u7 == 1:
        return inv_D * 7 - 1
    if u5 == 1 and u7 == 1:
        return inv_D * 23 + 1
    if u5 >= 2 and u7 == 0:
        return inv_D * (5 ** u5 - 5 ** (u5 - 1))
    if u5 == 0 and u7 >= 2:
        return inv_D * (7 ** u7 - 7 ** (u7 - 1))
    if u5 >= 2 and u7 == 1:
        return inv_D * 6 * (5 ** u5 - 5 ** (u5 - 1))
    if u5 == 1 and u7 >= 2:
        return inv_D * 4 * (7 ** u7 - 7 ** (u7 - 1))
    return inv_D * (5 ** u5 - 5 ** (u5 - 1)) * (7 ** u7 - 7 ** (u7 - 1))


def audit_model_b_identities():
    def F_r(r, D):
        return 1 + D * F(3 * r - 1, (r - 1) ** 2)

    F5_1 = F_r(5, F(1))
    F7_1 = F_r(7, F(1))
    F5_D = F_r(5, D_PRIOR)
    F7_D = F_r(7, D_PRIOR)
    F5_F7_sep = F5_D * F7_D
    F57_joint = 1 + D_PRIOR * (F5_1 * F7_1 - 1)
    check(F5_1 == F(15, 8) and F7_1 == F(14, 9), "Unexpected F5(1)/F7(1)")
    check(F5_F7_sep == F(5819, 1734), "Unexpected F5*F7(20/17)")
    check(F57_joint == F(166, 51), "Unexpected F57_joint(20/17)")
    check(F57_joint / F5_F7_sep == F(5644, 5819), "Unexpected ratio")

    n_mobius = 0
    for u5 in range(6):
        for u7 in range(5):
            s = F(0)
            for a in range(u5 + 1):
                for b in range(u7 + 1):
                    hv = h_57_joint(a, b, D_PRIOR)
                    check(hv > 0, f"Nonpositive h_57_joint({a},{b})={hv}")
                    s += hv
            exp = F(1) if (u5 == 0 and u7 == 0) else F((5 ** u5) * (7 ** u7)) / D_PRIOR
            check(s == exp, f"Mobius mismatch at ({u5},{u7}): {s} != {exp}")
            n_mobius += 1
    return {
        "F5_1": str(F5_1),
        "F7_1": str(F7_1),
        "F5_F7_sep": str(F5_F7_sep),
        "F57_joint": str(F57_joint),
        "ratio_joint_over_sep": str(F57_joint / F5_F7_sep),
        "mobius_cases_verified": n_mobius,
        "mass_ratio_1_check": "verified_termwise_1_at_00_and_single_prime_active",
    }


def _build_local_2d_table_D(psi, r, D):
    M = len(psi)
    rmod = r % M
    u_list = sorted({psi[c][rmod] for c in range(M)})
    idx = [u_list.index(psi[c][rmod]) for c in range(M)]
    n = len(u_list)
    tab = [[None] * n for _ in range(n)]
    for i, x in enumerate(u_list):
        for j in range(i, n):
            y = u_list[j]
            val = w17.local_F_2d_ball(r, x, y, D)
            tab[i][j] = val
            tab[j][i] = val
    return idx, tab


def build_local_2d_joint_57_table(psi, D):
    """Exact ball lookup table for F_{5,7}^{joint}(x5, y5, x7, y7; D) = (1-D) + D*F_5(1)*F_7(1)."""
    M = len(psi)
    idx5, tab5 = _build_local_2d_table_D(psi, 5, F(1))
    idx7, tab7 = _build_local_2d_table_D(psi, 7, F(1))
    pair_keys = [(idx5[i], idx7[i]) for i in range(M)]
    u_pairs = sorted(set(pair_keys))
    p_idx = [u_pairs.index(k) for k in pair_keys]
    n = len(u_pairs)
    one_minus_D = b_from_frac(1 - D)
    tab = [[None] * n for _ in range(n)]
    for a in range(n):
        i5, i7 = u_pairs[a]
        for b in range(a, n):
            j5, j7 = u_pairs[b]
            prod_1 = b_mul(tab5[i5][j5], tab7[i7][j7])
            val = b_add(one_minus_D, b_scale_frac(prod_1, D))
            tab[a][b] = val
            tab[b][a] = val
    return p_idx, tab


# ---------- Fast Symmetric Pure-Integer-Ball 2D DFT (Model B) ----------
_G_B_RHO = None
_G_P57_IDX = None
_G_P57_TAB = None
_G_PRIOR_TABLES = None
_G_Q_TABLES = None
_G_ALL_ODD_GE11 = None
_G_TARGET_QS = None
_G_TARGET_SET = None


def _ball_2d_row_chunk_modelb(rows):
    """Pure-integer B=10^40 2D ball DFT sweep for Model B on upper-triangular rows i in rows, j >= i."""
    B_rho = _G_B_RHO
    p57_idx = _G_P57_IDX
    p57_tab = _G_P57_TAB
    prior_tables = _G_PRIOR_TABLES
    q_tables = _G_Q_TABLES
    all_odd_ge11 = _G_ALL_ODD_GE11
    target_qs = _G_TARGET_QS
    target_set = _G_TARGET_SET
    M = M_WHEEL

    # Pre-split odd primes >= 11 into segments between target q's
    segs = []
    cur = []
    for r in all_odd_ge11:
        if r in target_set:
            segs.append((cur, r))
            cur = []
        cur.append(r)

    seg_data = []
    for rlist, q in segs:
        tabs = [prior_tables[r] for r in rlist]
        qidx, qtab = q_tables[q]
        seg_data.append((q, tabs, qidx, qtab))

    re_acc = {q: 0 for q in target_qs}
    rad_acc = {q: 0 for q in target_qs}
    _B = B

    for i in rows:
        br_row = B_rho[i]
        p57_i = p57_tab[p57_idx[i]]
        for j in range(i, M):
            w = 1 if i == j else 2
            br_r, br_i, br_e = br_row[j]
            bm = (br_r if br_r >= 0 else -br_r) + (br_i if br_i >= 0 else -br_i)

            # Initialize prefix with exact joint (5, 7) block factor F_{5,7}^{joint}
            pr, pi, pe = p57_i[p57_idx[j]]
            for q, tabs, qidx, qtab in seg_data:
                for idx_r, tab_r in tabs:
                    fr, fi, fe = tab_r[idx_r[i]][idx_r[j]]
                    rr = pr * fr - pi * fi
                    ii = pr * fi + pi * fr
                    nr = rr // _B
                    ni = ii // _B
                    if pe == 0 and fe == 0:
                        pe = 0 if (rr == nr * _B and ii == ni * _B) else 2
                    else:
                        mp = (pr if pr >= 0 else -pr) + (pi if pi >= 0 else -pi)
                        mf = (fr if fr >= 0 else -fr) + (fi if fi >= 0 else -fi)
                        pe = (pe * mf + fe * mp + pe * fe + _B - 1) // _B + 2
                    pr, pi = nr, ni

                # Multiply by qtab (without mutating running prefix pr, pi, pe)
                fr, fi, fe = qtab[qidx[i]][qidx[j]]
                rr = pr * fr - pi * fi
                ii = pr * fi + pi * fr
                mr = rr // _B
                mi = ii // _B
                if pe == 0 and fe == 0:
                    me = 0 if (rr == mr * _B and ii == mi * _B) else 2
                else:
                    mp = (pr if pr >= 0 else -pr) + (pi if pi >= 0 else -pi)
                    mf = (fr if fr >= 0 else -fr) + (fi if fi >= 0 else -fi)
                    me = (pe * mf + fe * mp + pe * fe + _B - 1) // _B + 2

                # Real part of B_rho[i][j] * mat at scale B^2
                mm = (mr if mr >= 0 else -mr) + (mi if mi >= 0 else -mi)
                tr_re = br_r * mr - br_i * mi
                tr_rad = br_e * mm + me * bm + br_e * me
                if w == 2:
                    re_acc[q] += tr_re * 2
                    rad_acc[q] += tr_rad * 2
                else:
                    re_acc[q] += tr_re
                    rad_acc[q] += tr_rad

    return re_acc, rad_acc


def compute_exact_modelb_dft_all_fast(target_qs, psi, c1, c2, all_ps, n_workers):
    global _G_B_RHO, _G_P57_IDX, _G_P57_TAB, _G_PRIOR_TABLES, _G_Q_TABLES
    global _G_ALL_ODD_GE11, _G_TARGET_QS, _G_TARGET_SET

    t0 = now_ms()
    M = len(psi)
    idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
    _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M)
    # Mathematically sound upper-triangular enclosure: cover both B_rho[i][j] and B_rho[j][i] balls
    for i in range(M):
        for j in range(i + 1, M):
            r1, i1, e1 = B_rho[i][j]
            r2, i2, e2 = B_rho[j][i]
            dr = r1 - r2
            if dr < 0:
                dr = -dr
            di = i1 - i2
            if di < 0:
                di = -di
            safe_e = e1 if e1 >= (dr + di + e2) else (dr + di + e2)
            # Check they actually overlap (sanity check for true mathematical symmetry)
            check(dr <= e1 + e2 and di <= e1 + e2, f"B_rho balls disjoint at ({i},{j})")
            B_rho[i][j] = (r1, i1, safe_e)

    p57_idx, p57_tab = build_local_2d_joint_57_table(psi, D_PRIOR)
    all_odd_ge11 = [r for r in all_ps if 11 <= r <= max(target_qs)]
    target_set = set(target_qs)
    prior_tables = {r: w17.build_local_2d_table(psi, r, is_q=False) for r in all_odd_ge11 if r < max(target_qs)}
    q_tables = {q: w17.build_local_2d_table(psi, q, is_q=True) for q in target_qs}

    _G_B_RHO = B_rho
    _G_P57_IDX = p57_idx
    _G_P57_TAB = p57_tab
    _G_PRIOR_TABLES = prior_tables
    _G_Q_TABLES = q_tables
    _G_ALL_ODD_GE11 = all_odd_ge11
    _G_TARGET_QS = target_qs
    _G_TARGET_SET = target_set

    # Interleave rows for balanced load across workers (row 0 has M work, row M-1 has 1 work)
    row_chunks = [list(range(k, M, n_workers)) for k in range(n_workers)]
    with Pool(processes=n_workers) as pool:
        parts = pool.map(_ball_2d_row_chunk_modelb, row_chunks)

    re_tot = {q: 0 for q in target_qs}
    rad_tot = {q: 0 for q in target_qs}
    for re_part, rad_part in parts:
        for q in target_qs:
            re_tot[q] += re_part[q]
            rad_tot[q] += rad_part[q]

    qw_lo_map = {}
    qw_hi_map = {}
    qw_rad_map = {}
    for q in target_qs:
        re_q = re_tot[q]
        rad_q = rad_tot[q]
        qw_lo_map[q] = fdiv((re_q - rad_q) * S, B * B)
        qw_hi_map[q] = cdiv((re_q + rad_q) * S, B * B)
        qw_rad_map[q] = cdiv(rad_q, B)

    dt_ms = now_ms() - t0
    return qw_lo_map, qw_hi_map, qw_rad_map, dt_ms


# ---------- Model B D2 + D6 + Affine + D4 ----------
def odd_divisor_weights_modelb(fac_odd, d_max):
    """Exact multiplicative odd-coordinate gcd-convolution weights under Model B (joint 5,7 block)."""
    v_map = dict(fac_odd)
    v5_max = v_map.get(5, 0)
    v7_max = v_map.get(7, 0)

    opts_57 = []
    for u5 in range(v5_max + 1):
        p5 = 5 ** u5
        if p5 > d_max:
            break
        for u7 in range(v7_max + 1):
            p57 = p5 * (7 ** u7)
            if p57 > d_max:
                break
            hv = h_57_joint(u5, u7, D_PRIOR)
            check(hv > 0, f"Nonpositive h_57_joint({u5},{u7})={hv}")
            opts_57.append((p57, hv))

    out = opts_57
    inv_D = F(1) / D_PRIOR
    for r, v_max in fac_odd:
        if r < 11:
            continue
        opts = []
        p_pow = 1
        for v in range(1, v_max + 1):
            prev_pow = p_pow
            p_pow *= r
            if p_pow > d_max:
                break
            hv = (inv_D * r - 1) if v == 1 else (inv_D * (p_pow - prev_pow))
            check(hv > 0, f"Nonpositive h_odd at {r}^{v}={hv}")
            opts.append((p_pow, hv))
        if not opts:
            continue
        new_out = list(out)
        for d_cur, h_cur in out:
            for r_pow, h_r in opts:
                nd = d_cur * r_pow
                if nd <= d_max:
                    new_out.append((nd, h_cur * h_r))
        out = new_out
    return out


def compute_head_pos_gcd_and_survivors_modelb(q, M, cutoff, d_max, ps_set):
    """Exact rational Delta(a,b,d_odd), h_odd(d_odd), and survivors under Model B."""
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
        # Model B: single D_PRIOR if 5 in v or 7 in v; independent D_PRIOR for each r >= 11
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
            if p not in ps_set:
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
        dlist = odd_divisor_weights_modelb(fac, d_max)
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


def compute_pos_gcd_correction_lo_fast_modelb(q, M, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
                                                pref_vecs, lam_mat, s_max, t_max,
                                                f0_cache_ge11, fv_cache_ge11, f5_1_cache, f7_1_cache, f57_cache):
    """Exact certified S=10^24 LOWER bound on Model B D2+D6 positive-gcd subtraction
    using the C1/C2 split on (5, 7) and linearity swap:
      - C1 (v5 == 0 and v7 == 0): f57_vec(0, 0) = (1 - D) + D * f_5(0; 1) * f_7(0; 1)
      - C2 (v5 > 0 or v7 > 0):    f57_vec(v5, v7) = D * f_5(v5; 1) * f_7(v7; 1)
    """
    odd_ps_ge11 = [r for r in prior_ps if r >= 11]
    n_odd = len(odd_ps_ge11)
    r_to_idx = {r: idx for idx, r in enumerate(odd_ps_ge11)}
    one_minus_D = b_from_frac(1 - D_PRIOR)

    def get_f57_vec(v5, v7):
        res = f57_cache.get((v5, v7))
        if res is not None:
            return res
        if v5 not in f5_1_cache:
            f5_1_cache[v5] = [w17.local_f_1d_ball(5, v5, psi[c][5 % M], F(1)) for c in range(M)]
        if v7 not in f7_1_cache:
            f7_1_cache[v7] = [w17.local_f_1d_ball(7, v7, psi[c][7 % M], F(1)) for c in range(M)]
        a5 = f5_1_cache[v5]
        a7 = f7_1_cache[v7]
        if v5 == 0 and v7 == 0:
            res = [b_add(one_minus_D, b_scale_frac(b_mul(a5[c], a7[c]), D_PRIOR)) for c in range(M)]
        else:
            res = [b_scale_frac(b_mul(a5[c], a7[c]), D_PRIOR) for c in range(M)]
        f57_cache[(v5, v7)] = res
        return res

    pref_f = [None] * (n_odd + 1)
    pref_f[0] = [BALL_ONE] * M
    for i in range(n_odd):
        prev = pref_f[i]
        arr = f0_cache_ge11[odd_ps_ge11[i]]
        pref_f[i + 1] = [b_mul(prev[c], arr[c]) for c in range(M)]

    suff_f = [None] * (n_odd + 1)
    suff_f[n_odd] = [BALL_ONE] * M
    for i in range(n_odd - 1, -1, -1):
        nxt = suff_f[i + 1]
        arr = f0_cache_ge11[odd_ps_ge11[i]]
        suff_f[i] = [b_mul(arr[c], nxt[c]) for c in range(M)]

    qmod = q % M
    fq = [w17.local_f_1d_q_ball(q, psi[c][qmod]) for c in range(M)]
    full_ge11_q = [b_mul(pref_f[n_odd][c], fq[c]) for c in range(M)]

    seg_cache = {}

    def get_seg_prod(lo, hi):
        if lo >= hi:
            return None
        key = (lo, hi)
        res = seg_cache.get(key)
        if res is not None:
            return res
        if lo == 0:
            res = pref_f[hi]
        elif hi == n_odd:
            res = suff_f[lo]
        elif hi == lo + 1:
            res = f0_cache_ge11[odd_ps_ge11[lo]]
        else:
            prev = get_seg_prod(lo, hi - 1)
            arr = f0_cache_ge11[odd_ps_ge11[hi - 1]]
            res = [b_mul(prev[c], arr[c]) for c in range(M)]
        seg_cache[key] = res
        return res

    rest_cache = {(): full_ge11_q}

    by_d = defaultdict(list)
    for (a, b, d_odd), w in delta_abd.items():
        if a <= s_max and b <= t_max:
            by_d[d_odd].append((a, b, w))

    tab_re_T = [[] for _ in range(M)]
    tab_im_T = [[] for _ in range(M)]
    tab_rad_T = [[] for _ in range(M)]
    c_lo_by_st = {}
    d_idx = 0
    delta2_hi_S = 0
    n_classes_used = 0
    n_c1 = 0
    n_c2 = 0

    for d_odd in d_odd_list:
        pts = by_d.get(d_odd)
        if not pts:
            continue

        delta_grid = [[F(0)] * (t_max + 1) for _ in range(s_max + 1)]
        for a, b, w in pts:
            delta_grid[a][b] += w
        for s in range(s_max + 1):
            for t in range(t_max + 1):
                val = delta_grid[s][t]
                if s > 0:
                    val += delta_grid[s - 1][t]
                if t > 0:
                    val += delta_grid[s][t - 1]
                if s > 0 and t > 0:
                    val -= delta_grid[s - 1][t - 1]
                delta_grid[s][t] = val

        if d_odd == 1:
            n_c1 += 1
            f57_vec = get_f57_vec(0, 0)
            tab = [b_mul(f57_vec[c], full_ge11_q[c]) for c in range(M)]
        else:
            fac = dict(h16.factors(d_odd))
            v5 = fac.pop(5, 0)
            v7 = fac.pop(7, 0)
            if v5 == 0 and v7 == 0:
                n_c1 += 1
            else:
                n_c2 += 1
            f57_vec = get_f57_vec(v5, v7)

            ge11_items = tuple(sorted(fac.items()))
            ge11_primes = tuple(r for r, _ in ge11_items)
            tvec = rest_cache.get(ge11_primes)
            if tvec is None:
                excl_idxs = sorted(r_to_idx[r] for r in ge11_primes)
                tvec = list(fq)
                cur_lo = 0
                for ei in excl_idxs:
                    seg = get_seg_prod(cur_lo, ei)
                    if seg is not None:
                        for c in range(M):
                            tvec[c] = b_mul(tvec[c], seg[c])
                    cur_lo = ei + 1
                seg = get_seg_prod(cur_lo, n_odd)
                if seg is not None:
                    for c in range(M):
                        tvec[c] = b_mul(tvec[c], seg[c])
                rest_cache[ge11_primes] = tvec
            tab = [b_mul(f57_vec[c], tvec[c]) for c in range(M)]
            for r, v in ge11_items:
                arr = fv_cache_ge11.get((r, v))
                if arr is None:
                    rmod = r % M
                    arr = [w17.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
                    fv_cache_ge11[(r, v)] = arr
                for c in range(M):
                    tab[c] = b_mul(tab[c], arr[c])

        for c in range(M):
            tc = tab[c]
            tab_re_T[c].append(tc[0])
            tab_im_T[c].append(tc[1])
            tab_rad_T[c].append(tc[2])

        hd = h_odd_map[d_odd]
        h_num, h_den = hd.numerator, hd.denominator
        for s in range(s_max + 1):
            row = delta_grid[s]
            for t in range(t_max + 1):
                d_frac = row[t]
                if d_frac == 0:
                    continue
                lam_st = lam_mat[(s, t)]
                l_num, l_den = lam_st.numerator, lam_st.denominator
                c_lo = (l_num * h_num * d_frac.numerator * S) // (l_den * h_den * d_frac.denominator)
                if c_lo > 0:
                    key = (s, t)
                    lst = c_lo_by_st.get(key)
                    if lst is None:
                        lst = [0] * d_idx
                        c_lo_by_st[key] = lst
                    elif len(lst) < d_idx:
                        lst.extend([0] * (d_idx - len(lst)))
                    lst.append(c_lo)
                d2_num = l_num * h_num * d_frac.numerator * d_frac.numerator * S
                d2_den = l_den * h_den * d_frac.denominator * d_frac.denominator
                delta2_hi_S += cdiv(d2_num, d2_den)
                n_classes_used += 1
        d_idx += 1

    lin_re_B_S = 0
    lin_rad_B_S = 0
    for key, lst in c_lo_by_st.items():
        if len(lst) < d_idx:
            lst.extend([0] * (d_idx - len(lst)))
        bvec = pref_vecs[key]
        for c in range(M):
            br, bi, brad = bvec[c]
            tr = sum(map(mul, lst, tab_re_T[c]))
            ti = sum(map(mul, lst, tab_im_T[c]))
            trad = sum(map(mul, lst, tab_rad_T[c]))
            re_num = br * tr - bi * ti
            re_q, re_r = divmod(re_num, B)
            abr = br if br >= 0 else -br
            abi = bi if bi >= 0 else -bi
            atr = tr if tr >= 0 else -tr
            ati = ti if ti >= 0 else -ti
            rad_num = (abr + abi) * trad + (atr + ati) * brad + brad * trad
            rad_q = cdiv(rad_num, B) + (1 if re_r else 0)
            lin_re_B_S += re_q
            lin_rad_B_S += rad_q

    linear_M_lo_S = fdiv(lin_re_B_S - lin_rad_B_S, B)
    total_corr_lo_S = 2 * linear_M_lo_S - delta2_hi_S
    check(total_corr_lo_S >= 0, f"q={q}: negative Model B total_corr_lo_S={total_corr_lo_S}")
    return total_corr_lo_S, n_classes_used, linear_M_lo_S, delta2_hi_S, n_c1, n_c2


def compute_affine_and_dir_kk_fast_modelb(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 surviving-head affine (Z/144Z)^2 + D4 direction-collision savings under Model B."""
    if not survivors:
        return {
            "gen_lo_S": 0,
            "aff_save_lo_S": 0,
            "dir_only_save_lo_S": 0,
            "comb_save_lo_S": 0,
            "dir_incr_over_aff_lo_S": 0,
            "n_pairs_aff_imp": 0,
            "n_pairs_dir_imp": 0,
        }

    items = []
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_items = tuple(sorted((r, k) for r, k in fac if r >= 5))
        odd_dict = dict(odd_items)
        vq = 0
        tmp = e
        while tmp % q == 0:
            tmp //= q
            vq += 1
        d5 = w18.get_direction_at_prime_power(p, e, 5, odd_dict[5]) if 5 in odd_dict else None
        d7 = w18.get_direction_at_prime_power(p, e, 7, odd_dict[7]) if 7 in odd_dict else None
        d11 = w18.get_direction_at_prime_power(p, e, 11, odd_dict[11]) if 11 in odd_dict else None
        v5 = odd_dict.get(5, 0)
        v7 = odd_dict.get(7, 0)
        ge11 = tuple((r, k) for r, k in odd_items if r >= 11)
        items.append((g2, g3, a, b, v5, v7, ge11, vq, d5, d7, d11))

    by_grad = defaultdict(list)
    for it in items:
        by_grad[(it[0], it[1])].append(it)
    grad_keys = list(by_grad.keys())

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

    q_pow_map = {v: q ** v for v in range(1, 30)}
    rho_num = {(A, B_e): rho_map[(A, B_e)].numerator for A in range(5) for B_e in range(3)}
    rho_den = {(A, B_e): rho_map[(A, B_e)].denominator for A in range(5) for B_e in range(3)}
    d0_num, d0_den = D0.numerator, D0.denominator

    def pair_dir_rat(d5a, d7a, d11a, d5b, d7b, d11b):
        rn = 1
        rd = 1
        if d5a is not None and d5b is not None:
            mt = d5a[2] if d5a[2] <= d5b[2] else d5b[2]
            rn *= gcd((d5a[0] * d5b[1] - d5a[1] * d5b[0]) % mt, mt)
            rd *= mt
        if d7a is not None and d7b is not None:
            mt = d7a[2] if d7a[2] <= d7b[2] else d7b[2]
            rn *= gcd((d7a[0] * d7b[1] - d7a[1] * d7b[0]) % mt, mt)
            rd *= mt
        if d11a is not None and d11b is not None:
            mt = d11a[2] if d11a[2] <= d11b[2] else d11b[2]
            rn *= gcd((d11a[0] * d11b[1] - d11a[1] * d11b[0]) % mt, mt)
            rd *= mt
        return rn, rd

    tot_gen_lo = 0
    tot_aff_save_lo = 0
    tot_dir_only_save_lo = 0
    tot_comb_save_lo = 0
    tot_dir_incr_lo = 0
    n_aff_imp = 0
    n_dir_imp = 0

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            an = alpha_H.numerator * d0_num
            ad = alpha_H.denominator * d0_den

            if idx1 == idx2:
                n1 = len(lst1)
                pairs = ((lst1[ii], lst1[jj], 1 if ii == jj else 2) for ii in range(n1) for jj in range(ii, n1))
            else:
                pairs = ((it1, it2, 2) for it1 in lst1 for it2 in lst2)

            for it1, it2, mult in pairs:
                _, _, a1, b1, v5_1, v7_1, ge11_1, vq1, d5a, d7a, d11a = it1
                _, _, a2, b2, v5_2, v7_2, ge11_2, vq2, d5b, d7b, d11b = it2
                A = a1 if a1 >= a2 else a2
                B_exp = b1 if b1 >= b2 else b2
                ra = A if A < 4 else 4
                rb = B_exp if B_exp < 2 else 2
                r_n = rho_num[(ra, rb)]
                r_d = rho_den[(ra, rb)]

                # Model B exact odd weight on lcm(e1, e2)
                num_d = mult
                den_d = q_pow_map[vq1 + vq2]
                m5 = v5_1 if v5_1 >= v5_2 else v5_2
                m7 = v7_1 if v7_1 >= v7_2 else v7_2
                if m5 > 0 or m7 > 0:
                    num_d *= 20
                    den_d *= 17
                    if m5 > 0:
                        den_d *= 5 ** m5
                    if m7 > 0:
                        den_d *= 7 ** m7
                if ge11_1 or ge11_2:
                    i1 = i2 = 0
                    l1 = len(ge11_1)
                    l2 = len(ge11_2)
                    while i1 < l1 and i2 < l2:
                        r1, k1 = ge11_1[i1]
                        r2, k2 = ge11_2[i2]
                        if r1 == r2:
                            mx = k1 if k1 >= k2 else k2
                            num_d *= 20
                            den_d *= 17 * (r1 ** mx)
                            i1 += 1
                            i2 += 1
                        elif r1 < r2:
                            num_d *= 20
                            den_d *= 17 * (r1 ** k1)
                            i1 += 1
                        else:
                            num_d *= 20
                            den_d *= 17 * (r2 ** k2)
                            i2 += 1
                    while i1 < l1:
                        r1, k1 = ge11_1[i1]
                        num_d *= 20
                        den_d *= 17 * (r1 ** k1)
                        i1 += 1
                    while i2 < l2:
                        r2, k2 = ge11_2[i2]
                        num_d *= 20
                        den_d *= 17 * (r2 ** k2)
                        i2 += 1

                ns = num_d * S
                w_lo = ns // den_d
                w_hi = cdiv(ns, den_d)
                den23 = (1 << A) * (3 ** B_exp)

                gen_lo = (w_lo * r_n) // (r_d * den23)
                gen_hi = cdiv(w_hi * r_n, r_d * den23)
                tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
                aff_den = ad * 256 * 81 * tail_den
                aff_hi = cdiv(w_hi * an * num_n, aff_den)
                drn, drd = pair_dir_rat(d5a, d7a, d11a, d5b, d7b, d11b)

                tot_gen_lo += gen_lo
                if aff_hi < gen_lo:
                    aff_used_hi = aff_hi
                    aff_used_lo = (w_lo * an * num_n) // aff_den
                    tot_aff_save_lo += (gen_lo - aff_hi)
                    n_aff_imp += mult
                else:
                    aff_used_hi = gen_hi
                    aff_used_lo = gen_lo

                if drn < drd:
                    n_dir_imp += mult
                    dir_only_hi = cdiv(gen_hi * drn, drd)
                    if dir_only_hi < gen_lo:
                        tot_dir_only_save_lo += (gen_lo - dir_only_hi)
                    comb_hi = cdiv(aff_used_hi * drn, drd)
                    if comb_hi < gen_lo:
                        tot_comb_save_lo += (gen_lo - comb_hi)
                    if comb_hi < aff_used_lo:
                        tot_dir_incr_lo += (aff_used_lo - comb_hi)
                else:
                    if aff_hi < gen_lo:
                        tot_comb_save_lo += (gen_lo - aff_hi)

    return {
        "gen_lo_S": tot_gen_lo,
        "aff_save_lo_S": tot_aff_save_lo,
        "dir_only_save_lo_S": tot_dir_only_save_lo,
        "comb_save_lo_S": tot_comb_save_lo,
        "dir_incr_over_aff_lo_S": tot_dir_incr_lo,
        "n_pairs_aff_imp": n_aff_imp,
        "n_pairs_dir_imp": n_dir_imp,
    }


# ---------- Shared fork globals ----------
_P_PS_SET = None
_P_ALL_PS = None
_P_PSI = None
_P_PREF_VECS = None
_P_LAM_MAT = None
_P_RHO_MAP = None
_P_F0_GE11 = None
_P_QW_LO = None
_P_QW_HI = None
_P_QW_RAD = None
_P_W19_MAP = None


def _process_prime_chunk(q_list):
    ps_set = _P_PS_SET
    all_ps = _P_ALL_PS
    psi = _P_PSI
    pref_vecs = _P_PREF_VECS
    lam_mat = _P_LAM_MAT
    rho_map = _P_RHO_MAP
    f0_ge11 = _P_F0_GE11
    qw_lo_map = _P_QW_LO
    qw_hi_map = _P_QW_HI
    qw_rad_map = _P_QW_RAD
    w19_map = _P_W19_MAP

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    fv_ge11 = {}
    f5_1_cache = {}
    f7_1_cache = {}
    f57_cache = {}
    out = []

    for q in q_list:
        t0 = now_ms()
        prior_ps = [r for r in all_ps if r < q]
        qw_rho_lo = qw_lo_map[q]
        qw_rho_hi = qw_hi_map[q]
        qw_rad_B = qw_rad_map[q]

        delta_abd, h_odd_map, d_odd_list, survivors, stats = compute_head_pos_gcd_and_survivors_modelb(
            q, M_WHEEL, UNIFORM_CUTOFF, DMAX, ps_set
        )
        check(
            stats["max_a_bad"] <= S_MAX and stats["max_b_bad"] <= T_MAX,
            f"q={q}: max_a_bad={stats['max_a_bad']} or max_b_bad={stats['max_b_bad']} exceeds grid",
        )

        corr_pg_lo, n_cls, lin_M_lo_S, delta2_hi_S, n_c1, n_c2 = compute_pos_gcd_correction_lo_fast_modelb(
            q, M_WHEEL, psi, prior_ps, d_odd_list, delta_abd, h_odd_map,
            pref_vecs, lam_mat, S_MAX, T_MAX,
            f0_ge11, fv_ge11, f5_1_cache, f7_1_cache, f57_cache
        )
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0 ({q_pg_hi})")

        kk = compute_affine_and_dir_kk_fast_modelb(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        aff_save_lo = kk["aff_save_lo_S"]
        comb_save_lo = kk["comb_save_lo_S"]
        gen_head_lo = kk["gen_lo_S"]
        dir_incr_lo = kk["dir_incr_over_aff_lo_S"]

        q_d2d6_hi = q_pg_hi - aff_save_lo
        q_d2d4d6_hi = q_pg_hi - comb_save_lo
        check(q_d2d6_hi >= 0 and q_d2d4d6_hi >= 0, f"q={q}: negative M2")
        check(q_pg_hi >= gen_head_lo, f"q={q}: gen_head_lo > q_pg_hi")
        tail_pg_hi = q_pg_hi - gen_head_lo

        stg_qw_rho_hi = q_to_stg_hi(qw_rho_hi)
        stg_d2d6_noaff_hi = q_to_stg_hi(q_pg_hi)
        stg_d2d6_hi = q_to_stg_hi(q_d2d6_hi)
        stg_d2d4d6_hi = q_to_stg_hi(q_d2d4d6_hi)
        stg_tail_pg_hi = q_to_stg_hi(tail_pg_hi)
        stg_aff_save_lo = q_to_stg_lo(aff_save_lo)
        stg_comb_save_lo = q_to_stg_lo(comb_save_lo)
        stg_dir_incr_lo = q_to_stg_lo(dir_incr_lo)

        w19_row = w19_map[q]
        w19_qw_S = int(w19_row["stg_qw_rho_hi_S"])
        w19_noaff_S = int(w19_row["stg_pos_gcd_noaff_hi_S"])
        w19_aff_S = int(w19_row["stg_pos_gcd_aff_hi_S"])
        w19_dir_S = int(w19_row["stg_pos_gcd_dir_hi_S"])
        w19_tail_S = int(w19_row["stg_pos_gcd_tail_hi_S"])

        check(stg_qw_rho_hi <= w19_qw_S, f"q={q}: ModB qw_rho {stg_qw_rho_hi} > W19A-03 {w19_qw_S}")
        check(stg_d2d6_noaff_hi <= w19_noaff_S, f"q={q}: ModB noaff {stg_d2d6_noaff_hi} > W19A-03 {w19_noaff_S}")
        check(stg_d2d6_hi <= w19_aff_S, f"q={q}: ModB aff {stg_d2d6_hi} > W19A-03 {w19_aff_S}")
        check(stg_d2d4d6_hi <= w19_dir_S, f"q={q}: ModB dir {stg_d2d4d6_hi} > W19A-03 {w19_dir_S}")

        dt_ms = now_ms() - t0
        out.append({
            "q": q,
            "cutoff": UNIFORM_CUTOFF,
            "dmax_odd": DMAX,
            "s_max": S_MAX,
            "t_max": T_MAX,
            "ball_qw_rho_lo_S": str(qw_rho_lo),
            "ball_qw_rho_hi_S": str(qw_rho_hi),
            "ball_qw_rho_width_S": qw_rho_hi - qw_rho_lo,
            "ball_rad_rho_B": str(qw_rad_B),
            "corr_pos_gcd_lo_S": str(corr_pg_lo),
            "corr_pos_gcd_linear_M_lo_S": str(lin_M_lo_S),
            "corr_pos_gcd_delta2_hi_S": str(delta2_hi_S),
            "n_d_odd": len(d_odd_list),
            "n_c1_d_odd": n_c1,
            "n_c2_d_odd": n_c2,
            "n_std_classes_used": n_cls,
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "dir_only_save_lo_S": str(kk["dir_only_save_lo_S"]),
            "comb_aff_dir_save_lo_S": str(comb_save_lo),
            "dir_incr_over_aff_lo_S": str(dir_incr_lo),
            "q_pos_gcd_aff_hi_S": str(q_d2d6_hi),
            "q_pos_gcd_dir_hi_S": str(q_d2d4d6_hi),
            "gen_head_lo_S": str(gen_head_lo),
            "tail_pos_gcd_hi_S": str(tail_pg_hi),
            "stg_qw_rho_hi_S": str(stg_qw_rho_hi),
            "stg_pos_gcd_noaff_hi_S": str(stg_d2d6_noaff_hi),
            "stg_pos_gcd_aff_hi_S": str(stg_d2d6_hi),
            "stg_pos_gcd_dir_hi_S": str(stg_d2d4d6_hi),
            "stg_pos_gcd_tail_hi_S": str(stg_tail_pg_hi),
            "stg_aff_save_lo_S": str(stg_aff_save_lo),
            "stg_comb_save_lo_S": str(stg_comb_save_lo),
            "stg_dir_incr_over_aff_lo_S": str(stg_dir_incr_lo),
            "w19a03_stg_qw_rho_hi_S": str(w19_qw_S),
            "w19a03_stg_pos_gcd_noaff_hi_S": str(w19_noaff_S),
            "w19a03_stg_pos_gcd_aff_hi_S": str(w19_aff_S),
            "w19a03_stg_pos_gcd_dir_hi_S": str(w19_dir_S),
            "w19a03_stg_pos_gcd_tail_hi_S": str(w19_tail_S),
            "delta_dir_vs_w19a03_S": str(stg_d2d4d6_hi - w19_dir_S),
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_imp": kk["n_pairs_dir_imp"],
            "stats": stats,
            "runtime_ms": dt_ms,
        })
    return out, len(alpha_cache)


def main():
    global _P_PS_SET, _P_ALL_PS, _P_PSI, _P_PREF_VECS, _P_LAM_MAT, _P_RHO_MAP, _P_F0_GE11
    global _P_QW_LO, _P_QW_HI, _P_QW_RAD, _P_W19_MAP

    t_start = now_ms()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w23b03_modelb_exact_1000_2000_results.json")

    print("=" * 110)
    print("WAVE 23B-03: EXACT JOINT w_joint = D^{1_{e5+e7>0}} MODEL B PURE-INTEGER-BALL DFT ON (1000, 2000]")
    print(f"Schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, M={M_WHEEL}")
    print(f"Matched W19A-03 params: s_max={S_MAX}, t_max={T_MAX}, dmax={DMAX}, e_cut={UNIFORM_CUTOFF:,}, S=10^24, B=10^40")
    print("Guarantees: 0 bare asserts | 0 floats anywhere | python3 -O clean")
    print("=" * 110, flush=True)

    audit = audit_model_b_identities()
    print(f"[Audit] F5*F7={audit['F5_F7_sep']} | F57_joint={audit['F57_joint']} | ratio={audit['ratio_joint_over_sep']} | Mobius {audit['mobius_cases_verified']}/30 PASS")

    rho_map, _, lam_fn, n_tele = w18.verify_and_build_lambda(RHO_JSON)
    lam_mat = {(s, t): lam_fn(s, t) for s in range(S_MAX + 1) for t in range(T_MAX + 1)}
    print(f"[Lambda] 15/15 base lambda(s,t) >= 0 and {n_tele}/45 telescoping reconstructions PASS.")

    with open(W19A03_JSON) as fh:
        w19_data = json.load(fh)
    w19_slice = [r for r in w19_data["rows_500_2000"] if 1000 < r["q"] <= 2000]
    w19_slice.sort(key=lambda r: r["q"])
    target_qs = [r["q"] for r in w19_slice]
    check(len(target_qs) == 135 and target_qs[0] == 1009 and target_qs[-1] == 1999, "Unexpected prime list")
    for r in w19_slice:
        check(
            r["cutoff"] == UNIFORM_CUTOFF and r["dmax_odd"] == DMAX and r["s_max"] == S_MAX and r["t_max"] == T_MAX,
            f"W19A-03 parameter mismatch at q={r['q']}",
        )
    w19_map = {r["q"]: r for r in w19_slice}
    print(f"[W19A-03] Loaded {len(target_qs)} primes ({target_qs[0]}..{target_qs[-1]}) with uniform matched params.", flush=True)

    n_workers = min(2, os.cpu_count() or 1)

    t_basis = now_ms()
    psi, c1, c2 = w17.build_mod_basis_ball(PRIMES_M)
    pref_vecs = w18.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    all_ps = h16.primes_upto(max(target_qs))
    odd_ge11_all = [r for r in all_ps if 11 <= r < max(target_qs)]
    f0_ge11 = {
        r: [w17.local_f_1d_ball(r, 0, psi[c][r % M_WHEEL], D_PRIOR) for c in range(M_WHEEL)]
        for r in odd_ge11_all
    }
    print(f"[Basis] Built B=10^40 basis, ({S_MAX}x{T_MAX}) prefix vectors, {len(f0_ge11)} odd>=11 f0 caches in {now_ms()-t_basis} ms.", flush=True)

    print(f"[DFT] Computing exact symmetric Model B 2D DFT (B=10^40, M=385) for {len(target_qs)} primes on {n_workers} workers...", flush=True)
    qw_lo_map, qw_hi_map, qw_rad_map, dft_ms = compute_exact_modelb_dft_all_fast(
        target_qs, psi, c1, c2, all_ps, n_workers
    )
    max_width_S = max(qw_hi_map[q] - qw_lo_map[q] for q in target_qs)
    print(f"[DFT] Completed in {dft_ms} ms (max ball interval width at S=10^24: {max_width_S}).", flush=True)

    t_sieve = now_ms()
    ps_set = set(h16.primes_upto(2 * UNIFORM_CUTOFF + 1))
    sieve_ms = now_ms() - t_sieve
    print(f"[Sieve] Primes up to {2 * UNIFORM_CUTOFF + 1:,} in {sieve_ms} ms ({len(ps_set):,} primes).", flush=True)

    _P_PS_SET = ps_set
    _P_ALL_PS = all_ps
    _P_PSI = psi
    _P_PREF_VECS = pref_vecs
    _P_LAM_MAT = lam_mat
    _P_RHO_MAP = rho_map
    _P_F0_GE11 = f0_ge11
    _P_QW_LO = qw_lo_map
    _P_QW_HI = qw_hi_map
    _P_QW_RAD = qw_rad_map
    _P_W19_MAP = w19_map

    q_chunks = [target_qs[k::n_workers] for k in range(n_workers)]
    t_proc = now_ms()
    print(f"[D2/D4] Running Model B C1/C2 D2+D6 + affine 144 + D4 on {n_workers} workers...", flush=True)
    with Pool(processes=n_workers) as pool:
        proc_parts = pool.map(_process_prime_chunk, q_chunks)
    proc_ms = now_ms() - t_proc

    rows_out = []
    tot_h = 0
    for part_rows, nh in proc_parts:
        rows_out.extend(part_rows)
        tot_h += nh
    rows_out.sort(key=lambda r: r["q"])

    # Aggregate exact S=10^24 integer totals
    sum_w19_qw = sum(int(r["w19a03_stg_qw_rho_hi_S"]) for r in rows_out)
    sum_w19_noaff = sum(int(r["w19a03_stg_pos_gcd_noaff_hi_S"]) for r in rows_out)
    sum_w19_aff = sum(int(r["w19a03_stg_pos_gcd_aff_hi_S"]) for r in rows_out)
    sum_w19_dir = sum(int(r["w19a03_stg_pos_gcd_dir_hi_S"]) for r in rows_out)
    sum_w19_tail = sum(int(r["w19a03_stg_pos_gcd_tail_hi_S"]) for r in rows_out)

    sum_mb_qw = sum(int(r["stg_qw_rho_hi_S"]) for r in rows_out)
    sum_mb_noaff = sum(int(r["stg_pos_gcd_noaff_hi_S"]) for r in rows_out)
    sum_mb_aff = sum(int(r["stg_pos_gcd_aff_hi_S"]) for r in rows_out)
    sum_mb_dir = sum(int(r["stg_pos_gcd_dir_hi_S"]) for r in rows_out)
    sum_mb_tail = sum(int(r["stg_pos_gcd_tail_hi_S"]) for r in rows_out)
    sum_mb_aff_save = sum(int(r["stg_aff_save_lo_S"]) for r in rows_out)
    sum_mb_comb_save = sum(int(r["stg_comb_save_lo_S"]) for r in rows_out)
    sum_mb_dir_incr = sum(int(r["stg_dir_incr_over_aff_lo_S"]) for r in rows_out)

    tot_ball_qw_hi = sum(int(r["ball_qw_rho_hi_S"]) for r in rows_out)
    tot_corr_pg_lo = sum(int(r["corr_pos_gcd_lo_S"]) for r in rows_out)
    tot_q_noaff_hi = sum(int(r["q_pos_gcd_noaff_hi_S"]) for r in rows_out)
    tot_q_aff_hi = sum(int(r["q_pos_gcd_aff_hi_S"]) for r in rows_out)
    tot_q_dir_hi = sum(int(r["q_pos_gcd_dir_hi_S"]) for r in rows_out)
    tot_gen_head_lo = sum(int(r["gen_head_lo_S"]) for r in rows_out)
    tot_tail_pg_hi = sum(int(r["tail_pos_gcd_hi_S"]) for r in rows_out)

    diff_qw = sum_mb_qw - sum_w19_qw
    diff_noaff = sum_mb_noaff - sum_w19_noaff
    diff_aff = sum_mb_aff - sum_w19_aff
    diff_dir = sum_mb_dir - sum_w19_dir
    diff_tail = sum_mb_tail - sum_w19_tail

    total_ms = now_ms() - t_start

    print("\n" + "=" * 110)
    print("=== WAVE 23B-03 SUMMARY: EXACT MODEL B ON (1000, 2000] (135 PRIMES, MATCHED W19A-03 PARAMS) ===")
    print(f"W19A-03 Model A (raw ball qw_rho):             {fmt_dec_ceil(sum_w19_qw)}  (exact_S={sum_w19_qw})")
    print(f"W23B-03 Model B (raw ball qw_rho):             {fmt_dec_ceil(sum_mb_qw)}  (exact_S={sum_mb_qw})")
    print(f"  saving (ModB - ModA):                        {fmt_dec_ceil(diff_qw)}  ({fmt_pct_num(diff_qw, sum_w19_qw, 4)})")
    print("-" * 110)
    print(f"W19A-03 Model A (D2+D6 no-affine):             {fmt_dec_ceil(sum_w19_noaff)}  (exact_S={sum_w19_noaff})")
    print(f"W23B-03 Model B (D2+D6 no-affine):             {fmt_dec_ceil(sum_mb_noaff)}  (exact_S={sum_mb_noaff})")
    print(f"  saving (ModB - ModA):                        {fmt_dec_ceil(diff_noaff)}  ({fmt_pct_num(diff_noaff, sum_w19_noaff, 4)})")
    print("-" * 110)
    print(f"W19A-03 Model A (D2+D6 affine 144):            {fmt_dec_ceil(sum_w19_aff)}  (exact_S={sum_w19_aff})")
    print(f"W23B-03 Model B (D2+D6 affine 144):            {fmt_dec_ceil(sum_mb_aff)}  (exact_S={sum_mb_aff})")
    print(f"  saving (ModB - ModA):                        {fmt_dec_ceil(diff_aff)}  ({fmt_pct_num(diff_aff, sum_w19_aff, 4)})")
    print("-" * 110)
    print(f"W19A-03 Model A (BBMST D2+D4+D6):              {fmt_dec_ceil(sum_w19_dir)}  (exact_S={sum_w19_dir})")
    print(f"W23B-03 Model B (BBMST D2+D4+D6):              {fmt_dec_ceil(sum_mb_dir)}  (exact_S={sum_mb_dir})")
    print(f"  EXACT SAVING (ModB - ModA):                  {fmt_dec_ceil(diff_dir)}  ({fmt_pct_num(diff_dir, sum_w19_dir, 4)})")
    print(f"  exact_S saving:                              {diff_dir}")
    print("-" * 110)
    print(f"W19A-03 Model A (tail D2+D6):                  {fmt_dec_ceil(sum_w19_tail)}  (exact_S={sum_w19_tail})")
    print(f"W23B-03 Model B (tail D2+D6):                  {fmt_dec_ceil(sum_mb_tail)}  (exact_S={sum_mb_tail})")
    print(f"  saving (ModB - ModA):                        {fmt_dec_ceil(diff_tail)}  ({fmt_pct_num(diff_tail, sum_w19_tail, 4)})")
    print(f"Total runtime: {total_ms} ms (DFT={dft_ms} ms, sieve={sieve_ms} ms, D2/D4={proc_ms} ms)")

    payload = {
        "wave": "23B-03",
        "goal": "Exact Joint w_joint = D^{1_{e5+e7>0}} Model B Pure-Integer-Ball DFT Reprice on (1000, 2000]",
        "band": "(1000, 2000]",
        "status_erdos_203": "OPEN",
        "pure_cube_separate": True,
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "M_WHEEL": M_WHEEL,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "DMAX": DMAX,
            "UNIFORM_CUTOFF": UNIFORM_CUTOFF,
            "DIR_PRIMES": list(DIR_PRIMES),
            "workers": n_workers,
            "pure_integer_ball_dft": True,
            "floats_anywhere": 0,
            "bare_asserts": 0,
        },
        "soundness_audit": audit,
        "lambda_verification": {
            "all_15_nonnegative": True,
            "telescoping_cases_passed": n_tele,
        },
        "summary": {
            "n_primes": len(rows_out),
            "first_q": target_qs[0],
            "last_q": target_qs[-1],
            "tot_ball_qw_rho_hi_S": str(tot_ball_qw_hi),
            "tot_corr_pos_gcd_lo_S": str(tot_corr_pg_lo),
            "tot_q_pos_gcd_noaff_hi_S": str(tot_q_noaff_hi),
            "tot_q_pos_gcd_aff_hi_S": str(tot_q_aff_hi),
            "tot_q_pos_gcd_dir_hi_S": str(tot_q_dir_hi),
            "tot_gen_head_lo_S": str(tot_gen_head_lo),
            "tot_tail_pos_gcd_hi_S": str(tot_tail_pg_hi),
            "w19a03_stg_qw_rho_hi_S": str(sum_w19_qw),
            "w19a03_stg_qw_rho_dec6_ceil": fmt_dec_ceil(sum_w19_qw),
            "modelb_stg_qw_rho_hi_S": str(sum_mb_qw),
            "modelb_stg_qw_rho_dec6_ceil": fmt_dec_ceil(sum_mb_qw),
            "diff_qw_rho_vs_w19a03_S": str(diff_qw),
            "pct_qw_rho_vs_w19a03": fmt_pct_num(diff_qw, sum_w19_qw, 4),
            "w19a03_stg_pos_gcd_noaff_hi_S": str(sum_w19_noaff),
            "w19a03_stg_pos_gcd_noaff_dec6_ceil": fmt_dec_ceil(sum_w19_noaff),
            "modelb_stg_pos_gcd_noaff_hi_S": str(sum_mb_noaff),
            "modelb_stg_pos_gcd_noaff_dec6_ceil": fmt_dec_ceil(sum_mb_noaff),
            "diff_noaff_vs_w19a03_S": str(diff_noaff),
            "pct_noaff_vs_w19a03": fmt_pct_num(diff_noaff, sum_w19_noaff, 4),
            "w19a03_stg_pos_gcd_aff_hi_S": str(sum_w19_aff),
            "w19a03_stg_pos_gcd_aff_dec6_ceil": fmt_dec_ceil(sum_w19_aff),
            "modelb_stg_pos_gcd_aff_hi_S": str(sum_mb_aff),
            "modelb_stg_pos_gcd_aff_dec6_ceil": fmt_dec_ceil(sum_mb_aff),
            "diff_aff_vs_w19a03_S": str(diff_aff),
            "pct_aff_vs_w19a03": fmt_pct_num(diff_aff, sum_w19_aff, 4),
            "w19a03_stg_pos_gcd_dir_hi_S": str(sum_w19_dir),
            "w19a03_stg_pos_gcd_dir_dec6_ceil": fmt_dec_ceil(sum_w19_dir),
            "modelb_stg_pos_gcd_dir_hi_S": str(sum_mb_dir),
            "modelb_stg_pos_gcd_dir_dec6_floor": fmt_dec_floor(sum_mb_dir),
            "modelb_stg_pos_gcd_dir_dec6_ceil": fmt_dec_ceil(sum_mb_dir),
            "diff_dir_vs_w19a03_S": str(diff_dir),
            "diff_dir_vs_w19a03_dec6_floor": fmt_dec_floor(diff_dir),
            "diff_dir_vs_w19a03_dec6_ceil": fmt_dec_ceil(diff_dir),
            "pct_dir_vs_w19a03": fmt_pct_num(diff_dir, sum_w19_dir, 4),
            "w19a03_stg_pos_gcd_tail_hi_S": str(sum_w19_tail),
            "w19a03_stg_pos_gcd_tail_dec6_ceil": fmt_dec_ceil(sum_w19_tail),
            "modelb_stg_pos_gcd_tail_hi_S": str(sum_mb_tail),
            "modelb_stg_pos_gcd_tail_dec6_ceil": fmt_dec_ceil(sum_mb_tail),
            "diff_tail_vs_w19a03_S": str(diff_tail),
            "pct_tail_vs_w19a03": fmt_pct_num(diff_tail, sum_w19_tail, 4),
            "modelb_stg_aff_save_lo_S": str(sum_mb_aff_save),
            "modelb_stg_comb_save_lo_S": str(sum_mb_comb_save),
            "modelb_stg_dir_incr_over_aff_lo_S": str(sum_mb_dir_incr),
            "max_ball_interval_width_S": max_width_S,
            "unique_H_cached_sum": tot_h,
            "zero_floats_anywhere": True,
            "zero_bare_asserts": True,
        },
        "runtime_ms": {
            "dft_ms": dft_ms,
            "sieve_ms": sieve_ms,
            "d2_d4_ms": proc_ms,
            "total_ms": total_ms,
        },
        "references": {
            "w19a03_results_sha256": sha256_file(W19A03_JSON),
            "rho_table_sha256": sha256_file(RHO_JSON),
        },
        "rows_1000_2000": rows_out,
    }

    with open(out_json, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved: {out_json}")
    print(f"SHA-256 script: {sha256_file(os.path.abspath(__file__))}")
    print(f"SHA-256 json:   {sha256_file(out_json)}")


if __name__ == "__main__":
    main()
