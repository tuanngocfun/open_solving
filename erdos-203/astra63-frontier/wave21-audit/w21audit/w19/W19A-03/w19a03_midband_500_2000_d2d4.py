#!/usr/bin/env python3
"""Wave 19A-03: Global D2 + D4 + Pure-Integer Ball DFT on Mid-Band (500, 2000], 208 Primes.

Replaces the complex128 estimates in w17a02_midband_results.json for ALL 208 primes
in (500, 2000] with:
  - 100% pure-integer complex ball DFT (B = 10^40, S = 10^24, ZERO numpy/complex128/float)
  - Coupled-base positive GCD decomposition (D2) with s_max=12, t_max=7, dmax=500
  - Deterministic direction buckets (D4, exact gcd(det_r, r^{t_r}) for r in {5,7,11})
    combined with exact (Z/144Z)^2 surviving-head affine intersections via CRT
    (zero double counting, zero D_r squaring)

Pinned schedule:
  delta = 3/20, D_r = 20/17, charge_den = 4*delta*(1-delta) = 51/100, D0 = 5184/2257, M = 385
  e_cut = 10,000,000 for q <= 700, 5,000,000 for q > 700, dmax = 500, s_max = 12, t_max = 7.

Zero bare assert statements; zero float64 in any certified bound path.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from multiprocessing import Pool
from time import perf_counter
import argparse
import ctypes
import hashlib
import json
import os
import sys

# Reuse exact ball arithmetic, character basis, and smooth-order/affine helpers
W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W17_MID_JSON = os.path.join(W17_DIR, "w17a02_midband_results.json")
W18A06_JSON = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations/w18a06_pos_gcd_dir_results.json"

sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

# ---------- Pinned Schedule Constants ----------
S = 10 ** 24
B = 10 ** 40
B2 = B * B
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
M_WHEEL = 385  # 5 * 7 * 11
DIR_PRIMES = (5, 7, 11)
BAND_LO = 500
BAND_HI = 2000

BALL_ZERO = w17.BALL_ZERO
BALL_ONE = w17.BALL_ONE
b_add = w17.b_add
b_sub = w17.b_sub
b_mul = w17.b_mul
b_pow = w17.b_pow
cdiv = w17.cdiv
fdiv = w17.fdiv

_KERNEL_SO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "libw19a03_ball.so")
_BALL_LIB = ctypes.CDLL(_KERNEL_SO)
_BALL_LIB.ball_re_dot_batch.argtypes = [
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_uint64),
    ctypes.POINTER(ctypes.c_uint64),
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_uint64),
    ctypes.POINTER(ctypes.c_uint64),
]
_BALL_LIB.ball_re_dot_batch.restype = None
_MASK64 = (1 << 64) - 1
_MASK192 = (1 << 192) - 1
_SIGN384 = 1 << 383
_MOD384 = 1 << 384


def _pack_s192(arr, off, v):
    if v < -(1 << 191) or v >= (1 << 191):
        raise RuntimeError(f"192-bit signed overflow: {v}")
    u = v & _MASK192
    arr[off] = u & _MASK64
    arr[off + 1] = (u >> 64) & _MASK64
    arr[off + 2] = (u >> 128) & _MASK64


def _pack_u192(arr, off, v):
    if v < 0 or v >= (1 << 192):
        raise RuntimeError(f"192-bit unsigned overflow: {v}")
    arr[off] = v & _MASK64
    arr[off + 1] = (v >> 64) & _MASK64
    arr[off + 2] = (v >> 128) & _MASK64


def _unpack_s384(arr, off):
    u = arr[off] | (arr[off + 1] << 64) | (arr[off + 2] << 128) | (arr[off + 3] << 192) | (arr[off + 4] << 256) | (arr[off + 5] << 320)
    return u - _MOD384 if u >= _SIGN384 else u


def _unpack_u384(arr, off):
    return arr[off] | (arr[off + 1] << 64) | (arr[off + 2] << 128) | (arr[off + 3] << 192) | (arr[off + 4] << 256) | (arr[off + 5] << 320)


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def fmt_dec(scaled_int, scale=S, places=8):
    """Exact decimal string formatting from scaled integer — zero float64."""
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    q, r = divmod(v, scale)
    frac_scaled = (r * (10 ** places)) // scale
    return f"{'-' if neg else ''}{q}.{frac_scaled:0{places}d}"


def fmt_pct_num(num, den, places=4):
    """Exact percentage string formatting (100 * num / den) — zero float64."""
    if den == 0:
        return "0." + "0" * places + "%"
    neg = (num < 0) ^ (den < 0)
    an = -num if num < 0 else num
    ad = -den if den < 0 else den
    scaled = (an * 100 * (10 ** places)) // ad
    q, r = divmod(scaled, 10 ** places)
    return f"{'-' if neg else ''}{q}.{r:0{places}d}%"


def q_to_stg_hi(q_S):
    return cdiv(q_S * CHARGE_DEN.denominator, CHARGE_DEN.numerator)


def q_to_stg_lo(q_S):
    return (q_S * CHARGE_DEN.denominator) // CHARGE_DEN.numerator


def verify_and_build_lambda(rho_path):
    """Load rho_table.json, verify all 15 mixed differences lambda(s,t) >= 0 and 45 telescoping cases."""
    with open(rho_path) as fh:
        data = json.load(fh)
    rho = {(x["A"], x["B"]): F(x["rho_exact"]) for x in data["buckets"].values()}
    check(set(rho.keys()) == set(product(range(5), range(3))), "rho grid incomplete")

    def f_base(a, b):
        return rho[(min(a, 4), min(b, 2))] / (F(2) ** a) / (F(3) ** b)

    def lam_fn(s, t):
        return f_base(s, t) - f_base(s + 1, t) - f_base(s, t + 1) + f_base(s + 1, t + 1)

    lam_base = {}
    for s in range(5):
        for t in range(3):
            lv = lam_fn(s, t)
            check(lv >= 0, f"Negative mixed difference at ({s},{t}): {lv}")
            lam_base[(s, t)] = lv

    n_cases = 0
    for A, B_exp in product(range(9), range(5)):
        acc = F(0)
        for a in range(A, max(A, 4) + 1):
            for b in range(B_exp, max(B_exp, 2) + 1):
                acc += lam_fn(a, b) * (2 if a >= 4 else 1) * (F(3, 2) if b >= 2 else 1)
        check(acc == f_base(A, B_exp), f"Telescoping mismatch at ({A},{B_exp})")
        n_cases += 1

    return rho, lam_base, lam_fn, n_cases


def odd_divisor_weights(fac_odd, d_max):
    """Exact multiplicative odd-coordinate gcd-convolution weights with D_r = 20/17."""
    items = [(r, v) for r, v in fac_odd if r >= 5]
    out = [(1, F(1))]
    inv_D = F(1) / D_PRIOR  # 17/20
    for r, v_max in items:
        opts = []
        p_pow = 1
        for v in range(1, v_max + 1):
            prev_pow = p_pow
            p_pow *= r
            if p_pow > d_max:
                break
            if v == 1:
                hv = inv_D * r - 1
            else:
                hv = inv_D * (p_pow - prev_pow)
            check(hv > 0, f"Nonpositive h_odd at {r}^{v}: {hv}")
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


def build_base_prefix_vectors_ball(psi, c1, c2, s_max, t_max):
    """Precompute exact ball 1D DFT vectors B_{a<=s, b<=t}[c] for 0 <= s <= s_max, 0 <= t <= t_max."""
    M = len(psi)
    pref = {}
    for a in range(s_max + 1):
        for b in range(t_max + 1):
            has_i1 = (a >= 1) and not (a >= 3 and b >= 1)
            has_i2 = (a == 0 and b == 0) or (a >= 2 and b >= 1)
            if has_i1 or has_i2:
                pt = [BALL_ZERO] * M
                for c in range(M):
                    acc = BALL_ZERO
                    f2 = b_pow(psi[c][2], a) if a > 0 else BALL_ONE
                    f3 = b_pow(psi[c][3], b) if b > 0 else BALL_ONE
                    f23 = b_mul(f2, f3)
                    if has_i1:
                        acc = b_add(acc, b_mul(c1[c], f23))
                    if has_i2:
                        acc = b_add(acc, b_mul(c2[c], f23))
                    pt[c] = acc
            else:
                pt = None

            if a == 0 and b == 0:
                pref[(0, 0)] = pt if pt is not None else [BALL_ZERO] * M
            elif a == 0:
                prev = pref[(0, b - 1)]
                pref[(0, b)] = prev if pt is None else [b_add(prev[c], pt[c]) for c in range(M)]
            elif b == 0:
                prev = pref[(a - 1, 0)]
                pref[(a, 0)] = prev if pt is None else [b_add(prev[c], pt[c]) for c in range(M)]
            else:
                p1 = pref[(a - 1, b)]
                p2 = pref[(a, b - 1)]
                p12 = pref[(a - 1, b - 1)]
                if pt is None:
                    pref[(a, b)] = [b_sub(b_add(p1[c], p2[c]), p12[c]) for c in range(M)]
                else:
                    pref[(a, b)] = [b_add(b_sub(b_add(p1[c], p2[c]), p12[c]), pt[c]) for c in range(M)]
    return pref


def discrete_log_prime_power(gen, target, r, v, p):
    """Exact discrete log x in [0, r^v - 1] with gen^x == target (mod p), ord_p(gen) = r^v."""
    g_base = pow(gen, r ** (v - 1), p)
    tbl = {}
    cur = 1
    for d in range(r):
        tbl[cur] = d
        cur = (cur * g_base) % p
    x = 0
    g_inv = pow(gen, p - 2, p)
    cur_t = target
    r_pow = 1
    for k in range(v):
        h = pow(cur_t, r ** (v - 1 - k), p)
        if h not in tbl:
            raise RuntimeError(f"dlog failed for p={p}, r={r}, v={v}, k={k}")
        d = tbl[h]
        x += d * r_pow
        if d:
            cur_t = (cur_t * pow(g_inv, d * r_pow, p)) % p
        r_pow *= r
    check(pow(gen, x, p) == target, f"dlog verify failed for p={p}, r={r}, v={v}")
    return x


def get_direction_at_prime_power(p, e, r, v):
    """Exact projective direction (g0, g1, r^v) in P^1(Z/r^v Z) for line L(k, l) = 0 mod r^v."""
    mod = r ** v
    step = e // mod
    a = pow(2, step, p)
    b = pow(3, step, p)
    if pow(a, mod // r, p) != 1:
        lam = discrete_log_prime_power(a, b, r, v, p)
        return (1, lam, mod)
    else:
        mu = discrete_log_prime_power(b, a, r, v, p)
        return (mu, 1, mod)


# ---------- Shared Fork Globals ----------
_G_B_RHO = None
_G_PRIOR_TABLES = None
_G_Q_TABLES = None
_G_ALL_ODD_PS = None
_G_TARGET_QS = None
_G_TARGET_SET = None

_G_PS_SET = None
_G_RHO_MAP = None
_G_LAM_MAT_INT = None  # (s, t) -> (num, den)
_G_PREF_FLAT = None    # (s, t) -> list of (re, im, rad, |re|+|im|)
_G_TAB_LE500 = None    # d_odd -> list of (re, im, rad)
_G_TAIL_Q = None       # q -> list of (re, im, rad)
_G_DMAX = 500
_G_S_MAX = 12
_G_T_MAX = 7


def _ball_2d_row_chunk(rows):
    """Pure-integer B=10^40 2D ball DFT sweep for a subset of rows i in [0..384], j >= i."""
    B_rho = _G_B_RHO
    prior_tables = _G_PRIOR_TABLES
    q_tables = _G_Q_TABLES
    all_odd_ps = _G_ALL_ODD_PS
    target_qs = _G_TARGET_QS
    target_set = _G_TARGET_SET
    M = M_WHEEL

    # Pre-split odd primes into segments between target q's
    segs = []
    cur = []
    for r in all_odd_ps:
        if r in target_set:
            segs.append((cur, r))
            cur = []
        cur.append(r)

    seg_data = []
    for rlist, q in segs:
        tabs = [prior_tables[r] for r in rlist]
        qidx, qtab = q_tables[q]
        seg_data.append((q, tabs, qidx, qtab))

    # Accumulate real part & radius at scale B^2 (only one final // B at end!)
    re_acc = {q: 0 for q in target_qs}
    rad_acc = {q: 0 for q in target_qs}
    max_rad_mat = {q: 0 for q in target_qs}
    _B = B

    for i in rows:
        br_row = B_rho[i]
        for j in range(i, M):
            w = 1 if i == j else 2
            br_r, br_i, br_e = br_row[j]
            bm = (br_r if br_r >= 0 else -br_r) + (br_i if br_i >= 0 else -br_i)

            pr = _B
            pi = 0
            pe = 0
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
                if me > max_rad_mat[q]:
                    max_rad_mat[q] = me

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

    return re_acc, rad_acc, max_rad_mat


def compute_head_pos_gcd_and_survivors(q, M, cutoff, d_max, ps_set):
    """Exact rational Delta(a, b, d_odd), h_odd(d_odd), and genuine surviving primes."""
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
        for r, _ in fac:
            if r >= 5:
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
        dlist = odd_divisor_weights(fac, d_max)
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


def compute_pos_gcd_correction_lo_fast(q, d_odd_list, delta_abd, h_odd_map,
                                       pref_c_arr, st_to_idx, tab_le500, tail_q, lam_mat_int, s_max, t_max):
    """Exact certified S=10^24 LOWER bound on D2 positive-gcd subtraction using pure-integer balls.

    Uses precomputed tab_le500[d_odd][c] * tail_q[c] (valid for all q > 500, dmax <= 500)
    and exact 384-bit pure-integer C dot-product kernel for M_lo(s, t, d_odd).
    """
    by_d = defaultdict(list)
    for (a, b, d_odd), w in delta_abd.items():
        if a <= s_max and b <= t_max:
            by_d[d_odd].append((a, b, w))

    M = M_WHEEL
    _B = B
    _B2 = B2
    _S = S
    total_corr_lo = 0
    n_classes_used = 0
    max_q = (s_max + 1) * (t_max + 1)
    tab_c = (ctypes.c_uint64 * (M * 12))()
    st_idxs_c = (ctypes.c_int32 * max_q)()
    out_re_c = (ctypes.c_uint64 * (max_q * 6))()
    out_rad_c = (ctypes.c_uint64 * (max_q * 6))()
    _dot = _BALL_LIB.ball_re_dot_batch

    for d_odd in d_odd_list:
        pts = by_d.get(d_odd)
        if not pts:
            continue
        delta_grid = [[F(0)] * (t_max + 1) for _ in range(s_max + 1)]
        for a, b, w in pts:
            delta_grid[a][b] += w
        for s in range(s_max + 1):
            row = delta_grid[s]
            prow = delta_grid[s - 1] if s > 0 else None
            for t in range(t_max + 1):
                val = row[t]
                if s > 0:
                    val += prow[t]
                if t > 0:
                    val += row[t - 1]
                if s > 0 and t > 0:
                    val -= prow[t - 1]
                row[t] = val

        # Collect active (s, t) queries for this d_odd
        queries = []
        n_q = 0
        for s in range(s_max + 1):
            row = delta_grid[s]
            for t in range(t_max + 1):
                d_frac = row[t]
                if d_frac == 0:
                    continue
                d_lo = (d_frac.numerator * _S) // d_frac.denominator
                st_idxs_c[n_q] = st_to_idx[(s, t)]
                queries.append((s, t, d_lo))
                n_q += 1
        if n_q == 0:
            continue

        # Build exact ball 1D DFT vector tab[c] = tab_le500[d_odd][c] * tail_q[c] and pack into C buffer
        tbase = tab_le500[d_odd]
        _M64 = _MASK64
        _M192 = _MASK192
        for c in range(M):
            r1, i1, e1 = tbase[c]
            r2, i2, e2 = tail_q[c]
            pr = r1 * r2 - i1 * i2
            pi = r1 * i2 + i1 * r2
            nr = pr // _B
            ni = pi // _B
            if e1 == 0 and e2 == 0:
                ne = 0 if (pr == nr * _B and pi == ni * _B) else 2
            else:
                m1 = (r1 if r1 >= 0 else -r1) + (i1 if i1 >= 0 else -i1)
                m2 = (r2 if r2 >= 0 else -r2) + (i2 if i2 >= 0 else -i2)
                ne = (e1 * m2 + e2 * m1 + e1 * e2 + _B - 1) // _B + 2
            nm = (nr if nr >= 0 else -nr) + (ni if ni >= 0 else -ni)
            off = c * 12
            ur = nr & _M192
            ui = ni & _M192
            tab_c[off] = ur & _M64
            tab_c[off + 1] = (ur >> 64) & _M64
            tab_c[off + 2] = ur >> 128
            tab_c[off + 3] = ui & _M64
            tab_c[off + 4] = (ui >> 64) & _M64
            tab_c[off + 5] = ui >> 128
            tab_c[off + 6] = ne & _M64
            tab_c[off + 7] = (ne >> 64) & _M64
            tab_c[off + 8] = ne >> 128
            tab_c[off + 9] = nm & _M64
            tab_c[off + 10] = (nm >> 64) & _M64
            tab_c[off + 11] = nm >> 128

        _dot(M, pref_c_arr, tab_c, n_q, st_idxs_c, out_re_c, out_rad_c)

        hd = h_odd_map[d_odd]
        h_num, h_den = hd.numerator, hd.denominator
        d_acc = 0
        for qi, (s, t, d_lo) in enumerate(queries):
            re_sum = _unpack_s384(out_re_c, qi * 6)
            rad_sum = _unpack_u384(out_rad_c, qi * 6)
            m_lo = ((re_sum - rad_sum) * _S) // _B2
            if d_lo > m_lo:
                raise RuntimeError(
                    f"Invalid D2 subtraction q={q} d_odd={d_odd} ({s},{t}): d_lo={d_lo} > m_lo={m_lo}"
                )
            ln, ld = lam_mat_int[(s, t)]
            d_acc += (ln * d_lo * (2 * m_lo - d_lo)) // (ld * _S)
            n_classes_used += 1
        total_corr_lo += (h_num * d_acc) // h_den

    return total_corr_lo, n_classes_used


def compute_affine_and_dir_kk_exact_fast(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 surviving-head affine (Z/144Z)^2 + D4 direction-bucket savings (pure int)."""
    if not survivors:
        return {
            "gen_lo_S": 0,
            "aff_save_lo_S": 0,
            "dir_only_save_lo_S": 0,
            "comb_save_lo_S": 0,
            "dir_incr_over_aff_lo_S": 0,
            "n_pairs_aff_imp": 0,
            "n_pairs_dir_imp": 0,
            "buckets_r": {},
        }

    # Precompute integer rho_num/rho_den table
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    _S = S
    _gcd = gcd

    items = []
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        vq = 0
        tmp = e
        while tmp % q == 0:
            tmp //= q
            vq += 1
        dirs = {}
        for r in DIR_PRIMES:
            vr = odd_dict.get(r, 0)
            if vr >= 1:
                dirs[r] = get_direction_at_prime_power(p, e, r, vr)
        # Flatten direction fields for fast inner loop: (a, b, odd_dict, vq, d5, d7, d11)
        items.append((g2, g3, a, b, odd_dict, vq, dirs.get(5), dirs.get(7), dirs.get(11)))

    by_grad = defaultdict(list)
    for it in items:
        by_grad[(it[0], it[1])].append(it[2:])  # (a, b, od, vq, d5, d7, d11)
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

    q_pow_cache = {v: q ** v for v in range(1, 30)}
    q_inv_lo = {v: _S // q_pow_cache[v] for v in range(1, 30)}
    q_inv_hi = {v: (_S + q_pow_cache[v] - 1) // q_pow_cache[v] for v in range(1, 30)}

    d0_num, d0_den = D0.numerator, D0.denominator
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
            an_n = an * num_n
            ad_base = ad * 20736  # ad * 256 * 81

            same = (idx1 == idx2)
            n1 = len(lst1)
            n2 = len(lst2)
            for ii in range(n1):
                a1, b1, od1, vq1, d1_5, d1_7, d1_11 = lst1[ii]
                j_start = ii if same else 0
                j_end = n1 if same else n2
                for jj in range(j_start, j_end):
                    a2, b2, od2, vq2, d2_5, d2_7, d2_11 = lst2[jj]
                    mult = 1 if (same and ii == jj) else 2
                    A = a1 if a1 >= a2 else a2
                    B_exp = b1 if b1 >= b2 else b2
                    rn, rd = rho_int[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]

                    if not od1 and not od2:
                        vs = vq1 + vq2
                        w_lo = mult * q_inv_lo[vs]
                        w_hi = mult * q_inv_hi[vs]
                    else:
                        num_d = mult
                        den_d = q_pow_cache[vq1 + vq2]
                        for r, vx in od1.items():
                            vy = od2.get(r, 0)
                            mx = vx if vx >= vy else vy
                            num_d *= 20
                            den_d *= 17 * (r ** mx)
                        for r, vy in od2.items():
                            if r not in od1:
                                num_d *= 20
                                den_d *= 17 * (r ** vy)
                        ns = num_d * _S
                        w_lo = ns // den_d
                        w_hi = (ns + den_d - 1) // den_d

                    den23 = (1 << A) * (3 ** B_exp)
                    g_den = rd * den23
                    gen_lo = (w_lo * rn) // g_den
                    gen_hi = (w_hi * rn + g_den - 1) // g_den
                    tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
                    aff_den = ad_base * tail_den
                    aff_hi = (w_hi * an_n + aff_den - 1) // aff_den

                    # Exact integer direction collision ratio dr_num / dr_den
                    dr_num = 1
                    dr_den = 1
                    if d1_5 is not None and d2_5 is not None:
                        mt = d1_5[2] if d1_5[2] <= d2_5[2] else d2_5[2]
                        det = (d1_5[0] * d2_5[1] - d2_5[0] * d1_5[1]) % mt
                        dr_num *= _gcd(det, mt)
                        dr_den *= mt
                    if d1_7 is not None and d2_7 is not None:
                        mt = d1_7[2] if d1_7[2] <= d2_7[2] else d2_7[2]
                        det = (d1_7[0] * d2_7[1] - d2_7[0] * d1_7[1]) % mt
                        dr_num *= _gcd(det, mt)
                        dr_den *= mt
                    if d1_11 is not None and d2_11 is not None:
                        mt = d1_11[2] if d1_11[2] <= d2_11[2] else d2_11[2]
                        det = (d1_11[0] * d2_11[1] - d2_11[0] * d1_11[1]) % mt
                        dr_num *= _gcd(det, mt)
                        dr_den *= mt

                    tot_gen_lo += gen_lo
                    aff_imp = aff_hi < gen_lo
                    aff_used_hi = aff_hi if aff_imp else gen_hi
                    if aff_imp:
                        tot_aff_save_lo += (gen_lo - aff_hi)
                        n_aff_imp += mult

                    if dr_num < dr_den:
                        n_dir_imp += mult
                        dir_only_hi = (gen_hi * dr_num + dr_den - 1) // dr_den
                        if dir_only_hi < gen_lo:
                            tot_dir_only_save_lo += (gen_lo - dir_only_hi)
                        comb_hi = (aff_used_hi * dr_num + dr_den - 1) // dr_den
                        if comb_hi < gen_lo:
                            tot_comb_save_lo += (gen_lo - comb_hi)
                        aff_used_lo = (w_lo * an_n) // aff_den if aff_imp else gen_lo
                        if comb_hi < aff_used_lo:
                            tot_dir_incr_lo += (aff_used_lo - comb_hi)
                    else:
                        if aff_imp:
                            tot_comb_save_lo += (gen_lo - aff_hi)

    # Exact mod-r direction bucket diagnostics (D_r counted ONCE)
    buckets_r = {}
    for r in DIR_PRIMES:
        k_by_c = defaultdict(F)
        cnt_by_c = defaultdict(int)
        for p, e, i, a, b, fac, odd_w in survivors:
            v = dict(fac)
            vr = v.get(r, 0)
            if vr < 1:
                continue
            g0, g1, _ = get_direction_at_prime_power(p, e, r, vr)
            c_mod_r = (g0 % r, g1 % r)
            k_by_c[c_mod_r] += F(1, e)
            cnt_by_c[c_mod_r] += 1
        k_tot = sum(k_by_c.values(), F(0))
        sum_k2 = sum((v * v for v in k_by_c.values()), F(0))
        max_k = max(k_by_c.values()) if k_by_c else F(0)
        kk_sav = D_PRIOR * (r - 1) * (k_tot * k_tot - sum_k2)
        coll_ratio = (sum_k2 / (k_tot * k_tot)) if k_tot > 0 else F(0)
        buckets_r[str(r)] = {
            "n_surv_active": sum(cnt_by_c.values()),
            "n_buckets_occupied": len(k_by_c),
            "n_buckets_total": r + 1,
            "K_total_S": str((k_tot.numerator * S) // k_tot.denominator),
            "max_K_c_S": str((max_k.numerator * S) // max_k.denominator),
            "sum_K_c2_S": str((sum_k2.numerator * S) // sum_k2.denominator),
            "collision_ratio_S": str((coll_ratio.numerator * S) // coll_ratio.denominator),
            "D4_KK_telescoping_D_once_q_S": str((kk_sav.numerator * S) // kk_sav.denominator),
        }

    return {
        "gen_lo_S": tot_gen_lo,
        "aff_save_lo_S": tot_aff_save_lo,
        "dir_only_save_lo_S": tot_dir_only_save_lo,
        "comb_save_lo_S": tot_comb_save_lo,
        "dir_incr_over_aff_lo_S": tot_dir_incr_lo,
        "n_pairs_aff_imp": n_aff_imp,
        "n_pairs_dir_imp": n_dir_imp,
        "buckets_r": buckets_r,
    }


def _d2_d4_worker(q_tasks):
    """Worker running D2 + Affine + D4 for a list of (q, cutoff, qw_rho_hi_S, ball_rad_rho_B, w17_row)."""
    ps_set = _G_PS_SET
    rho_map = _G_RHO_MAP
    lam_mat_int = _G_LAM_MAT_INT
    pref_c_arr = _G_PREF_C_ARR
    st_to_idx = _G_ST_TO_IDX
    tab_le500 = _G_TAB_LE500
    tail_q_map = _G_TAIL_Q
    dmax = _G_DMAX
    s_max = _G_S_MAX
    t_max = _G_T_MAX

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    results = []

    for q, cutoff, qw_rho_hi, ball_rad_rho_B, w17_row in q_tasks:
        t0 = perf_counter()
        delta_abd, h_odd_map, d_odd_list, survivors, stats = compute_head_pos_gcd_and_survivors(
            q, M_WHEEL, cutoff, dmax, ps_set
        )
        corr_pg_lo, n_cls = compute_pos_gcd_correction_lo_fast(
            q, d_odd_list, delta_abd, h_odd_map,
            pref_c_arr, st_to_idx, tab_le500, tail_q_map[q], lam_mat_int, s_max, t_max
        )
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0")

        kk = compute_affine_and_dir_kk_exact_fast(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        aff_save_lo = kk["aff_save_lo_S"]
        comb_save_lo = kk["comb_save_lo_S"]
        gen_head_lo = kk["gen_lo_S"]

        q_pg_aff_hi = q_pg_hi - aff_save_lo
        q_pg_dir_hi = q_pg_hi - comb_save_lo
        check(q_pg_aff_hi >= 0 and q_pg_dir_hi >= 0, f"q={q}: negative final charge")
        check(q_pg_hi >= gen_head_lo, f"q={q}: gen_head_lo > q_pg_hi")
        tail_pg_hi = q_pg_hi - gen_head_lo

        # Stage charges (divided by CHARGE_DEN = 51/100)
        stg_qw_rho_hi = q_to_stg_hi(qw_rho_hi)
        stg_pg_noaff_hi = q_to_stg_hi(q_pg_hi)
        stg_pg_aff_hi = q_to_stg_hi(q_pg_aff_hi)
        stg_pg_dir_hi = q_to_stg_hi(q_pg_dir_hi)
        stg_pg_tail_hi = q_to_stg_hi(tail_pg_hi)
        stg_aff_save_lo = q_to_stg_lo(aff_save_lo)
        stg_comb_save_lo = q_to_stg_lo(comb_save_lo)
        stg_dir_incr_lo = q_to_stg_lo(kk["dir_incr_over_aff_lo_S"])

        w17_qw_rho_hi = int(w17_row["qw_rho_hi_S"])
        w17_stg_fin_hi = int(w17_row["stg_fin_hi_S"])
        w17_q_comb_rho_hi = int(w17_row["q_comb_rho_hi_S"])
        w17_gen_head_hi = int(w17_row["gen_head_hi_S"])
        w17_tail_stg_hi = q_to_stg_hi(w17_q_comb_rho_hi - w17_gen_head_hi)

        dt = perf_counter() - t0
        results.append({
            "q": q,
            "cutoff": cutoff,
            "dmax_odd": dmax,
            "s_max": s_max,
            "t_max": t_max,
            "ball_qw_rho_hi_S": str(qw_rho_hi),
            "ball_rad_rho_B": str(ball_rad_rho_B),
            "w17_c128_qw_rho_hi_S": str(w17_qw_rho_hi),
            "c128_geq_ball_qw_rho_hi": (w17_qw_rho_hi >= qw_rho_hi),
            "diff_c128_minus_ball_qw_rho_hi_S": str(w17_qw_rho_hi - qw_rho_hi),
            "corr_pos_gcd_lo_S": str(corr_pg_lo),
            "n_d_odd": len(d_odd_list),
            "n_std_classes_used": n_cls,
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "aff_save_lo_S": str(aff_save_lo),
            "dir_only_save_lo_S": str(kk["dir_only_save_lo_S"]),
            "comb_aff_dir_save_lo_S": str(comb_save_lo),
            "dir_incr_over_aff_lo_S": str(kk["dir_incr_over_aff_lo_S"]),
            "q_pos_gcd_aff_hi_S": str(q_pg_aff_hi),
            "q_pos_gcd_dir_hi_S": str(q_pg_dir_hi),
            "gen_head_lo_S": str(gen_head_lo),
            "tail_pos_gcd_hi_S": str(tail_pg_hi),
            "stg_qw_rho_hi_S": str(stg_qw_rho_hi),
            "stg_pos_gcd_noaff_hi_S": str(stg_pg_noaff_hi),
            "stg_pos_gcd_aff_hi_S": str(stg_pg_aff_hi),
            "stg_pos_gcd_dir_hi_S": str(stg_pg_dir_hi),
            "stg_pos_gcd_tail_hi_S": str(stg_pg_tail_hi),
            "stg_aff_save_lo_S": str(stg_aff_save_lo),
            "stg_comb_save_lo_S": str(stg_comb_save_lo),
            "stg_dir_incr_over_aff_lo_S": str(stg_dir_incr_lo),
            "w17_stg_fin_hi_S": str(w17_stg_fin_hi),
            "w17_stg_tail_hi_S": str(w17_tail_stg_hi),
            "delta_pg_vs_w17_tot_S": str(stg_pg_aff_hi - w17_stg_fin_hi),
            "delta_pg_dir_vs_w17_tot_S": str(stg_pg_dir_hi - w17_stg_fin_hi),
            "n_pairs_aff_imp": kk["n_pairs_aff_imp"],
            "n_pairs_dir_imp": kk["n_pairs_dir_imp"],
            "stats": stats,
            "dir_buckets_mod_r": kk["buckets_r"],
            "runtime_ms": int(dt * 1000),
        })
    return results


def build_tab_le500(psi, primes_le500, dmax):
    """Precompute exact 1D ball DFT vector tab_le500[d_odd][c] for all d_odd <= dmax coprime to 6."""
    M = M_WHEEL
    odd_ps_le500 = [r for r in primes_le500 if 5 <= r < 500]
    f0_cache = {}
    full_le500 = [BALL_ONE] * M
    for r in odd_ps_le500:
        rmod = r % M
        arr = [w17.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        f0_cache[r] = arr
        for c in range(M):
            full_le500[c] = b_mul(full_le500[c], arr[c])

    fv_cache = {}
    tab_le500 = {1: full_le500}
    rest_cache = {}
    for d in range(5, dmax + 1):
        if d % 2 == 0 or d % 3 == 0:
            continue
        fac = dict(h16.factors(d))
        odd_items = tuple(sorted(fac.items()))
        odd_primes = tuple(r for r, _ in odd_items)
        if odd_primes not in rest_cache:
            excl = set(odd_primes)
            tvec = [BALL_ONE] * M
            for r in odd_ps_le500:
                if r not in excl:
                    arr = f0_cache[r]
                    for c in range(M):
                        tvec[c] = b_mul(tvec[c], arr[c])
            rest_cache[odd_primes] = tvec
        tvec = list(rest_cache[odd_primes])
        for r, v in odd_items:
            if (r, v) not in fv_cache:
                rmod = r % M
                fv_cache[(r, v)] = [w17.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
            arr = fv_cache[(r, v)]
            for c in range(M):
                tvec[c] = b_mul(tvec[c], arr[c])
        tab_le500[d] = tvec
    return tab_le500


def build_tail_q_map(psi, all_odd_ps, target_qs):
    """Precompute tail_q[q][c] = prod_{500 < r < q} f0(r)[c] * fq(q)[c] for all target q > 500."""
    M = M_WHEEL
    tail_q_map = {}
    cur_prod = [BALL_ONE] * M
    target_set = set(target_qs)
    for r in all_odd_ps:
        if r < 500:
            continue
        rmod = r % M
        if r in target_set:
            fq = [w17.local_f_1d_q_ball(r, psi[c][rmod]) for c in range(M)]
            tail_q_map[r] = [b_mul(cur_prod[c], fq[c]) for c in range(M)]
        arr = [w17.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        for c in range(M):
            cur_prod[c] = b_mul(cur_prod[c], arr[c])
    return tail_q_map


def main():
    global _G_B_RHO, _G_PRIOR_TABLES, _G_Q_TABLES, _G_ALL_ODD_PS, _G_TARGET_QS, _G_TARGET_SET
    global _G_PS_SET, _G_RHO_MAP, _G_LAM_MAT_INT, _G_PREF_C_ARR, _G_ST_TO_IDX, _G_TAB_LE500, _G_TAIL_Q
    global _G_DMAX, _G_S_MAX, _G_T_MAX

    ap = argparse.ArgumentParser()
    ap.add_argument("--s-max", type=int, default=12)
    ap.add_argument("--t-max", type=int, default=7)
    ap.add_argument("--dmax", type=int, default=500)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--phase", choices=["all", "ball", "d2d4"], default="all")
    ap.add_argument("--ball-cache", type=str, default="/working_dir/c_88ec5e7cd87efdd6/w19a03_ball2d_cache.json")
    ap.add_argument("--out-json", type=str, default="/working_dir/c_88ec5e7cd87efdd6/w19a03_midband_500_2000_results.json")
    args = ap.parse_args()

    _G_DMAX = args.dmax
    _G_S_MAX = args.s_max
    _G_T_MAX = args.t_max

    t_start = perf_counter()
    print("=== WAVE 19A-03: GLOBAL D2 + D4 + PURE-INTEGER BALL DFT ON MID-BAND (500, 2000], 208 PRIMES ===")
    print(f"Pinned schedule: delta={DELTA}, D_r={D_PRIOR}, charge_den={CHARGE_DEN}, D0={D0}, M={M_WHEEL}")
    print(f"Parameters: B=10^40, S=10^24, dmax={args.dmax}, s_max={args.s_max}, t_max={args.t_max}, workers={args.workers}, phase={args.phase}")
    print("Zero numpy/complex128/float64 in certified bounds; zero bare assert statements.\n", flush=True)

    w17.verify_constants()
    rho_map, lam_base, lam_fn, n_tele = verify_and_build_lambda(RHO_JSON)
    print(f"[1/6] Verified 15/15 base lambda(s,t) >= 0 and {n_tele}/45 telescoping reconstructions PASS.", flush=True)

    with open(W17_MID_JSON) as fh:
        w17_mid = json.load(fh)
    w17_rows = w17_mid["rows_500_2000"]
    check(len(w17_rows) == 208, f"Expected 208 primes in rows_500_2000, got {len(w17_rows)}")
    target_qs = [int(r["q"]) for r in w17_rows]
    w17_by_q = {int(r["q"]): r for r in w17_rows}
    cutoffs = {int(r["q"]): int(r["cutoff"]) for r in w17_rows}
    max_cut = max(cutoffs.values())

    all_ps = h16.primes_upto(BAND_HI)
    all_odd_ps = [r for r in all_ps if 5 <= r <= BAND_HI]
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])

    ball_dt = 0.0
    qw_rho_hi_map = {}
    qw_rho_lo_map = {}
    ball_rad_rho_B_map = {}
    c128_sound_count = 0

    if args.phase in ("all", "ball"):
        t_b = perf_counter()
        idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
        _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M_WHEEL)
        for a, b in [(0, 1), (1, 17), (100, 200), (383, 384)]:
            check(B_rho[a][b][0] == B_rho[b][a][0] and B_rho[a][b][1] == B_rho[b][a][1],
                  f"B_rho symmetry mismatch at ({a},{b})")
        print(f"[2/6] Built B=10^40 basis & B_rho in {perf_counter() - t_b:.2f}s", flush=True)

        t_tab = perf_counter()
        prior_tables = {r: w17.build_local_2d_table(psi, r, is_q=False) for r in all_odd_ps if r < max(target_qs)}
        q_tables = {q: w17.build_local_2d_table(psi, q, is_q=True) for q in target_qs}
        print(f"[3/6] Built local 2D ball tables ({len(prior_tables)} prior, {len(q_tables)} q) in {perf_counter() - t_tab:.2f}s", flush=True)

        _G_B_RHO = B_rho
        _G_PRIOR_TABLES = prior_tables
        _G_Q_TABLES = q_tables
        _G_ALL_ODD_PS = all_odd_ps
        _G_TARGET_QS = target_qs
        _G_TARGET_SET = set(target_qs)

        row_chunks = [list(range(w, M_WHEEL, args.workers)) for w in range(args.workers)]
        t_p1 = perf_counter()
        with Pool(processes=args.workers) as pool:
            parts = pool.map(_ball_2d_row_chunk, row_chunks)
        ball_dt = perf_counter() - t_p1

        cache_entries = {}
        for q in target_qs:
            re_tot = sum(p[0][q] for p in parts)
            rad_tot = sum(p[1][q] for p in parts)
            lo_S = ((re_tot - rad_tot) * S) // B2
            hi_S = cdiv((re_tot + rad_tot) * S, B2)
            rad_B = cdiv(rad_tot, B)
            qw_rho_lo_map[q] = lo_S
            qw_rho_hi_map[q] = hi_S
            ball_rad_rho_B_map[q] = rad_B
            if int(w17_by_q[q]["qw_rho_hi_S"]) >= hi_S:
                c128_sound_count += 1
            cache_entries[str(q)] = {
                "qw_rho_lo_S": str(lo_S),
                "qw_rho_hi_S": str(hi_S),
                "ball_rad_rho_B": str(rad_B),
            }
        with open(args.ball_cache, "w") as cf:
            json.dump({
                "B": str(B),
                "S": str(S),
                "M": M_WHEEL,
                "n_primes": len(target_qs),
                "ball_2d_sweep_s": round(ball_dt, 3),
                "c128_geq_ball_hi_count": c128_sound_count,
                "primes": cache_entries,
            }, cf, indent=2)
        print(f"[4/6] Pure-integer B=10^40 2D ball DFT sweep for all 208 primes finished in {ball_dt:.2f}s "
              f"(w17 c128 >= ball_hi: {c128_sound_count}/208) -> saved {args.ball_cache}", flush=True)
        del prior_tables, q_tables, _G_PRIOR_TABLES, _G_Q_TABLES, _G_B_RHO
        if args.phase == "ball":
            return
    else:
        with open(args.ball_cache) as cf:
            bc = json.load(cf)
        check(int(bc["B"]) == B and int(bc["S"]) == S and int(bc["M"]) == M_WHEEL, "ball cache constant mismatch")
        ball_dt = bc.get("ball_2d_sweep_s", 0.0)
        for q in target_qs:
            e = bc["primes"][str(q)]
            qw_rho_lo_map[q] = int(e["qw_rho_lo_S"])
            qw_rho_hi_map[q] = int(e["qw_rho_hi_S"])
            ball_rad_rho_B_map[q] = int(e["ball_rad_rho_B"])
            if int(w17_by_q[q]["qw_rho_hi_S"]) >= qw_rho_hi_map[q]:
                c128_sound_count += 1
        print(f"[2/6] Loaded pure-integer B=10^40 2D ball cache ({len(qw_rho_hi_map)} primes, "
              f"sweep={ball_dt:.2f}s, c128>=ball_hi: {c128_sound_count}/208)", flush=True)

    # Sieve primes up to 2*max_cut + 1
    t_s = perf_counter()
    ps_set = set(h16.primes_upto(2 * max_cut + 1))
    print(f"[3/6] Sieved primes up to {2 * max_cut + 1:,} ({len(ps_set):,} primes) in {perf_counter() - t_s:.2f}s", flush=True)

    # Build prefix vectors, tab_le500, tail_q
    t_b = perf_counter()
    pref_vecs = build_base_prefix_vectors_ball(psi, c1, c2, args.s_max, args.t_max)
    st_keys = sorted(pref_vecs.keys())
    st_to_idx = {k: idx for idx, k in enumerate(st_keys)}
    pref_c_arr = (ctypes.c_uint64 * (len(st_keys) * M_WHEEL * 12))()
    for idx, k in enumerate(st_keys):
        vec = pref_vecs[k]
        base = idx * M_WHEEL * 12
        for c in range(M_WHEEL):
            br, bi, be = vec[c]
            bm = (br if br >= 0 else -br) + (bi if bi >= 0 else -bi)
            off = base + c * 12
            _pack_s192(pref_c_arr, off, br)
            _pack_s192(pref_c_arr, off + 3, bi)
            _pack_u192(pref_c_arr, off + 6, be)
            _pack_u192(pref_c_arr, off + 9, bm)
    lam_mat_int = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(args.s_max + 1)
        for t in range(args.t_max + 1)
    }
    tab_le500 = build_tab_le500(psi, all_ps, args.dmax)
    tail_q_map = build_tail_q_map(psi, all_odd_ps, target_qs)
    print(f"[4/6] Built prefix vecs, tab_le500 ({len(tab_le500)}), tail_q ({len(tail_q_map)}) in {perf_counter() - t_b:.2f}s", flush=True)

    # Phase B: D2 + Affine + D4 across all 208 primes in parallel
    _G_PS_SET = ps_set
    _G_RHO_MAP = rho_map
    _G_LAM_MAT_INT = lam_mat_int
    _G_PREF_C_ARR = pref_c_arr
    _G_ST_TO_IDX = st_to_idx
    _G_TAB_LE500 = tab_le500
    _G_TAIL_Q = tail_q_map

    all_tasks = [
        (q, cutoffs[q], qw_rho_hi_map[q], ball_rad_rho_B_map[q], w17_by_q[q])
        for q in target_qs
    ]
    task_chunks = [all_tasks[w::args.workers] for w in range(args.workers)]
    t_p2 = perf_counter()
    with Pool(processes=args.workers) as pool:
        part_res = pool.map(_d2_d4_worker, task_chunks)
    d2d4_dt = perf_counter() - t_p2
    rows_out = sorted((r for chunk in part_res for r in chunk), key=lambda x: x["q"])
    check(len(rows_out) == 208, f"Expected 208 output rows, got {len(rows_out)}")
    print(f"[5/6] D2 + Affine + D4 for all 208 primes finished in {d2d4_dt:.2f}s\n", flush=True)

    # Exact integer sum consistency checks
    tot_w17_qw_rho_hi_S = sum(int(r["w17_c128_qw_rho_hi_S"]) for r in rows_out)
    tot_ball_qw_rho_hi_S = sum(int(r["ball_qw_rho_hi_S"]) for r in rows_out)
    tot_corr_pg_lo_S = sum(int(r["corr_pos_gcd_lo_S"]) for r in rows_out)
    tot_q_pg_noaff_hi_S = sum(int(r["q_pos_gcd_noaff_hi_S"]) for r in rows_out)
    tot_aff_save_lo_S = sum(int(r["aff_save_lo_S"]) for r in rows_out)
    tot_dir_only_save_lo_S = sum(int(r["dir_only_save_lo_S"]) for r in rows_out)
    tot_comb_save_lo_S = sum(int(r["comb_aff_dir_save_lo_S"]) for r in rows_out)
    tot_dir_incr_lo_S = sum(int(r["dir_incr_over_aff_lo_S"]) for r in rows_out)
    tot_q_pg_aff_hi_S = sum(int(r["q_pos_gcd_aff_hi_S"]) for r in rows_out)
    tot_q_pg_dir_hi_S = sum(int(r["q_pos_gcd_dir_hi_S"]) for r in rows_out)
    tot_gen_head_lo_S = sum(int(r["gen_head_lo_S"]) for r in rows_out)
    tot_tail_pg_hi_S = sum(int(r["tail_pos_gcd_hi_S"]) for r in rows_out)
    tot_surv = sum(r["stats"]["n_surv"] for r in rows_out)

    check(tot_q_pg_noaff_hi_S == tot_ball_qw_rho_hi_S - tot_corr_pg_lo_S, "q_pg_noaff sum mismatch")
    check(tot_q_pg_aff_hi_S == tot_q_pg_noaff_hi_S - tot_aff_save_lo_S, "q_pg_aff sum mismatch")
    check(tot_q_pg_dir_hi_S == tot_q_pg_noaff_hi_S - tot_comb_save_lo_S, "q_pg_dir sum mismatch")
    check(tot_tail_pg_hi_S == tot_q_pg_noaff_hi_S - tot_gen_head_lo_S, "tail_pg sum mismatch")

    # Stage charge totals (exact ceiling sum of per-prime stage charges, matching w17a02)
    sum_stg_qw_rho_hi_S = sum(int(r["stg_qw_rho_hi_S"]) for r in rows_out)
    sum_stg_pg_noaff_hi_S = sum(int(r["stg_pos_gcd_noaff_hi_S"]) for r in rows_out)
    sum_stg_pg_aff_hi_S = sum(int(r["stg_pos_gcd_aff_hi_S"]) for r in rows_out)
    sum_stg_pg_dir_hi_S = sum(int(r["stg_pos_gcd_dir_hi_S"]) for r in rows_out)
    sum_stg_pg_tail_hi_S = sum(int(r["stg_pos_gcd_tail_hi_S"]) for r in rows_out)
    sum_stg_aff_save_lo_S = sum(int(r["stg_aff_save_lo_S"]) for r in rows_out)
    sum_stg_comb_save_lo_S = sum(int(r["stg_comb_save_lo_S"]) for r in rows_out)
    sum_stg_dir_incr_lo_S = sum(int(r["stg_dir_incr_over_aff_lo_S"]) for r in rows_out)

    # Global ceiling from summed q-space values (tighter, zero rounding accumulation)
    stg_ball_qw_rho_hi_S = q_to_stg_hi(tot_ball_qw_rho_hi_S)
    stg_pg_noaff_global_hi_S = q_to_stg_hi(tot_q_pg_noaff_hi_S)
    stg_pg_aff_global_hi_S = q_to_stg_hi(tot_q_pg_aff_hi_S)
    stg_pg_dir_global_hi_S = q_to_stg_hi(tot_q_pg_dir_hi_S)

    w17_final_S = int(w17_mid["summary_500_2000"]["final_S"])
    w17_sum_stg_fin_hi_S = sum(int(r["w17_stg_fin_hi_S"]) for r in rows_out)
    w17_sum_stg_tail_hi_S = sum(int(r["w17_stg_tail_hi_S"]) for r in rows_out)
    w17_total_surv = int(w17_mid["summary_500_2000"]["total_surv"])
    check(tot_surv == w17_total_surv, f"Survivor count mismatch: {tot_surv} vs {w17_total_surv}")

    # Cross-check against Wave 18A-06 for q=503 and q=1009 if file present
    w18a06_checks = {}
    if os.path.exists(W18A06_JSON):
        with open(W18A06_JSON) as fh:
            j18 = json.load(fh)
        by_q19 = {r["q"]: r for r in rows_out}
        for row18 in j18["rows"]:
            q = row18["q"]
            if q in by_q19:
                r19 = by_q19[q]
                w18a06_checks[str(q)] = {
                    "qw_rho_hi_diff_S": str(int(r19["ball_qw_rho_hi_S"]) - int(row18["exact_ball_qw_rho_hi_S"])),
                    "corr_pg_lo_diff_S": str(int(r19["corr_pos_gcd_lo_S"]) - int(row18["corr_pos_gcd_lo_S"])),
                    "aff_save_lo_exact_match": r19["aff_save_lo_S"] == row18["aff_save_lo_S"],
                    "comb_aff_dir_save_lo_exact_match": r19["comb_aff_dir_save_lo_S"] == row18["comb_aff_dir_save_lo_S"],
                    "dir_incr_over_aff_lo_exact_match": r19["dir_incr_over_aff_lo_S"] == row18["dir_incr_over_aff_lo_S"],
                    "n_pairs_aff_imp_match": r19["n_pairs_aff_imp"] == row18["n_pairs_aff_imp"],
                    "n_pairs_dir_imp_match": r19["n_pairs_dir_imp"] == row18["n_pairs_dir_imp"],
                }

    total_time = perf_counter() - t_start
    d2_delta_S = stg_pg_aff_global_hi_S - w17_final_S
    d2d4_delta_S = stg_pg_dir_global_hi_S - w17_final_S
    tail_delta_S = sum_stg_pg_tail_hi_S - w17_sum_stg_tail_hi_S

    print("=== SUMMARY: MID-BAND (500, 2000], ALL 208 PRIMES ===")
    print(f"W17A-02 baseline (complex128, final_S):      {fmt_dec(w17_final_S, S, 8)}  ({w17_final_S})")
    print(f"W17A-02 sum(stg_fin_hi_S):                   {fmt_dec(w17_sum_stg_fin_hi_S, S, 8)}  ({w17_sum_stg_fin_hi_S})")
    print(f"W19A-03 ball qw_rho (stg, global cdiv):      {fmt_dec(stg_ball_qw_rho_hi_S, S, 8)}")
    print(f"W19A-03 D2 no-affine (stg, global cdiv):     {fmt_dec(stg_pg_noaff_global_hi_S, S, 8)}")
    print(f"W19A-03 D2 + affine (stg, global cdiv):      {fmt_dec(stg_pg_aff_global_hi_S, S, 8)}  (delta vs W17: {fmt_dec(d2_delta_S, S, 8)}, {fmt_pct_num(d2_delta_S, w17_final_S, 4)})")
    print(f"W19A-03 D2 + D4 (stg, global cdiv):          {fmt_dec(stg_pg_dir_global_hi_S, S, 8)}  (delta vs W17: {fmt_dec(d2d4_delta_S, S, 8)}, {fmt_pct_num(d2d4_delta_S, w17_final_S, 4)})")
    print(f"W19A-03 D2 + D4 sum(stg_pos_gcd_dir_hi_S):   {fmt_dec(sum_stg_pg_dir_hi_S, S, 8)}")
    print(f"W19A-03 D4 incr over affine (stg, floor):    {fmt_dec(sum_stg_dir_incr_lo_S, S, 8)}")
    print(f"W19A-03 D2 tail (sum stg) vs W17 tail:       {fmt_dec(sum_stg_pg_tail_hi_S, S, 8)} vs {fmt_dec(w17_sum_stg_tail_hi_S, S, 8)} ({fmt_pct_num(tail_delta_S, w17_sum_stg_tail_hi_S, 4)})")
    print(f"Total survivors verified: {tot_surv} (matches W17A-02: {tot_surv == w17_total_surv})")
    print(f"W17 c128 qw_rho_hi >= Ball B=10^40 hi: {c128_sound_count}/208")
    print(f"Runtime: ball_2d={ball_dt:.2f}s, d2_d4={d2d4_dt:.2f}s, total={total_time:.2f}s")
    if w18a06_checks:
        print(f"Wave 18A-06 cross-check: {json.dumps(w18a06_checks)}")

    out = {
        "wave": "19A-03",
        "band": "(500, 2000]",
        "n_primes": len(rows_out),
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "M_WHEEL": M_WHEEL,
            "DIR_PRIMES": list(DIR_PRIMES),
            "s_max": args.s_max,
            "t_max": args.t_max,
            "dmax": args.dmax,
            "cutoffs": "10M for q<=700, 5M for q>700",
            "workers": args.workers,
            "pure_integer_ball_dft": True,
            "numpy_used": False,
            "complex128_used": False,
            "floats_in_certified_paths": 0,
            "bare_asserts": 0,
        },
        "lambda_verification": {
            "all_15_nonnegative": True,
            "telescoping_cases_passed": n_tele,
            "lambda_base": {f"({s},{t})": str(v) for (s, t), v in sorted(lam_base.items())},
        },
        "coverage": {
            "ball_dft_primes": 208,
            "d2_pos_gcd_primes": 208,
            "affine_144_primes": 208,
            "d4_direction_bucket_primes": 208,
            "total_survivors": tot_surv,
            "w17_c128_geq_ball_qw_rho_hi_count": c128_sound_count,
            "all_integer_sums_consistent": True,
        },
        "summary": {
            "w17_final_S": str(w17_final_S),
            "w17_final_dec": fmt_dec(w17_final_S, S, 8),
            "w17_sum_stg_fin_hi_S": str(w17_sum_stg_fin_hi_S),
            "w17_sum_stg_fin_hi_dec": fmt_dec(w17_sum_stg_fin_hi_S, S, 8),
            "w17_sum_stg_tail_hi_S": str(w17_sum_stg_tail_hi_S),
            "w17_sum_stg_tail_hi_dec": fmt_dec(w17_sum_stg_tail_hi_S, S, 8),
            "tot_w17_c128_qw_rho_hi_S": str(tot_w17_qw_rho_hi_S),
            "tot_ball_qw_rho_hi_S": str(tot_ball_qw_rho_hi_S),
            "tot_corr_pos_gcd_lo_S": str(tot_corr_pg_lo_S),
            "tot_q_pos_gcd_noaff_hi_S": str(tot_q_pg_noaff_hi_S),
            "tot_aff_save_lo_S": str(tot_aff_save_lo_S),
            "tot_dir_only_save_lo_S": str(tot_dir_only_save_lo_S),
            "tot_comb_aff_dir_save_lo_S": str(tot_comb_save_lo_S),
            "tot_dir_incr_over_aff_lo_S": str(tot_dir_incr_lo_S),
            "tot_q_pos_gcd_aff_hi_S": str(tot_q_pg_aff_hi_S),
            "tot_q_pos_gcd_dir_hi_S": str(tot_q_pg_dir_hi_S),
            "tot_gen_head_lo_S": str(tot_gen_head_lo_S),
            "tot_tail_pos_gcd_hi_S": str(tot_tail_pg_hi_S),
            "stg_ball_qw_rho_global_hi_S": str(stg_ball_qw_rho_hi_S),
            "stg_ball_qw_rho_global_hi_dec": fmt_dec(stg_ball_qw_rho_hi_S, S, 8),
            "stg_pg_noaff_global_hi_S": str(stg_pg_noaff_global_hi_S),
            "stg_pg_noaff_global_hi_dec": fmt_dec(stg_pg_noaff_global_hi_S, S, 8),
            "stg_pg_aff_global_hi_S": str(stg_pg_aff_global_hi_S),
            "stg_pg_aff_global_hi_dec": fmt_dec(stg_pg_aff_global_hi_S, S, 8),
            "stg_pg_dir_global_hi_S": str(stg_pg_dir_global_hi_S),
            "stg_pg_dir_global_hi_dec": fmt_dec(stg_pg_dir_global_hi_S, S, 8),
            "sum_stg_qw_rho_hi_S": str(sum_stg_qw_rho_hi_S),
            "sum_stg_pg_noaff_hi_S": str(sum_stg_pg_noaff_hi_S),
            "sum_stg_pg_aff_hi_S": str(sum_stg_pg_aff_hi_S),
            "sum_stg_pg_dir_hi_S": str(sum_stg_pg_dir_hi_S),
            "sum_stg_pg_tail_hi_S": str(sum_stg_pg_tail_hi_S),
            "sum_stg_aff_save_lo_S": str(sum_stg_aff_save_lo_S),
            "sum_stg_comb_save_lo_S": str(sum_stg_comb_save_lo_S),
            "sum_stg_dir_incr_lo_S": str(sum_stg_dir_incr_lo_S),
            "delta_d2_aff_vs_w17_final_S": str(d2_delta_S),
            "pct_d2_aff_vs_w17_final": fmt_pct_num(d2_delta_S, w17_final_S, 4),
            "delta_d2d4_vs_w17_final_S": str(d2d4_delta_S),
            "pct_d2d4_vs_w17_final": fmt_pct_num(d2d4_delta_S, w17_final_S, 4),
            "delta_d2_tail_vs_w17_tail_S": str(tail_delta_S),
            "pct_d2_tail_vs_w17_tail": fmt_pct_num(tail_delta_S, w17_sum_stg_tail_hi_S, 4),
        },
        "w18a06_cross_check": w18a06_checks,
        "runtime": {
            "ball_2d_sweep_s": round(ball_dt, 3),
            "d2_d4_phase_s": round(d2d4_dt, 3),
            "total_s": round(total_time, 3),
        },
        "rows_500_2000": rows_out,
    }

    out_path = os.path.abspath(args.out_json)
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    sha_json = hashlib.sha256(open(out_path, "rb").read()).hexdigest()
    sha_py = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
    print(f"\nSaved {out_path}")
    print(f"SHA-256 (JSON): {sha_json}")
    print(f"SHA-256 (PY):   {sha_py}")


if __name__ == "__main__":
    main()
