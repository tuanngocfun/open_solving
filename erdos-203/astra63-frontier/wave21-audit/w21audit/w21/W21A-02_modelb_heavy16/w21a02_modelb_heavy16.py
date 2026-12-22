#!/usr/bin/env python3
"""Wave 21A-02 (Goal 1): Model B DFT Heavy-16 [29, 97] at delta = 0.15.

Pure-integer-ball Model B certification on all 16 primes q in [29, 97] at
delta = 3/20 (0.15), D_PRIOR = 20/17, M = 385, CUTOFF = 5,000,000,
DMAX = 5000, (S_MAX, T_MAX) = (16, 10), B = 10^40, S = 10^24.

Model B replaces separate distortion factors D_5 * D_7 by a single joint-block
distortion factor D_{5,7} = 20/17 applied whenever 5 | lcm(e_1, e_2) OR
7 | lcm(e_1, e_2):
  - 2D DFT local factor at {5, 7}:
      F_{5,7}^{joint}(x_5, y_5, x_7, y_7; D) = (1 - D) + D * G_5(x_5, y_5) * G_7(x_7, y_7)
    At trivial character (1, 1): 166/51 (vs separate 5819/1734, ratio 5644/5819).
  - 1D moment M_1 local factor at {5, 7}:
      f_{5,7}^{joint}(x_5, x_7; D) = (1 - D) + D * g_5(x_5) * g_7(x_7)
    At trivial character (1, 1): 157/102 (vs separate 1342/867, ratio 2669/2684).
  - Section D2+ positive-gcd subtraction: EXACT Case 1 / Case 2 split
      Case 1 (gcd(e_1, 35) = 1): e_1 has v_5 = v_7 = 0, so tab uses f_{5,7}^{joint}
        and odd_divisor_weights only involves r >= 11 (inv_D = 17/20).
      Case 2 (gcd(e_1, 35) > 1): every pair (e_1, e_2) has weight D_{5,7} once
        (on e_1), so tab uses unweighted g_5(v_5) * g_7(v_7) and odd_divisor_weights
        uses inv_D = 1 for r in {5, 7} and inv_D = 17/20 for r >= 11.
  - Section D4+ surviving-head pairs: w_odd_bounds assigns ONE factor of 20/17
    if 5 in (od1 | od2) or 7 in (od1 | od2), and one factor of 20/17 per r >= 11
    in (od1 | od2). Direction collisions at all odd 5 <= r < q are unchanged.

Guarantees: 0 bare asserts | 0 floats in any certified bound | python3 -O ready.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd
from time import perf_counter
import hashlib
import json
import os
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W20_HEAVY_JSON = "/working_dir/c_f1747e554a7d588a/wave20_pkg/W20A-02_heavy16/w20a02_heavy16_d6_scarf_results.json"

sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

# ---------- Pinned Schedule Constants ----------
S = 10 ** 24
B = 10 ** 40
DELTA = F(3, 20)
D_PRIOR = F(20, 17)
CHARGE_DEN = F(51, 100)  # 4 * delta * (1 - delta)
D0 = F(5184, 2257)
MAX_RHO = F(756, 383)
M_WHEEL = 385  # 5 * 7 * 11
CUTOFF = 5_000_000
DMAX = 5000
S_MAX = 16
T_MAX = 10
Q16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]

F5_BASE = F(69, 34)
F7_BASE = F(253, 153)
F5_F7_BASE = F(5819, 1734)
F57_JOINT_BASE = F(166, 51)
F57_RATIO = F57_JOINT_BASE / F5_F7_BASE  # 5644/5819
F57_1D_SEP = F(1342, 867)
F57_1D_JOINT = F(157, 102)

BALL_ZERO = w17.BALL_ZERO
BALL_ONE = w17.BALL_ONE
b_add = w17.b_add
b_sub = w17.b_sub
b_mul = w17.b_mul
b_pow = w17.b_pow
b_scale_frac = w17.b_scale_frac
b_from_frac = w17.b_from_frac
cdiv = w17.cdiv
fdiv = w17.fdiv


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def ceil_S_frac(fr):
    return cdiv(fr.numerator * S, fr.denominator)


def floor_S_frac(fr):
    return fdiv(fr.numerator * S, fr.denominator)


def fmt_dec_S(scaled_int, scale=S, places=6):
    """Exact rounded-half-up decimal string from scaled integer — zero floats."""
    neg = scaled_int < 0
    v = -scaled_int if neg else scaled_int
    p10 = 10 ** places
    n = (2 * v * p10 + scale) // (2 * scale)
    q, r = divmod(n, p10)
    sign = "-" if neg and n != 0 else ""
    return f"{sign}{q}.{r:0{places}d}"


def fmt_pct_num(num, den, places=4):
    """Exact percentage string (100 * num / den) with explicit sign — zero floats."""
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


def verify_modelb_algebra():
    """Exact rational verification of Model B {5, 7} factors and D2+ identities."""
    def G_r(r, x, y):
        return (1 - F(x * y, r * r)) / ((1 - F(x, r)) * (1 - F(y, r)) * (1 - F(x * y, r)))

    F5_1 = 1 - D_PRIOR + D_PRIOR * G_r(5, 1, 1)
    F7_1 = 1 - D_PRIOR + D_PRIOR * G_r(7, 1, 1)
    F57_j = 1 - D_PRIOR + D_PRIOR * G_r(5, 1, 1) * G_r(7, 1, 1)
    check(F5_1 == F5_BASE, f"F5_BASE mismatch: {F5_1}")
    check(F7_1 == F7_BASE, f"F7_BASE mismatch: {F7_1}")
    check(F5_1 * F7_1 == F5_F7_BASE, f"F5_F7_BASE mismatch: {F5_1 * F7_1}")
    check(F57_j == F57_JOINT_BASE, f"F57_JOINT_BASE mismatch: {F57_j}")
    check(F57_RATIO == F(5644, 5819), f"F57_RATIO mismatch: {F57_RATIO}")

    f5_1 = 1 - D_PRIOR + D_PRIOR * F(5, 4)
    f7_1 = 1 - D_PRIOR + D_PRIOR * F(7, 6)
    f57_j = 1 - D_PRIOR + D_PRIOR * F(5, 4) * F(7, 6)
    check(f5_1 * f7_1 == F57_1D_SEP, f"1D sep mismatch: {f5_1 * f7_1}")
    check(f57_j == F57_1D_JOINT, f"1D joint mismatch: {f57_j}")

    # Verify exact Case 1 & Case 2 D2+ kernel identities on v5,v5',v7,v7' in [0..3]
    def W_joint(m5, m7):
        return F(1) if (m5 == 0 and m7 == 0) else D_PRIOR

    def h_unw(r, a):
        if a == 0:
            return F(1)
        if a == 1:
            return F(r - 1)
        return F(r ** a - r ** (a - 1))

    for v5p in range(4):
        for v7p in range(4):
            lhs = W_joint(v5p, v7p) * F(1, (5 ** v5p) * (7 ** v7p))
            rhs = W_joint(v5p, v7p) * F(1, 5 ** v5p) * F(1, 7 ** v7p)
            check(lhs == rhs, f"Case 1 identity fail at ({v5p},{v7p})")

    for v5 in range(4):
        for v7 in range(4):
            if v5 == 0 and v7 == 0:
                continue
            for v5p in range(4):
                for v7p in range(4):
                    m5 = v5 if v5 >= v5p else v5p
                    m7 = v7 if v7 >= v7p else v7p
                    lhs = W_joint(m5, m7) * F(1, (5 ** m5) * (7 ** m7))
                    conv = F(0)
                    for a in range(min(v5, v5p) + 1):
                        for b in range(min(v7, v7p) + 1):
                            conv += h_unw(5, a) * h_unw(7, b)
                    rhs = D_PRIOR * F(1, (5 ** v5) * (7 ** v7)) * F(1, (5 ** v5p) * (7 ** v7p)) * conv
                    check(lhs == rhs, f"Case 2 identity fail at ({v5},{v7},{v5p},{v7p})")

    return {
        "F5_base": str(F5_BASE),
        "F7_base": str(F7_BASE),
        "F5_F7_base": str(F5_F7_BASE),
        "F57_joint_base": str(F57_JOINT_BASE),
        "F57_ratio": str(F57_RATIO),
        "f57_1d_sep": str(F57_1D_SEP),
        "f57_1d_joint": str(F57_1D_JOINT),
        "d2_case1_verified_grid": 16,
        "d2_case2_verified_grid": 240,
    }


def verify_and_build_lambda(rho_path):
    """Load rho_table.json, verify all 15 base mixed differences lambda(s,t) >= 0 and 45 telescoping cases."""
    with open(rho_path) as fh:
        data = json.load(fh)
    rho = {(x["A"], x["B"]): F(x["rho_exact"]) for x in data["buckets"].values()}
    check(set(rho.keys()) == set(product(range(5), range(3))), "rho grid incomplete")

    def f_base(a, b):
        return rho[(min(a, 4), min(b, 2))] / (F(2) ** a) / (F(3) ** b)

    def lam_fn(s, t):
        return f_base(s, t) - f_base(s + 1, t) - f_base(s, t + 1) + f_base(s + 1, t + 1)

    for s in range(5):
        for t in range(3):
            check(lam_fn(s, t) >= 0, f"Negative mixed difference at ({s},{t})")

    n_cases = 0
    for A, B_exp in product(range(9), range(5)):
        acc = F(0)
        for a in range(A, max(A, 4) + 1):
            for b in range(B_exp, max(B_exp, 2) + 1):
                acc += lam_fn(a, b) * (2 if a >= 4 else 1) * (F(3, 2) if b >= 2 else 1)
        check(acc == f_base(A, B_exp), f"Telescoping mismatch at ({A},{B_exp})")
        n_cases += 1

    for s in range(S_MAX + 1):
        for t in range(T_MAX + 1):
            check(lam_fn(s, t) >= 0, f"Negative extended mixed difference at ({s},{t})")

    return rho, lam_fn, n_cases


def scarf_rational(mu_hi, m2_hi, delta):
    """Exact rational nonnegative Scarf bound (zero square roots)."""
    check(0 < delta < 1 and mu_hi >= 0 and m2_hi >= 0, "invalid scarf_rational arguments")
    if mu_hi == 0 or m2_hi == 0:
        return F(0), "ZERO", F(0)
    mu_star = m2_hi / (2 * delta)
    if mu_hi <= mu_star:
        v = mu_hi - (delta * mu_hi * mu_hi) / m2_hi
        mode = "SCARF_RATIONAL_ACTIVE"
    else:
        v = m2_hi / (4 * delta)
        mode = "BBMST_CLAMP_MU_GE_STAR"
    return v / (1 - delta), mode, mu_star


def build_local_2d_table_with_D(psi, r, D_val):
    """Exact ball lookup table for local_F_2d(r, x, y, D_val)."""
    M = len(psi)
    rmod = r % M
    u_list = sorted({psi[c][rmod] for c in range(M)})
    idx = [u_list.index(psi[c][rmod]) for c in range(M)]
    n = len(u_list)
    tab = [[None] * n for _ in range(n)]
    for i, x in enumerate(u_list):
        for j in range(i, n):
            y = u_list[j]
            val = w17.local_F_2d_ball(r, x, y, D_val)
            tab[i][j] = val
            tab[j][i] = val
    return idx, tab


def m1_wheel_exact_modelb(q, M, rho_map=None):
    """Exact directed-ceiling scaled integer (S = 10^24) upper bound on Model B M_1^(M)(q)."""
    prior_ps_ge11 = [r for r in h16.primes_upto(q - 1) if r >= 11]

    def loc_1d_raw(r, D, vmin):
        raw = {}
        if vmin == 0:
            raw[1] = F(1)
            for n, w in h16.progressions(r, M, 1):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        else:
            for n, w in h16.progressions(r, M, vmin):
                k = pow(r, n, M)
                raw[k] = raw.get(k, F(0)) + D * w
        return raw

    def loc_1d_S(r, D, vmin):
        return {k: ceil_S_frac(v) for k, v in loc_1d_raw(r, D, vmin).items()}

    def loc_1d_joint57_S(D):
        raw5 = loc_1d_raw(5, F(1), 0)
        raw7 = loc_1d_raw(7, F(1), 0)
        prod57 = {}
        for u, w in raw5.items():
            for s, z in raw7.items():
                k = (u * s) % M
                prod57[k] = prod57.get(k, F(0)) + w * z
        out = {}
        for k, v in prod57.items():
            val = (1 - D) + D * v if k == 1 else D * v
            out[k] = ceil_S_frac(val)
        return out

    def conv_S(a, b):
        o = {}
        for u, w in a.items():
            for s, z in b.items():
                k = (u * s) % M
                o[k] = o.get(k, 0) + w * z
        return {k: cdiv(w, S) for k, w in o.items()}

    def base_1d_S(i):
        a_cap = 3 if rho_map is None else 4
        b_cap = 1 if rho_map is None else 2
        l2, l3 = {}, {}
        for n, w in h16.progressions(2, M, 0):
            k = (pow(2, n, M), min(n, a_cap))
            l2[k] = l2.get(k, F(0)) + w
        for n, w in h16.progressions(3, M, 0):
            k = (pow(3, n, M), min(n, b_cap))
            l3[k] = l3.get(k, F(0)) + w
        o = {}
        for (u, a), w in l2.items():
            for (s, c), z in l3.items():
                if h16.allowed(i, min(a, 3), min(c, 1)):
                    k = (u * s) % M
                    wt = w * z if rho_map is None else w * z * rho_map[(a, c)]
                    o[k] = o.get(k, F(0)) + wt
        return {k: ceil_S_frac(v) for k, v in o.items()}

    tab = loc_1d_joint57_S(D_PRIOR)
    for r in prior_ps_ge11:
        tab = conv_S(tab, loc_1d_S(r, D_PRIOR, 0))
    tab = conv_S(tab, loc_1d_S(q, F(1), 1))
    tot_S = 0
    for i in (1, 2):
        pi = conv_S(base_1d_S(i), tab)
        tot_S += sum(w for x, w in pi.items() if gcd(i * x + 1, M) == 1)
    return F(tot_S, S)


def odd_divisor_weights_modelb(fac_odd, d_max, is_case2):
    """Exact odd-coordinate gcd-convolution weights for Model B.

    Case 1 (is_case2=False): gcd(e_1, 35) = 1, so only r >= 11 appear with inv_D = 17/20.
    Case 2 (is_case2=True):  gcd(e_1, 35) > 1, so r in {5, 7} use inv_D = 1 and r >= 11 use inv_D = 17/20.
    """
    items = [(r, v) for r, v in fac_odd if r >= 5]
    out = [(1, F(1))]
    inv_D_ge11 = F(1) / D_PRIOR  # 17/20
    for r, v_max in items:
        inv_D_r = F(1) if (is_case2 and r in (5, 7)) else inv_D_ge11
        opts = []
        p_pow = 1
        for v in range(1, v_max + 1):
            prev_pow = p_pow
            p_pow *= r
            if p_pow > d_max:
                break
            if v == 1:
                hv = inv_D_r * r - 1
            else:
                hv = inv_D_r * (p_pow - prev_pow)
            check(hv > 0, f"Nonpositive h_odd at {r}^{v} (case2={is_case2}): {hv}")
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
    """Precompute exact ball 1D DFT vectors B_{a<=s, b<=t}[c] via 2D prefix sums."""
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
    """Exact projective direction (g0, g1, r^v) in P^1(Z/r^v Z)."""
    mod = r ** v
    step = e // mod
    a = pow(2, step, p)
    b = pow(3, step, p)
    if pow(a, mod // r, p) != 1:
        lam = discrete_log_prime_power(a, b, r, v, p)
        return (1, lam, mod)
    mu = discrete_log_prime_power(b, a, r, v, p)
    return (mu, 1, mod)


def dir_collision_factor(g1, g2, r):
    """Exact rational ratio r^{-t} * gcd(det(g1, g2), r^t)."""
    a1, b1, m1 = g1
    a2, b2, m2 = g2
    mt = m1 if m1 <= m2 else m2
    det = (a1 * b2 - a2 * b1) % mt
    g = gcd(det, mt)
    return F(g, mt)


def compute_head_modelb_and_survivors(q, M, cutoff, d_max, ps_set, rho_map):
    """Compute exact Model B Case 1/Case 2 Delta(a,b,d_odd), h_odd, ded_1d, C1/C2 cross maps, and survivors."""
    delta_c1 = defaultdict(F)
    delta_c2 = defaultdict(F)
    h_c1 = {1: F(1)}
    h_c2 = {1: F(1)}
    d_c1 = set()
    d_c2 = set()
    bad_c1_by_um = defaultdict(lambda: defaultdict(F))
    bad_c2_by_um = defaultdict(lambda: defaultdict(F))
    survivors = []
    ded_1d = F(0)
    ded_1d_rho = F(0)
    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_bad_c1 = 0
    n_bad_c2 = 0
    tail_d_odd_orders = 0

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        v5, v7 = v.get(5, 0), v.get(7, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        has_57 = (v5 > 0) or (v7 > 0)
        odd_w_ge11 = F(1)
        mask_ge11 = 0
        for r, _ in fac:
            if r >= 11:
                odd_w_ge11 *= D_PRIOR
                mask_ge11 |= (1 << r)
        odd_w = D_PRIOR * odd_w_ge11 if has_57 else odd_w_ge11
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
        u_odd = e // ((1 << a) * (3 ** b))
        vq = 0
        tmp = u_odd
        while tmp % q == 0:
            tmp //= q
            vq += 1
        q_pow = q ** vq
        u_ge11_no_q = u_odd // ((5 ** v5) * (7 ** v7) * q_pow)
        if has_57:
            n_bad_c2 += k_bad
            bad_c2_by_um[(u_ge11_no_q, mask_ge11)][(a, b)] += F(k_bad, (5 ** v5) * (7 ** v7) * q_pow)
        else:
            n_bad_c1 += k_bad
            bad_c1_by_um[(u_ge11_no_q, mask_ge11)][(a, b)] += F(k_bad, q_pow)
        w_1d = F(k_bad, e) * odd_w
        ded_1d += w_1d
        ded_1d_rho += w_1d * rho_map[(min(a, 4), min(b, 2))]
        w = F(k_bad, u_odd) * odd_w_ge11
        dlist = odd_divisor_weights_modelb(fac, d_max, is_case2=has_57)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        if has_57:
            for d_odd, hd in dlist:
                delta_c2[(a, b, d_odd)] += w
                h_c2[d_odd] = hd
                d_c2.add(d_odd)
        else:
            for d_odd, hd in dlist:
                delta_c1[(a, b, d_odd)] += w
                h_c1[d_odd] = hd
                d_c1.add(d_odd)

    return (
        delta_c1, h_c1, sorted(d_c1),
        delta_c2, h_c2, sorted(d_c2),
        bad_c1_by_um, bad_c2_by_um,
        ded_1d, ded_1d_rho, survivors,
        {
            "n_gen": n_gen,
            "n_adm": n_adm,
            "n_bad": n_bad,
            "n_bad_c1_coprime35": n_bad_c1,
            "n_bad_c2_div5or7": n_bad_c2,
            "n_surv": len(survivors),
            "tail_d_odd_orders": tail_d_odd_orders,
        },
    )


def compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map):
    """Exact certified S=10^24 UPPER bound on 2 * sum_{e1 in C1, e2 in C2} K_joint(e1, e2).

    Because corr_c1 = 2*(C1 x all) - (C1 x C1) and corr_c2 = 2*(C2 x all) - (C2 x C2),
    subtracting this exact upper bound removes the bad-bad cross overlap 2*(C1 x C2)
    with zero truncation error and zero over-subtraction.
    """
    if not bad_c1_by_um or not bad_c2_by_um:
        return 0
    # Precompute D_PRIOR^k for all possible distinct prime counts 11 <= r < 97
    d_pows = [F(1)]
    for _ in range(30):
        d_pows.append(d_pows[-1] * D_PRIOR)
    # Build exact upper bound using gcd(u1, u2) and bitmask union for D_PRIOR exponent
    # Accumulate by (a_max, b_max) using exact integer S-scaled inner sum per (u1, u2) pair
    c1_items = [(u1, m1, list(ab_map.items())) for (u1, m1), ab_map in bad_c1_by_um.items()]
    c2_items = [(u2, m2, list(ab_map.items())) for (u2, m2), ab_map in bad_c2_by_um.items()]
    # Precompute fast (a, b) -> integer ceiling weight scaled by S for exact C1 x C2 bound
    c1_ab_lists = []
    for u1, m1, lst in c1_items:
        # lst has (a1, b1) -> k_bad1 / q^vq1
        c1_ab_lists.append((u1, m1, [(a1, b1, w1.numerator, w1.denominator) for (a1, b1), w1 in lst]))
    c2_ab_lists = []
    for u2, m2, lst in c2_items:
        # lst has (a2, b2) -> k_bad2 / (5^v5 * 7^v7 * q^vq2)
        c2_ab_lists.append((u2, m2, [(a2, b2, w2.numerator, w2.denominator) for (a2, b2), w2 in lst]))

    c1_fast = []
    for u1, m1, lst in c1_ab_lists:
        s_map = defaultdict(int)
        for a1, b1, wn, wd in lst:
            s_map[(a1, b1)] += cdiv(wn * B, wd)
        c1_fast.append((u1, m1, tuple((a1, b1, w1_B) for (a1, b1), w1_B in s_map.items())))
    c2_fast = []
    for u2, m2, lst in c2_ab_lists:
        s_map = defaultdict(int)
        for a2, b2, wn, wd in lst:
            s_map[(a2, b2)] += cdiv(wn * B, wd)
        c2_fast.append((u2, m2, tuple((a2, b2, w2_B) for (a2, b2), w2_B in s_map.items())))

    # Precompute integer rho_num/den and 2^a * 3^b denominator
    rho_nd = {(ac, bc): (rho_map[(ac, bc)].numerator, rho_map[(ac, bc)].denominator) for ac in range(5) for bc in range(3)}
    pow2 = [1 << a for a in range(30)]
    pow3 = [3 ** b for b in range(20)]
    d_nd = [(dp.numerator, dp.denominator) for dp in d_pows]

    rho_cell_B = {}
    def get_rho_cell_B(A, B_exp):
        key = (A, B_exp)
        v = rho_cell_B.get(key)
        if v is None:
            ac = A if A < 4 else 4
            bc = B_exp if B_exp < 2 else 2
            rn, rd = rho_nd[(ac, bc)]
            v = cdiv(rn * S, rd * pow2[A] * pow3[B_exp])
            rho_cell_B[key] = v
        return v

    B2 = B * B
    tot_cross_S = 0
    for u1, m1, lst1 in c1_fast:
        for u2, m2, lst2 in c2_fast:
            inner_SB2 = 0
            for a1, b1, w1_B in lst1:
                for a2, b2, w2_B in lst2:
                    A = a1 if a1 >= a2 else a2
                    Be = b1 if b1 >= b2 else b2
                    inner_SB2 += w1_B * w2_B * get_rho_cell_B(A, Be)
            g = gcd(u1, u2)
            lcm_u = (u1 // g) * u2
            dn, dd = d_nd[1 + (m1 | m2).bit_count()]
            tot_cross_S += cdiv(2 * dn * inner_SB2, dd * lcm_u * B2)
    return tot_cross_S


def compute_pos_gcd_case_lo(M, tab_c_builder, d_odd_list, delta_abd, h_odd_map,
                            pref_unpacked, lam_mat, s_max, t_max, label_q):
    """Exact certified S=10^24 LOWER bound on one case of Model B D2+ subtraction."""
    by_d = defaultdict(list)
    for (a, b, d_odd), w in delta_abd.items():
        if a <= s_max and b <= t_max:
            by_d[d_odd].append((a, b, w))

    b_minus_1 = B - 1
    total_corr_lo = 0
    n_classes_used = 0
    for d_odd in d_odd_list:
        pts = by_d.get(d_odd)
        if not pts:
            continue
        delta_grid = [[F(0)] * (t_max + 1) for _ in range(s_max + 1)]
        for a, b, w in pts:
            delta_grid[a][b] += w
        for s in range(s_max + 1):
            row_s = delta_grid[s]
            row_sm1 = delta_grid[s - 1] if s > 0 else None
            for t in range(t_max + 1):
                val = row_s[t]
                if s > 0:
                    val += row_sm1[t]
                if t > 0:
                    val += row_s[t - 1]
                if s > 0 and t > 0:
                    val -= row_sm1[t - 1]
                row_s[t] = val

        tab = tab_c_builder(d_odd)
        t_re = [z[0] for z in tab]
        t_im = [z[1] for z in tab]
        t_e = [z[2] for z in tab]
        t_m = [(r if r >= 0 else -r) + (im if im >= 0 else -im) for r, im, _ in tab]

        hd = h_odd_map[d_odd]
        h_num, h_den = hd.numerator, hd.denominator
        d_acc = 0
        for s in range(s_max + 1):
            row_s = delta_grid[s]
            for t in range(t_max + 1):
                d_frac = row_s[t]
                if not d_frac:
                    continue
                d_lo = (d_frac.numerator * S) // d_frac.denominator
                b_re, b_im, b_e, b_m = pref_unpacked[(s, t)]
                re_sum = 0
                rad_sum = 0
                for r1, i1, e1, m1, r2, i2, e2, m2 in zip(b_re, b_im, b_e, b_m, t_re, t_im, t_e, t_m):
                    pr = r1 * r2 - i1 * i2
                    nr = pr // B
                    re_sum += nr
                    if e1 == 0 and e2 == 0:
                        pi = r1 * i2 + i1 * r2
                        ni = pi // B
                        if pr != nr * B or pi != ni * B:
                            rad_sum += 2
                    else:
                        rad_sum += (e1 * m2 + e2 * m1 + e1 * e2 + b_minus_1) // B + 2
                m_lo = ((re_sum - rad_sum) * S) // B
                if d_lo > m_lo:
                    raise RuntimeError(
                        f"Invalid Model B D2+ subtraction {label_q} d_odd={d_odd} ({s},{t}): d_lo={d_lo} > m_lo={m_lo}"
                    )
                lam_num, lam_den = lam_mat[(s, t)]
                d_acc += (lam_num * d_lo * (2 * m_lo - d_lo)) // (lam_den * S)
                n_classes_used += 1
        total_corr_lo += (h_num * d_acc) // h_den

    return total_corr_lo, n_classes_used


def compute_pos_gcd_modelb_lo(q, M, psi, prior_ps, d_c1, delta_c1, h_c1,
                              d_c2, delta_c2, h_c2, pref_unpacked, lam_mat, s_max, t_max):
    """Exact certified Model B D2+ lower bound combining disjoint Case 1 and Case 2."""
    odd_ge11 = [r for r in prior_ps if r >= 11]
    one_minus_D = b_from_frac(1 - D_PRIOR)

    g5_0 = [w17.local_f_1d_ball(5, 0, psi[c][5 % M], F(1)) for c in range(M)]
    g7_0 = [w17.local_f_1d_ball(7, 0, psi[c][7 % M], F(1)) for c in range(M)]
    f57_joint_1d = [b_add(one_minus_D, b_scale_frac(b_mul(g5_0[c], g7_0[c]), D_PRIOR)) for c in range(M)]

    f0_ge11_cache = {}
    full_ge11 = [BALL_ONE] * M
    for r in odd_ge11:
        rmod = r % M
        arr = [w17.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        f0_ge11_cache[r] = arr
        for c in range(M):
            full_ge11[c] = b_mul(full_ge11[c], arr[c])

    qmod = q % M
    fq = [w17.local_f_1d_q_ball(q, psi[c][qmod]) for c in range(M)]
    full_ge11_q = [b_mul(full_ge11[c], fq[c]) for c in range(M)]

    rest_ge11_cache = {(): full_ge11_q}
    fv_ge11_cache = {}
    fv_57_unw_cache = {(5, 0): g5_0, (7, 0): g7_0}

    def get_ge11_part(odd_items_ge11):
        if not odd_items_ge11:
            return full_ge11_q
        odd_primes = tuple(r for r, _ in odd_items_ge11)
        if odd_primes not in rest_ge11_cache:
            excl = set(odd_primes)
            tvec = list(fq)
            for r in odd_ge11:
                if r not in excl:
                    arr = f0_ge11_cache[r]
                    for c in range(M):
                        tvec[c] = b_mul(tvec[c], arr[c])
            rest_ge11_cache[odd_primes] = tvec
        tab = list(rest_ge11_cache[odd_primes])
        for r, v in odd_items_ge11:
            key_rv = (r, v)
            if key_rv not in fv_ge11_cache:
                rmod = r % M
                fv_ge11_cache[key_rv] = [w17.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
            arr = fv_ge11_cache[key_rv]
            for c in range(M):
                tab[c] = b_mul(tab[c], arr[c])
        return tab

    def tab_case1(d_odd):
        fac = dict(h16.factors(d_odd)) if d_odd > 1 else {}
        ge11_items = tuple(sorted((r, v) for r, v in fac.items() if r >= 11))
        base = get_ge11_part(ge11_items)
        return [b_mul(base[c], f57_joint_1d[c]) for c in range(M)]

    def tab_case2(d_odd):
        fac = dict(h16.factors(d_odd)) if d_odd > 1 else {}
        v5 = fac.get(5, 0)
        v7 = fac.get(7, 0)
        ge11_items = tuple(sorted((r, v) for r, v in fac.items() if r >= 11))
        base = get_ge11_part(ge11_items)
        if (5, v5) not in fv_57_unw_cache:
            fv_57_unw_cache[(5, v5)] = [w17.local_f_1d_ball(5, v5, psi[c][5 % M], F(1)) for c in range(M)]
        if (7, v7) not in fv_57_unw_cache:
            fv_57_unw_cache[(7, v7)] = [w17.local_f_1d_ball(7, v7, psi[c][7 % M], F(1)) for c in range(M)]
        a5 = fv_57_unw_cache[(5, v5)]
        a7 = fv_57_unw_cache[(7, v7)]
        return [b_mul(base[c], b_mul(a5[c], a7[c])) for c in range(M)]

    corr_c1, n_cls_c1 = compute_pos_gcd_case_lo(
        M, tab_case1, d_c1, delta_c1, h_c1, pref_unpacked, lam_mat, s_max, t_max, f"q={q}:C1"
    )
    corr_c2_raw, n_cls_c2 = compute_pos_gcd_case_lo(
        M, tab_case2, d_c2, delta_c2, h_c2, pref_unpacked, lam_mat, s_max, t_max, f"q={q}:C2"
    )
    corr_c2 = (corr_c2_raw * D_PRIOR.numerator) // D_PRIOR.denominator
    return corr_c1 + corr_c2, corr_c1, corr_c2, n_cls_c1, n_cls_c2


def compute_affine_and_dir_kk_modelb_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 Model B surviving-head savings with CRT affine + D4+ direction collisions."""
    if not survivors:
        return {
            "gen_lo_S": 0,
            "aff_save_lo_S": 0,
            "comb_all_save_lo_S": 0,
            "n_pairs_aff_imp": 0,
            "n_pairs_dir_all_imp": 0,
        }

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
        dirs = {r: get_direction_at_prime_power(p, e, r, vr) for r, vr in odd_dict.items()}
        items.append((g2, g3, a, b, odd_dict, vq, dirs))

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

    q_inv_lo = {v: S // (q ** v) for v in range(1, 30)}
    q_inv_hi = {v: cdiv(S, q ** v) for v in range(1, 30)}

    def w_odd_bounds_modelb(od1, vq1, od2, vq2, mult):
        if not od1 and not od2:
            return mult * q_inv_lo[vq1 + vq2], mult * q_inv_hi[vq1 + vq2]
        num_d = mult
        den_d = q ** (vq1 + vq2)
        if (5 in od1) or (7 in od1) or (5 in od2) or (7 in od2):
            num_d *= 20
            den_d *= 17
        for r, vx in od1.items():
            vy = od2.get(r, 0)
            mx = vx if vx >= vy else vy
            if r != 5 and r != 7:
                num_d *= 20
                den_d *= 17
            den_d *= (r ** mx)
        for r, vy in od2.items():
            if r not in od1:
                if r != 5 and r != 7:
                    num_d *= 20
                    den_d *= 17
                den_d *= (r ** vy)
        ns = num_d * S
        return ns // den_d, cdiv(ns, den_d)

    def pair_dir_ratio_all(dirs1, dirs2):
        if not dirs1 or not dirs2:
            return F(1)
        rat = F(1)
        for r, g1 in dirs1.items():
            g2 = dirs2.get(r)
            if g2 is not None:
                rat *= dir_collision_factor(g1, g2, r)
        return rat

    d0_num, d0_den = D0.numerator, D0.denominator
    tot_gen_lo = 0
    tot_aff_save_lo = 0
    tot_comb_all_lo = 0
    n_aff_imp = 0
    n_dir_all_imp = 0

    def process_pair(it1, it2, mult, an, ad, num_n):
        nonlocal tot_gen_lo, tot_aff_save_lo, tot_comb_all_lo, n_aff_imp, n_dir_all_imp
        _, _, a1, b1, od1, vq1, d1 = it1
        _, _, a2, b2, od2, vq2, d2 = it2
        A = a1 if a1 >= a2 else a2
        B_exp = b1 if b1 >= b2 else b2
        rho_g = rho_map[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
        w_lo, w_hi = w_odd_bounds_modelb(od1, vq1, od2, vq2, mult)
        den23 = (1 << A) * (3 ** B_exp)

        gen_lo = (w_lo * rho_g.numerator) // (rho_g.denominator * den23)
        gen_hi = cdiv(w_hi * rho_g.numerator, rho_g.denominator * den23)
        tail_den = (1 << (A - 4 if A > 4 else 0)) * (3 ** (B_exp - 2 if B_exp > 2 else 0))
        aff_den = ad * 256 * 81 * tail_den
        aff_hi = cdiv(w_hi * an * num_n, aff_den)
        rat_all = pair_dir_ratio_all(d1, d2)

        tot_gen_lo += gen_lo
        aff_used_hi = aff_hi if aff_hi < gen_lo else gen_hi
        if aff_hi < gen_lo:
            tot_aff_save_lo += (gen_lo - aff_hi)
            n_aff_imp += mult

        if rat_all < 1:
            n_dir_all_imp += mult
            c_all_hi = cdiv(aff_used_hi * rat_all.numerator, rat_all.denominator)
        else:
            c_all_hi = aff_hi if aff_hi < gen_lo else gen_hi

        if c_all_hi < gen_lo:
            tot_comb_all_lo += (gen_lo - c_all_hi)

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
                for ii in range(n1):
                    it1 = lst1[ii]
                    for jj in range(ii, n1):
                        process_pair(it1, lst1[jj], 1 if ii == jj else 2, an, ad, num_n)
            else:
                for it1 in lst1:
                    for it2 in lst2:
                        process_pair(it1, it2, 2, an, ad, num_n)

    return {
        "gen_lo_S": tot_gen_lo,
        "aff_save_lo_S": tot_aff_save_lo,
        "comb_all_save_lo_S": tot_comb_all_lo,
        "n_pairs_aff_imp": n_aff_imp,
        "n_pairs_dir_all_imp": n_dir_all_imp,
    }


def main():
    t_start = perf_counter()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_json = os.path.join(out_dir, "w21a02_modelb_heavy16_results.json")

    print("=" * 116)
    print("WAVE 21A-02 (GOAL 1): MODEL B DFT HEAVY-16 [29, 97] AT DELTA=0.15 (M=385, PURE-INTEGER-BALL)")
    print(f"Schedule: delta={DELTA}, D_PRIOR={D_PRIOR}, D_{{5,7}}={D_PRIOR}, CHARGE_DEN={CHARGE_DEN}, D0={D0}, MAX_RHO={MAX_RHO}")
    print(f"Model B: F_{{5,7}}^joint(20/17)={F57_JOINT_BASE} vs F_5*F_7={F5_F7_BASE} (ratio {F57_RATIO})")
    print("Guarantees: 0 bare asserts | 0 floats in certified bounds | B=10^40 | S=10^24 | Unif track")
    print("=" * 116)

    alg = verify_modelb_algebra()
    print(f"[ModelB Algebra] Exact F57_joint={alg['F57_joint_base']}, ratio={alg['F57_ratio']}, D2+ C1/C2 identities PASS.")

    rho_map, lam_fn, n_tele = verify_and_build_lambda(RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }
    print(f"[Lambda] Verified 15/15 base + {(S_MAX+1)*(T_MAX+1)} extended lambda >= 0; {n_tele}/45 telescoping PASS.")

    with open(W20_HEAVY_JSON) as fh:
        w20_j = json.load(fh)
    w20_by_q = {row["q"]: row for row in w20_j["rows"]}
    check(sorted(w20_by_q.keys()) == Q16, "W20A-02 Heavy-16 prime list mismatch")

    t_sieve = perf_counter()
    ps_set = set(h16.primes_upto(2 * CUTOFF + 1))
    sieve_ms = int((perf_counter() - t_sieve) * 1000)
    print(f"[Sieve] Primes up to {2 * CUTOFF + 1} in {sieve_ms} ms ({len(ps_set)} primes)")

    t_dft = perf_counter()
    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    idx2, idx3, t2, t3 = w17.precompute_23_blocks(psi)
    _, B_rho = w17.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M_WHEEL)
    pref_vecs = build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    pref_unpacked = {
        key: (
            [z[0] for z in vec],
            [z[1] for z in vec],
            [z[2] for z in vec],
            [(r if r >= 0 else -r) + (im if im >= 0 else -im) for r, im, _ in vec],
        )
        for key, vec in pref_vecs.items()
    }

    # Build exact Model B joint {5, 7} 2D DFT matrix using pure-integer balls
    g5_idx, g5_tab = build_local_2d_table_with_D(psi, 5, F(1))
    g7_idx, g7_tab = build_local_2d_table_with_D(psi, 7, F(1))
    one_minus_D = b_from_frac(1 - D_PRIOR)
    prod_2d = [[None] * M_WHEEL for _ in range(M_WHEEL)]
    for i in range(M_WHEEL):
        i5, i7 = g5_idx[i], g7_idx[i]
        row = prod_2d[i]
        t5 = g5_tab[i5]
        t7 = g7_tab[i7]
        for j in range(M_WHEEL):
            g57 = b_mul(t5[g5_idx[j]], t7[g7_idx[j]])
            row[j] = b_add(one_minus_D, b_scale_frac(g57, D_PRIOR))

    # Ball soundness check at trivial character (i=0, j=0): must enclose F57_JOINT_BASE = 166/51
    triv = prod_2d[0][0]
    f57_scaled = (F57_JOINT_BASE.numerator * B) // F57_JOINT_BASE.denominator
    check(triv[0] - triv[2] <= f57_scaled <= triv[0] + triv[2] + 1, "Ball at (0,0) does not enclose 166/51")

    # Multiply remaining odd primes 11 <= r < 29 with D_PRIOR
    all_ps = h16.primes_upto(max(Q16))
    for r in [r for r in all_ps if 11 <= r < min(Q16)]:
        ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
        for i in range(M_WHEEL):
            ri = ridx[i]
            row = prod_2d[i]
            trow = rtab[ri]
            for j in range(M_WHEEL):
                row[j] = b_mul(row[j], trow[ridx[j]])
    last_q = min(Q16)

    dft_setup_ms = int((perf_counter() - t_dft) * 1000)
    print(f"[DFT] Built exact Model B B=10^40 basis + joint(5,7) 2D table + B_rho in {dft_setup_ms} ms\n")

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    c_num, c_den = CHARGE_DEN.numerator, CHARGE_DEN.denominator

    def q_to_stg_hi(q_S):
        return cdiv(q_S * c_den, c_num)

    hdr = (
        f"{'q':>3s} | {'W20_Unif':>9s} | {'ModB_BBM':>9s} | {'ModB_Unif':>9s} | "
        f"{'Delta_S':>11s} | {'vs_W20':>8s} | {'mu_unif':>9s} | {'mu*':>9s} | {'Mode_Unif':<22s} | {'ms':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))

    rows_out = []
    tot_w20_unif_S = 0
    tot_mb_bbmst_S = 0
    tot_mb_unif_S = 0
    tot_mb_qw_S = 0
    tot_surv = 0
    max_dft_rad_B = 0
    active_unif = 0
    clamped_unif = 0

    for q in Q16:
        t0 = perf_counter()
        w20_row = w20_by_q[q]

        for r in all_ps:
            if last_q <= r < q:
                ridx, rtab = w17.build_local_2d_table(psi, r, is_q=False)
                for i in range(M_WHEEL):
                    ri = ridx[i]
                    row = prod_2d[i]
                    trow = rtab[ri]
                    for j in range(M_WHEEL):
                        row[j] = b_mul(row[j], trow[ridx[j]])
        last_q = q

        qidx, qtab = w17.build_local_2d_table(psi, q, is_q=True)
        re_r = 0
        rad_r = 0
        for i in range(M_WHEEL):
            qi = qidx[i]
            prow = prod_2d[i]
            qtrow = qtab[qi]
            brrow = B_rho[i]
            for j in range(M_WHEEL):
                m_ij = b_mul(prow[j], qtrow[qidx[j]])
                tr = b_mul(brrow[j], m_ij)
                re_r += tr[0]
                rad_r += tr[2]
        qw_rho_hi = cdiv((re_r + rad_r) * S, B)
        w20_qw_hi = int(w20_row["exact_ball_qw_rho_hi_S"])
        check(qw_rho_hi <= w20_qw_hi, f"q={q}: Model B qw_rho_hi ({qw_rho_hi}) > W20 ({w20_qw_hi})")
        if rad_r > max_dft_rad_B:
            max_dft_rad_B = rad_r

        prior_ps = [r for r in all_ps if r < q]
        (
            delta_c1, h_c1, d_c1,
            delta_c2, h_c2, d_c2,
            bad_c1_by_um, bad_c2_by_um,
            ded_1d, ded_1d_rho, survivors, stats,
        ) = compute_head_modelb_and_survivors(q, M_WHEEL, CUTOFF, DMAX, ps_set, rho_map)
        check(stats["n_surv"] == int(w20_row["stats"]["n_surv"]), f"q={q}: n_surv mismatch vs W20A-02")

        corr_pg_raw_lo, corr_c1_lo, corr_c2_lo, n_cls_c1, n_cls_c2 = compute_pos_gcd_modelb_lo(
            q, M_WHEEL, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
            pref_unpacked, lam_mat, S_MAX, T_MAX
        )
        cross_c1c2_hi_S = compute_cross_c1c2_hi_S(bad_c1_by_um, bad_c2_by_um, rho_map)
        corr_pg_lo = corr_pg_raw_lo - cross_c1c2_hi_S
        check(corr_pg_lo >= 0, f"q={q}: corr_pg_lo < 0 after cross subtraction")
        q_pg_hi = qw_rho_hi - corr_pg_lo
        check(q_pg_hi >= 0, f"q={q}: q_pg_hi < 0")

        kk = compute_affine_and_dir_kk_modelb_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
        q_d2p_d4all_hi = q_pg_hi - kk["comb_all_save_lo_S"]
        check(q_d2p_d4all_hi >= 0, f"q={q}: invalid M2 upper bound")

        stg_w20_unif_S = int(w20_row["stg_w20_scf_unif_ceil_S"])
        stg_mb_bbmst_S = q_to_stg_hi(q_d2p_d4all_hi)

        # Uniform Unif track mu_hi (zero new assumption)
        m1_w385 = m1_wheel_exact_modelb(q, M_WHEEL, rho_map=None)
        m1_net = m1_w385 - ded_1d
        check(m1_net >= 0, f"q={q}: negative m1_net")
        mu_unif_hi = MAX_RHO * m1_net

        m2_fr = F(q_d2p_d4all_hi, S)
        sc_unif_fr, mode_unif, mu_star_fr = scarf_rational(mu_unif_hi, m2_fr, DELTA)
        stg_mb_unif_S = ceil_S_frac(sc_unif_fr)
        check(stg_mb_unif_S <= stg_mb_bbmst_S, f"q={q}: scf_unif > bbmst")

        if mode_unif == "SCARF_RATIONAL_ACTIVE":
            active_unif += 1
        else:
            clamped_unif += 1

        dt_ms = int((perf_counter() - t0) * 1000)
        diff_S = stg_mb_unif_S - stg_w20_unif_S

        tot_w20_unif_S += stg_w20_unif_S
        tot_mb_bbmst_S += stg_mb_bbmst_S
        tot_mb_unif_S += stg_mb_unif_S
        tot_mb_qw_S += qw_rho_hi
        tot_surv += stats["n_surv"]

        print(
            f"{q:3d} | {fmt_dec_S(stg_w20_unif_S):>9s} | {fmt_dec_S(stg_mb_bbmst_S):>9s} | "
            f"{fmt_dec_S(stg_mb_unif_S):>9s} | {fmt_dec_S(diff_S):>11s} | "
            f"{fmt_pct_num(diff_S, stg_w20_unif_S, 2):>8s} | "
            f"{fmt_dec_S(ceil_S_frac(mu_unif_hi)):>9s} | {fmt_dec_S(floor_S_frac(mu_star_fr)):>9s} | "
            f"{mode_unif:<22s} | {dt_ms:6d}",
            flush=True,
        )

        rows_out.append({
            "q": q,
            "w20_exact_ball_qw_rho_hi_S": str(w20_qw_hi),
            "modelb_exact_ball_qw_rho_hi_S": str(qw_rho_hi),
            "modelb_dft_rad_rho_B": str(rad_r),
            "modelb_qw_vs_w20_pct": fmt_pct_num(qw_rho_hi - w20_qw_hi, w20_qw_hi, 4),
            "corr_pos_gcd_modelb_lo_S": str(corr_pg_lo),
            "corr_pos_gcd_c1_lo_S": str(corr_c1_lo),
            "corr_pos_gcd_c2_lo_S": str(corr_c2_lo),
            "cross_c1c2_hi_S": str(cross_c1c2_hi_S),
            "q_pos_gcd_noaff_hi_S": str(q_pg_hi),
            "gen_head_lo_S": str(kk["gen_lo_S"]),
            "aff_save_lo_S": str(kk["aff_save_lo_S"]),
            "comb_all_save_lo_S": str(kk["comb_all_save_lo_S"]),
            "q_d2p_d4all_hi_S": str(q_d2p_d4all_hi),
            "stg_w20_scf_unif_ceil_S": str(stg_w20_unif_S),
            "stg_modelb_bbmst_hi_S": str(stg_mb_bbmst_S),
            "stg_modelb_scf_unif_ceil_S": str(stg_mb_unif_S),
            "delta_vs_w20_unif_S": str(diff_S),
            "delta_vs_w20_unif_pct": fmt_pct_num(diff_S, stg_w20_unif_S, 4),
            "m1_modelb_w385_ceil_S": str(ceil_S_frac(m1_w385)),
            "ded_1d_modelb_floor_S": str(floor_S_frac(ded_1d)),
            "mu_unif_modelb_hi_ceil_S": str(ceil_S_frac(mu_unif_hi)),
            "mu_star_modelb_floor_S": str(floor_S_frac(mu_star_fr)),
            "mode_unif": mode_unif,
            "n_d_odd_c1": len(d_c1),
            "n_d_odd_c2": len(d_c2),
            "n_std_classes_c1": n_cls_c1,
            "n_std_classes_c2": n_cls_c2,
            "stats": stats,
            "runtime_ms": dt_ms,
        })

    print("-" * len(hdr))
    tot_diff_S = tot_mb_unif_S - tot_w20_unif_S
    print(
        f"TOT | {fmt_dec_S(tot_w20_unif_S):>9s} | {fmt_dec_S(tot_mb_bbmst_S):>9s} | "
        f"{fmt_dec_S(tot_mb_unif_S):>9s} | {fmt_dec_S(tot_diff_S):>11s} | "
        f"{fmt_pct_num(tot_diff_S, tot_w20_unif_S, 2):>8s} | "
        f"{'':>9s} | {'':>9s} | {'':<22s} | {'':>6s}"
    )

    total_ms = int((perf_counter() - t_start) * 1000)
    naive_scaled_S = cdiv(tot_w20_unif_S * F57_RATIO.numerator, F57_RATIO.denominator)

    print("\n=== SUMMARY TOTALS (EXACT S = 10^24 CEILING INTEGERS) ===")
    print(f"  W20A-02 Unif (baseline)     : {fmt_dec_S(tot_w20_unif_S)}  (exact_S={tot_w20_unif_S})")
    print(f"  Naive W20 * 5644/5819       : {fmt_dec_S(naive_scaled_S)}  (exact_S={naive_scaled_S})  [NOT a certified bound]")
    print(f"  Wave 21A-02 Model B BBMST   : {fmt_dec_S(tot_mb_bbmst_S)}  (exact_S={tot_mb_bbmst_S})  vs W20: {fmt_pct_num(tot_mb_bbmst_S - tot_w20_unif_S, tot_w20_unif_S, 4)}")
    print(f"  Wave 21A-02 Model B Unif    : {fmt_dec_S(tot_mb_unif_S)}  (exact_S={tot_mb_unif_S})  vs W20: {fmt_pct_num(tot_diff_S, tot_w20_unif_S, 4)}")
    print(f"  Model B Unif - W20 Unif     : {fmt_dec_S(tot_diff_S)}  (exact_S={tot_diff_S})")
    print(f"  Model B Unif - Naive scaled : {fmt_dec_S(tot_mb_unif_S - naive_scaled_S)}  (exact_S={tot_mb_unif_S - naive_scaled_S})")
    print(f"  Scarf modes (Unif track)    : {active_unif} active / {clamped_unif} clamped")
    print(f"  Total survivors             : {tot_surv} | Unique H cached: {len(alpha_cache)} | Max DFT rad (B): {max_dft_rad_B}")
    print(f"  Total runtime               : {total_ms} ms")

    payload = {
        "wave": "21A-02",
        "title": "Model B DFT Heavy-16 [29, 97] at delta=0.15 (M=385, Pure-Integer-Ball, Unif Track)",
        "constants": {
            "S": str(S),
            "B": str(B),
            "DELTA": str(DELTA),
            "D_PRIOR": str(D_PRIOR),
            "D_57_JOINT": str(D_PRIOR),
            "CHARGE_DEN": str(CHARGE_DEN),
            "D0": str(D0),
            "MAX_RHO": str(MAX_RHO),
            "M_WHEEL": M_WHEEL,
            "CUTOFF": CUTOFF,
            "DMAX": DMAX,
            "S_MAX": S_MAX,
            "T_MAX": T_MAX,
            "Q16": Q16,
        },
        "soundness_verification": {
            "modelb_algebra": alg,
            "ball_00_encloses_166_51": True,
            "ball_00_re_B": str(triv[0]),
            "ball_00_rad_B": str(triv[2]),
            "lambda_telescoping_cases_passed": n_tele,
            "d2_split": "EXACT_CASE1_COPRIME35_CASE2_DIV5OR7",
            "d4_weight_rule": "SINGLE_20_17_FACTOR_FOR_5_OR_7_IN_LCM",
            "verdict": (
                "SOUND (conditional on treating {5,7} as one joint block charged at delta_{5,7}=3/20 "
                "with D_{5,7}=20/17, matching W18A-05/W19A-05 Joint(5,7)@0.15). "
                "Exact factor F_{5,7}^joint(20/17)=166/51 is exact at (1,1); full M=385 DFT uses "
                "(1-D)+D*G_5(x5,y5)*G_7(x7,y7) on all characters, plus exact Case1/Case2 D2+ split."
            ),
        },
        "totals": {
            "w20_scf_unif_hi_S": str(tot_w20_unif_S),
            "w20_scf_unif_dec": fmt_dec_S(tot_w20_unif_S, S, 6),
            "naive_w20_times_5644_5819_S": str(naive_scaled_S),
            "naive_w20_times_5644_5819_dec": fmt_dec_S(naive_scaled_S, S, 6),
            "modelb_bbmst_hi_S": str(tot_mb_bbmst_S),
            "modelb_bbmst_dec": fmt_dec_S(tot_mb_bbmst_S, S, 6),
            "modelb_scf_unif_hi_S": str(tot_mb_unif_S),
            "modelb_scf_unif_dec": fmt_dec_S(tot_mb_unif_S, S, 6),
            "delta_modelb_unif_vs_w20_S": str(tot_diff_S),
            "delta_modelb_unif_vs_w20_dec": fmt_dec_S(tot_diff_S, S, 6),
            "pct_modelb_bbmst_vs_w20_unif": fmt_pct_num(tot_mb_bbmst_S - tot_w20_unif_S, tot_w20_unif_S, 4),
            "pct_modelb_unif_vs_w20_unif": fmt_pct_num(tot_diff_S, tot_w20_unif_S, 4),
            "modelb_unif_minus_naive_S": str(tot_mb_unif_S - naive_scaled_S),
            "modelb_unif_minus_naive_dec": fmt_dec_S(tot_mb_unif_S - naive_scaled_S, S, 6),
            "active_unif": active_unif,
            "clamped_unif": clamped_unif,
            "total_surv": tot_surv,
            "unique_H_cached": len(alpha_cache),
            "max_dft_rad_B": str(max_dft_rad_B),
            "total_runtime_ms": total_ms,
        },
        "rows": rows_out,
    }
    with open(out_json, "w") as fh:
        json.dump(payload, fh, indent=2)

    py_path = os.path.abspath(__file__)
    print(f"\nSaved: {out_json}")
    for p in (py_path, out_json):
        with open(p, "rb") as fh:
            h = hashlib.sha256(fh.read()).hexdigest()
        print(f"SHA-256 {p}: {h}")


if __name__ == "__main__":
    main()
