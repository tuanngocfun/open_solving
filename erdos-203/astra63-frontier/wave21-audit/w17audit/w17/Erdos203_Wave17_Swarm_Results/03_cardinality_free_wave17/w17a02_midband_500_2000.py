#!/usr/bin/env python3
"""Wave 17A-02: Cardinality-Free Mid-Band (500, 2000] Deep Attack
(plus optional (2000, 10000] tightening).

Certifies ALL 208 primes q in (500, 2000] under M=385 with:
  - e_cut = 10,000,000 for q <= 700, 5,000,000 for q > 700
  - dmax = 500
  - Exact bucketed rho_exact(A, B) in Q_wheel(q, 385), M_d^(u), and Delta_d^(u)
  - Exact surviving-head affine-line intersection savings on (Z/144Z)^2
  - Exact integer S = 10^24 directed-rounding arithmetic (NO float64 in final bounds)
  - Provable L1 error bounds on complex128 Dirichlet DFT evaluations
  - ZERO bare assert statements.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt
from multiprocessing import Pool
from time import perf_counter
import hashlib
import json
import math
import os
import sys
import numpy as np

W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W15B03_DIR)
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

# ---------- Exact Constants (matching wave16b01_attack.py & w16a_midband.py) ----------
S = 10 ** 24
EPS_MACH = 2.220446049250313e-16

D_PRIOR_F = F(20, 17)
DELTA_F = F(3, 20)
CHARGE_DEN_F = F(51, 100)  # 4 * delta * (1 - delta)
D0_F = F(5184, 2257)
C_EFF_COUPLED_F = F(11770945995591419762, 420616723037386655)
CAP_78_F = F(4536, 2257)   # (7/8) * D0
MAX_RHO_F = F(756, 383)

RHO_EXACT_F = {
    (0, 0): F(1, 1),
    (0, 1): F(350, 269),
    (0, 2): F(5913, 4514),
    (1, 0): F(7596, 5135),
    (1, 1): F(17712, 9467),
    (1, 2): F(17712, 9467),
    (2, 0): F(7704, 4759),
    (2, 1): F(756, 383),
    (2, 2): F(756, 383),
    (3, 0): F(7704, 4747),
    (3, 1): F(756, 383),
    (3, 2): F(756, 383),
    (4, 0): F(7704, 4747),
    (4, 1): F(756, 383),
    (4, 2): F(756, 383),
}

# Verify monotonicity of RHO_EXACT_F without bare asserts
for _a in range(4):
    for _b in range(3):
        if RHO_EXACT_F[(_a, _b)] > RHO_EXACT_F[(_a + 1, _b)]:
            raise ValueError(f"RHO_EXACT_F not monotone in A at ({_a}, {_b})")
for _a in range(5):
    for _b in range(2):
        if RHO_EXACT_F[(_a, _b)] > RHO_EXACT_F[(_a, _b + 1)]:
            raise ValueError(f"RHO_EXACT_F not monotone in B at ({_a}, {_b})")


def cdiv(a, b):
    if b <= 0:
        raise ValueError(f"cdiv requires positive denominator, got {b}")
    return (a + b - 1) // b


def fdiv(a, b):
    if b <= 0:
        raise ValueError(f"fdiv requires positive denominator, got {b}")
    return a // b


def frac_floor_S(fr):
    return fdiv(fr.numerator * S, fr.denominator)


def frac_ceil_S(fr):
    return cdiv(fr.numerator * S, fr.denominator)


def float_ceil_S(val):
    """Exact integer ceiling of a finite float scaled by S = 10^24."""
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float in float_ceil_S: {val}")
    if val <= 0.0:
        return 0
    fr = F(val)
    return cdiv(fr.numerator * S, fr.denominator)


def float_floor_S(val):
    """Exact integer floor of a finite float scaled by S = 10^24."""
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float in float_floor_S: {val}")
    if val <= 0.0:
        return 0
    fr = F(val)
    return fdiv(fr.numerator * S, fr.denominator)


RHO_EXACT_LO_S = {k: frac_floor_S(v) for k, v in RHO_EXACT_F.items()}
RHO_EXACT_HI_S = {k: frac_ceil_S(v) for k, v in RHO_EXACT_F.items()}
RHO_EXACT_FLT = {k: float(v) for k, v in RHO_EXACT_F.items()}
D_PRIOR_FLT = float(D_PRIOR_F)

# Precompute (20/17)^k rounded down/up to S
ODD_W_LO_S = [frac_floor_S(D_PRIOR_F ** k) for k in range(16)]
ODD_W_HI_S = [frac_ceil_S(D_PRIOR_F ** k) for k in range(16)]


def get_odd_w_lo_S(k):
    if k < len(ODD_W_LO_S):
        return ODD_W_LO_S[k]
    return frac_floor_S(D_PRIOR_F ** k)


# Baseline comparison constants (from prompt & wave16b01_results.json / README_WAVE16.md)
W16A_101_500_BEFORE = 1.213945
W16B01_101_500_FINAL = 0.8775331442659362
W16A_500_2000_BEFORE = 0.555384
W16A_2000_10000_BEFORE = 0.278360
W16A_10000_17483_BEFORE = 0.042417
W16A_MID_BEFORE_W16B01 = 2.090106
W16A_MID_AFTER_W16B01 = 1.7536941442659362
W16A_SUF = 0.099989

# ---------- Compact bytearray primality sieve ----------
def build_is_prime_bytearray(limit):
    b = bytearray(b"\x01") * (limit + 1)
    if limit >= 0:
        b[0] = 0
    if limit >= 1:
        b[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if b[p]:
            b[p * p::p] = bytes((limit - p * p) // p + 1)
    return b


# ---------- DFT Basis for M = 385 ----------
def prime_factors_sqfree(M):
    ps = []
    d = 2
    n = M
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            n //= d
            if n % d == 0:
                raise ValueError(f"M={M} is not squarefree")
        d += 1
    if n > 1:
        ps.append(n)
    return ps


def primitive_root(p):
    phi = p - 1
    facs = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in facs):
            return g
    raise RuntimeError(f"No primitive root for {p}")


def build_prime_basis(ell):
    vals = np.zeros((ell, ell), dtype=np.complex128)
    vals[0, :] = 1.0
    g = primitive_root(ell)
    dlog = [0] * ell
    x = 1
    for j in range(ell - 1):
        dlog[x] = j
        x = (x * g) % ell
    phi = ell - 1
    for k in range(phi):
        idx = k + 1
        for u in range(1, ell):
            ang = 2.0 * math.pi * (k * dlog[u]) / phi
            vals[idx, u] = complex(math.cos(ang), math.sin(ang))
    c1 = np.zeros(ell, dtype=np.complex128)
    c2 = np.zeros(ell, dtype=np.complex128)
    c1[0] = 1.0
    c2[0] = 1.0
    neg1 = (-1) % ell
    neg2 = (-2) % ell
    for idx in range(1, ell):
        c1[idx] = -vals[idx, neg1] / phi
        c2[idx] = -vals[idx, neg2] / phi
    return vals, c1, c2


def build_mod_basis(M):
    primes_M = prime_factors_sqfree(M)
    bases = [build_prime_basis(ell) for ell in primes_M]
    psi = np.ones((1, M), dtype=np.complex128)
    c1 = np.array([1.0], dtype=np.complex128)
    c2 = np.array([1.0], dtype=np.complex128)
    u_arr = np.arange(M)
    for ell, (v, pc1, pc2) in zip(primes_M, bases):
        u_mod = u_arr % ell
        v_exp = v[:, u_mod]
        psi = (psi[:, None, :] * v_exp[None, :, :]).reshape(-1, M)
        c1 = (c1[:, None] * pc1[None, :]).reshape(-1)
        c2 = (c2[:, None] * pc2[None, :]).reshape(-1)
    return primes_M, psi, c1, c2


def local_F_2d(r, x, y, D=D_PRIOR_FLT):
    return 1.0 - D + D * (1.0 - x * y / (r * r)) / ((1.0 - x / r) * (1.0 - y / r) * (1.0 - x * y / r))


def local_F_2d_q(q, x, y):
    return (x / (q - x)) * (y / (q - y))


def local_f_1d(r, k, x, D=D_PRIOR_FLT):
    if k == 0:
        return 1.0 + D * x / (r - x)
    return D * (x ** k) / ((r ** (k - 1)) * (r - x))


def local_f_1d_q(q, x):
    return x / (q - x)


def _G_ge_1d(p, k, x):
    return (x / p) ** k / (1.0 - x / p)


def _G_ge_2d(p, k, l, x, y):
    X, Y = x[:, None], y[None, :]
    t = X * Y / p
    tx = X / p
    ty = Y / p
    inv_t = 1.0 / (1.0 - t)
    inv_x = 1.0 / (1.0 - tx)
    inv_y = 1.0 / (1.0 - ty)
    m = max(k, l)
    s_diag = (t ** m) * inv_t
    s_gt = s_diag * (tx * inv_x)
    for b in range(l, k):
        s_gt = s_gt + (Y ** b) * (tx ** k) * inv_x
    s_lt = s_diag * (ty * inv_y)
    for a in range(k, l):
        s_lt = s_lt + (X ** a) * (ty ** l) * inv_y
    return s_diag + s_gt + s_lt


def build_Bmat_flat_and_rho(psi, c1, c2):
    M = psi.shape[0]
    x2 = psi[:, 2]
    x3 = psi[:, 3]
    X2, Y2 = x2[:, None], x2[None, :]
    X3, Y3 = x3[:, None], x3[None, :]
    ONE = np.ones((M, M), dtype=np.complex128)

    def S2_exact(k, l):
        return (X2 ** k) * (Y2 ** l) / (2.0 ** max(k, l))

    def S3_exact(k, l):
        return (X3 ** k) * (Y3 ** l) / (3.0 ** max(k, l))

    def g2_max_eq(k, l, A_cap):
        if A_cap < 3:
            res = np.zeros((M, M), dtype=np.complex128)
            for a in range(k, A_cap + 1):
                for ap in range(l, A_cap + 1):
                    if max(a, ap) == A_cap:
                        res += S2_exact(a, ap)
            return res
        return _G_ge_2d(2, k, l, x2, x2) - sum(g2_max_eq(k, l, A) for A in range(3))

    def g2_0_ge(l, A_cap):
        if A_cap < 3:
            return S2_exact(0, A_cap) if l <= A_cap else np.zeros((M, M), dtype=np.complex128)
        start = max(l, 3)
        return ((Y2 / 2.0) ** start) / (1.0 - Y2 / 2.0)

    def g2_ge_0(k, A_cap):
        if A_cap < 3:
            return S2_exact(A_cap, 0) if k <= A_cap else np.zeros((M, M), dtype=np.complex128)
        start = max(k, 3)
        return ((X2 / 2.0) ** start) / (1.0 - X2 / 2.0)

    def g3_max_eq(k, l, B_cap):
        if B_cap < 2:
            res = np.zeros((M, M), dtype=np.complex128)
            for b in range(k, B_cap + 1):
                for bp in range(l, B_cap + 1):
                    if max(b, bp) == B_cap:
                        res += S3_exact(b, bp)
            return res
        return _G_ge_2d(3, k, l, x3, x3) - sum(g3_max_eq(k, l, B) for B in range(2))

    def g3_0_ge(l, B_cap):
        if B_cap < 2:
            return S3_exact(0, B_cap) if l <= B_cap else np.zeros((M, M), dtype=np.complex128)
        start = max(l, 2)
        return ((Y3 / 3.0) ** start) / (1.0 - Y3 / 3.0)

    def g3_ge_0(k, B_cap):
        if B_cap < 2:
            return S3_exact(B_cap, 0) if k <= B_cap else np.zeros((M, M), dtype=np.complex128)
        start = max(k, 2)
        return ((X3 / 3.0) ** start) / (1.0 - X3 / 3.0)

    C11 = c1[:, None] * c1[None, :]
    C12 = c1[:, None] * c2[None, :]
    C21 = c2[:, None] * c1[None, :]
    C22 = c2[:, None] * c2[None, :]

    Bmat_flat = np.zeros((M, M), dtype=np.complex128)
    Bmat_rho = np.zeros((M, M), dtype=np.complex128)
    for A in range(4):
        z2_11 = g2_max_eq(1, 1, A)
        z2_31 = g2_max_eq(3, 1, A)
        z2_13 = g2_max_eq(1, 3, A)
        z2_33 = g2_max_eq(3, 3, A)
        z2_12 = g2_max_eq(1, 2, A)
        z2_32 = g2_max_eq(3, 2, A)
        z2_21 = g2_max_eq(2, 1, A)
        z2_23 = g2_max_eq(2, 3, A)
        z2_22 = g2_max_eq(2, 2, A)
        z2_10 = g2_ge_0(1, A)
        z2_30 = g2_ge_0(3, A)
        z2_20 = g2_ge_0(2, A)
        z2_01 = g2_0_ge(1, A)
        z2_03 = g2_0_ge(3, A)
        z2_02 = g2_0_ge(2, A)
        z2_00 = ONE if A == 0 else np.zeros((M, M), dtype=np.complex128)

        for B in range(3):
            z3_00 = g3_max_eq(0, 0, B)
            z3_10 = g3_max_eq(1, 0, B)
            z3_01 = g3_max_eq(0, 1, B)
            z3_11 = g3_max_eq(1, 1, B)
            z3_ge0_0 = g3_ge_0(0, B)
            z3_ge1_0 = g3_ge_0(1, B)
            z3_0_ge0 = g3_0_ge(0, B)
            z3_0_ge1 = g3_0_ge(1, B)
            z3_eq00 = ONE if B == 0 else np.zeros((M, M), dtype=np.complex128)

            b11 = z2_11 * z3_00 - z2_31 * z3_10 - z2_13 * z3_01 + z2_33 * z3_11
            b12 = z2_12 * z3_01 - z2_32 * z3_11 + z2_10 * z3_ge0_0 - z2_30 * z3_ge1_0
            b21 = z2_21 * z3_10 - z2_23 * z3_11 + z2_01 * z3_0_ge0 - z2_03 * z3_0_ge1
            b22 = z2_22 * z3_11 + z2_02 * z3_0_ge1 + z2_20 * z3_ge1_0 + z2_00 * z3_eq00

            block = C11 * b11 + C12 * b12 + C21 * b21 + C22 * b22
            Bmat_flat += block
            Bmat_rho += RHO_EXACT_FLT[(A, B)] * block

    return Bmat_flat, Bmat_rho


def build_base_1d_bucket(psi, c1, c2, a_min, b_min, a_cap_eq, b_cap_eq):
    M = psi.shape[0]
    x2 = psi[:, 2]
    x3 = psi[:, 3]
    out = np.zeros(M, dtype=np.complex128)

    for i in (1, 2):
        ci = c1 if i == 1 else c2
        if a_cap_eq < 3 and a_cap_eq < a_min:
            continue
        if b_cap_eq < 2 and b_cap_eq < b_min:
            continue
        a_lo = max(a_min, a_cap_eq)
        b_lo = max(b_min, b_cap_eq)
        if i == 1:
            if a_cap_eq == 0:
                continue
            if a_cap_eq < 3:
                f2 = (x2 / 2.0) ** a_cap_eq
                f3 = (x3 / 3.0) ** b_cap_eq if b_cap_eq < 2 else _G_ge_1d(3, b_lo, x3)
                out += ci * f2 * f3
            else:
                if b_cap_eq != 0:
                    continue
                f2 = _G_ge_1d(2, a_lo, x2)
                out += ci * f2
        else:
            if a_cap_eq == 0 and b_cap_eq == 0:
                out += ci
            elif a_cap_eq >= 2 and b_cap_eq >= 1:
                f2 = (x2 / 2.0) ** a_cap_eq if a_cap_eq < 3 else _G_ge_1d(2, a_lo, x2)
                f3 = (x3 / 3.0) ** b_cap_eq if b_cap_eq < 2 else _G_ge_1d(3, b_lo, x3)
                out += ci * f2 * f3
    return out


# ---------- Globals shared via fork with worker processes ----------
_G_IS_PRIME = None
_G_ALL_PS = None
_G_PSI = None
_G_C1 = None
_G_C2 = None
_G_F0_1D = None
_G_BASE_BKT_CACHE = None


def compute_head_delta_and_survivors_exact(q, M, cutoff, dmax, is_prime):
    """Exact integer S=10^24 lower-bounded bucketed head deductions delta_bkt[d][u]."""
    delta_tot_S = defaultdict(int)
    delta_bkt_S = defaultdict(lambda: defaultdict(int))
    h_lo_S_map = {}
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    tail_d_orders = 0

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        k_odd = sum(1 for r, _ in fac if r >= 5)
        odd_w_lo_S = get_odd_w_lo_S(k_odd)
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if not is_prime[p]:
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                survivors.append((p, e, i, a, b, fac, odd_w_lo_S))
        n_bad += k_bad
        if not k_bad:
            continue
        w_lo_S = fdiv(k_bad * odd_w_lo_S, e)
        u = (min(a, 3), min(b, 2))
        has_big_d = False
        for d, hd in h16.divisor_weights(fac):
            if d <= dmax:
                if d not in h_lo_S_map:
                    h_lo_S_map[d] = frac_floor_S(hd)
                delta_tot_S[d] += w_lo_S
                delta_bkt_S[d][u] += w_lo_S
            else:
                has_big_d = True
        if has_big_d:
            tail_d_orders += 1

    return delta_tot_S, delta_bkt_S, h_lo_S_map, survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_orders": tail_d_orders,
    }


def compute_md_dft_all_exact(q, M, psi, c1, c2, prior_ps, d_list, f0_cache, base_bkt_cache):
    """Exact integer S=10^24 lower-bounded M_d^{(u)} using provable L1 error bound on 1D DFT."""
    odd_ps = [r for r in prior_ps if r >= 5]
    full_odd = np.ones(M, dtype=np.complex128)
    for r in odd_ps:
        full_odd *= f0_cache[r]
    fq = local_f_1d_q(q, psi[:, q % M])
    full_odd_q = full_odd * fq

    rest_cache = {(): full_odd_q}
    fv_cache = {}
    m_tot_lo_S = {}
    m_bkt_lo_S = {}
    BUCKETS = [(a, b) for a in range(4) for b in range(3)]
    err_factor = (16.0 * (len(odd_ps) + 20) + 2048.0) * EPS_MACH

    for d in d_list:
        fac = dict(h16.factors(d))
        a_d = fac.pop(2, 0)
        b_d = fac.pop(3, 0)
        odd_items = tuple(sorted(fac.items()))
        odd_primes = tuple(r for r, _ in odd_items)
        if odd_primes not in rest_cache:
            tab = full_odd_q.copy()
            for r in odd_primes:
                tab /= f0_cache[r]
            rest_cache[odd_primes] = tab
        tab = rest_cache[odd_primes]
        if odd_items:
            tab = tab.copy()
            for r, v in odd_items:
                if (r, v) not in fv_cache:
                    fv_cache[(r, v)] = local_f_1d(r, v, psi[:, r % M], D_PRIOR_FLT)
                tab *= fv_cache[(r, v)]

        b_dict = {}
        tot_S = 0
        for u in BUCKETS:
            ac, bc = u
            if ac < 3 and ac < a_d:
                continue
            if bc < 2 and bc < b_d:
                continue
            bkey = (a_d, b_d, ac, bc)
            if bkey not in base_bkt_cache:
                base_bkt_cache[bkey] = build_base_1d_bucket(psi, c1, c2, a_d, b_d, ac, bc)
            bvec = base_bkt_cache[bkey]
            prod_vec = bvec * tab
            val = float(np.sum(prod_vec).real)
            l1 = float(np.sum(np.abs(prod_vec)))
            err = err_factor * l1 + 1e-18
            lo_val = val - err
            if lo_val > 0.0:
                v_S = float_floor_S(lo_val)
                if v_S > 0:
                    b_dict[u] = v_S
                    tot_S += v_S
        m_tot_lo_S[d] = tot_S
        m_bkt_lo_S[d] = b_dict
    return m_tot_lo_S, m_bkt_lo_S


def compute_affine_savings_exact(survivors, alpha_cache_S, h2_cache, h3_cache):
    """Exact integer S=10^24 lower bound on surviving-head affine-line savings on (Z/144Z)^2.
    Returns (aff_save_lo_S, gen_head_hi_S, aff_head_hi_S, n_pairs_improved).
    """
    if not survivors:
        return 0, 0, 0, 0

    items = []
    for p, e, i, a, b, fac, odd_w_lo_S in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        e_odd = e // ((1 << a) * (3 ** b))
        bw_lo_S = fdiv(odd_w_lo_S, e_odd)
        items.append((g2, g3, a, b, bw_lo_S, odd_dict))

    by_grad = defaultdict(list)
    for it in items:
        by_grad[(it[0], it[1])].append(it)
    grad_keys = list(by_grad.keys())

    def get_alpha_H_hi(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache_S:
            alpha_F = aff.compute_exact_alpha_for_H(pts2, pts3)
            rho_H_dec_F = alpha_F * D0_F
            alpha_cache_S[akey] = (len(pts2), len(pts3), frac_ceil_S(rho_H_dec_F))
        return alpha_cache_S[akey]

    def odd_gcd_boost_lo_S(d1, d2):
        boost_S = S
        if len(d1) > len(d2):
            d1, d2 = d2, d1
        for r, k1 in d1.items():
            k2 = d2.get(r)
            if k2 is not None:
                m = k1 if k1 < k2 else k2
                boost_S = fdiv(boost_S * (r ** m) * 17, 20)
        return boost_S

    # Precompute exact gen_23_lo_S and gen_23_hi_S lookup
    gen_lo_cache = {}
    gen_hi_cache = {}

    def get_gen_23(A, B):
        key = (A, B)
        if key not in gen_lo_cache:
            ac = A if A < 4 else 4
            bc = B if B < 2 else 2
            rf = RHO_EXACT_F[(ac, bc)]
            den = rf.denominator * (1 << A) * (3 ** B)
            num = rf.numerator * S
            gen_lo_cache[key] = fdiv(num, den)
            gen_hi_cache[key] = cdiv(num, den)
        return gen_lo_cache[key], gen_hi_cache[key]

    tot_save_lo_S = 0
    tot_gen_hi_S = 0
    tot_aff_hi_S = 0
    n_improved = 0

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, rho_H_dec_hi_S = get_alpha_H_hi(g2, g2p, g3, g3p)
            num_h = rho_H_dec_hi_S * sz2 * sz3
            same_grad = (idx1 == idx2)

            if same_grad:
                n1 = len(lst1)
                for ii in range(n1):
                    _, _, a1, b1, bw1_S, od1 = lst1[ii]
                    for jj in range(ii, n1):
                        _, _, a2, b2, bw2_S, od2 = lst1[jj]
                        mult = 1 if ii == jj else 2
                        A = a1 if a1 > a2 else a2
                        B = b1 if b1 > b2 else b2
                        g_lo_S, g_hi_S = get_gen_23(A, B)
                        a_rem = A - 4 if A > 4 else 0
                        b_rem = B - 2 if B > 2 else 0
                        aff_hi_S = cdiv(num_h, 20736 * (1 << a_rem) * (3 ** b_rem))
                        w_odd_lo_S = fdiv(fdiv(bw1_S * bw2_S, S) * odd_gcd_boost_lo_S(od1, od2), S) * mult
                        tot_gen_hi_S += cdiv(g_hi_S * w_odd_lo_S, S)
                        tot_aff_hi_S += cdiv((g_hi_S if g_hi_S < aff_hi_S else aff_hi_S) * w_odd_lo_S, S)
                        if aff_hi_S < g_lo_S:
                            tot_save_lo_S += fdiv((g_lo_S - aff_hi_S) * w_odd_lo_S, S)
                            n_improved += mult
            else:
                for _, _, a1, b1, bw1_S, od1 in lst1:
                    for _, _, a2, b2, bw2_S, od2 in lst2:
                        A = a1 if a1 > a2 else a2
                        B = b1 if b1 > b2 else b2
                        g_lo_S, g_hi_S = get_gen_23(A, B)
                        a_rem = A - 4 if A > 4 else 0
                        b_rem = B - 2 if B > 2 else 0
                        aff_hi_S = cdiv(num_h, 20736 * (1 << a_rem) * (3 ** b_rem))
                        w_odd_lo_S = fdiv(fdiv(bw1_S * bw2_S, S) * odd_gcd_boost_lo_S(od1, od2), S) * 2
                        tot_gen_hi_S += cdiv(g_hi_S * w_odd_lo_S, S)
                        tot_aff_hi_S += cdiv((g_hi_S if g_hi_S < aff_hi_S else aff_hi_S) * w_odd_lo_S, S)
                        if aff_hi_S < g_lo_S:
                            tot_save_lo_S += fdiv((g_lo_S - aff_hi_S) * w_odd_lo_S, S)
                            n_improved += 2

    return tot_save_lo_S, tot_gen_hi_S, tot_aff_hi_S, n_improved


def process_one_q(task):
    q, cutoff, dmax, qw_flat_hi_S, qw_rho_hi_S, do_affine = task
    t0 = perf_counter()
    M = 385
    prior_ps = [r for r in _G_ALL_PS if r < q]

    dtot_S, dbkt_S, hmap_lo_S, survivors, stats = compute_head_delta_and_survivors_exact(
        q, M, cutoff, dmax, _G_IS_PRIME
    )
    if dtot_S:
        mtot_lo_S, mbkt_lo_S = compute_md_dft_all_exact(
            q, M, _G_PSI, _G_C1, _G_C2, prior_ps, list(dtot_S.keys()), _G_F0_1D, _G_BASE_BKT_CACHE
        )
    else:
        mtot_lo_S, mbkt_lo_S = {}, {}

    corr_flat_lo_S = 0
    corr_rho_lo_S = 0
    for d, x_lo_S in dtot_S.items():
        m_lo_S = mtot_lo_S[d]
        if x_lo_S > m_lo_S:
            raise ValueError(f"q={q}, d={d}: x_lo_S={x_lo_S} > m_lo_S={m_lo_S}")
        h_S = hmap_lo_S[d]
        t_flat = fdiv(x_lo_S * (2 * m_lo_S - x_lo_S), S)
        corr_flat_lo_S += fdiv(h_S * t_flat, S)

        bd = dbkt_S[d]
        bm = mbkt_lo_S[d]
        s_r_lo_S = 0
        for u, xu_S in bd.items():
            mu_S = bm.get(u, 0)
            if xu_S > mu_S:
                raise ValueError(f"q={q}, d={d}, u={u}: xu_S={xu_S} > mu_S={mu_S}")
            for v, mv_S in bm.items():
                xv_S = bd.get(v, 0)
                if xv_S > mv_S:
                    raise ValueError(f"q={q}, d={d}, v={v}: xv_S={xv_S} > mv_S={mv_S}")
                if xu_S == 0 and xv_S == 0:
                    continue
                pair_w_S = fdiv(xu_S * mv_S + mu_S * xv_S - xu_S * xv_S, S)
                A_uv = u[0] if u[0] > v[0] else v[0]
                B_uv = u[1] if u[1] > v[1] else v[1]
                s_r_lo_S += fdiv(RHO_EXACT_LO_S[(A_uv, B_uv)] * pair_w_S, S)
        corr_rho_lo_S += fdiv(h_S * s_r_lo_S, S)

    if corr_flat_lo_S > qw_flat_hi_S:
        raise ValueError(f"q={q}: corr_flat_lo_S={corr_flat_lo_S} > qw_flat_hi_S={qw_flat_hi_S}")
    if corr_rho_lo_S > qw_rho_hi_S:
        raise ValueError(f"q={q}: corr_rho_lo_S={corr_rho_lo_S} > qw_rho_hi_S={qw_rho_hi_S}")

    q_comb_flat_hi_S = qw_flat_hi_S - corr_flat_lo_S
    q_comb_rho_hi_S = qw_rho_hi_S - corr_rho_lo_S

    if do_affine:
        aff_save_lo_S, gen_head_hi_S, aff_head_hi_S, n_imp = compute_affine_savings_exact(
            survivors, {}, {}, {}
        )
    else:
        aff_save_lo_S, gen_head_hi_S, aff_head_hi_S, n_imp = 0, 0, 0, 0

    if aff_save_lo_S > q_comb_rho_hi_S:
        raise ValueError(f"q={q}: aff_save_lo_S={aff_save_lo_S} > q_comb_rho_hi_S={q_comb_rho_hi_S}")
    q_final_hi_S = q_comb_rho_hi_S - aff_save_lo_S

    # Stage charges rounded UP at every step (exact integer arithmetic)
    stg_78_hi_S = cdiv(cdiv(q_comb_flat_hi_S * 4536, 2257) * 100, 51)
    stg_756_hi_S = cdiv(cdiv(q_comb_flat_hi_S * 756, 383) * 100, 51)
    stg_rho_hi_S = cdiv(q_comb_rho_hi_S * 100, 51)
    aff_sav_lo_stg_S = fdiv(aff_save_lo_S * 100, 51)
    stg_fin_hi_S = cdiv(q_final_hi_S * 100, 51)
    stg_qw_rho_hi_S = cdiv(qw_rho_hi_S * 100, 51)

    dt = perf_counter() - t0
    return {
        "q": q,
        "cutoff": cutoff,
        "dmax": dmax,
        "do_affine": do_affine,
        "qw_flat_hi_S": str(qw_flat_hi_S),
        "qw_rho_hi_S": str(qw_rho_hi_S),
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
        "stg_78": stg_78_hi_S / S,
        "stg_756": stg_756_hi_S / S,
        "stg_rho": stg_rho_hi_S / S,
        "aff_sav_stg": aff_sav_lo_stg_S / S,
        "stg_fin": stg_fin_hi_S / S,
        "n_surv": stats["n_surv"],
        "n_adm": stats["n_adm"],
        "n_bad": stats["n_bad"],
        "n_gen": stats["n_gen"],
        "n_d": len(dtot_S),
        "tail_d_orders": stats["tail_d_orders"],
        "n_pairs_improved": n_imp,
        "runtime_s": dt,
    }


def sweep_2d_wheel_hi_S(M, max_q, q_set, psi, B_flat, B_rho, all_ps):
    """Exact 2D Dirichlet DFT sweep returning {q: (qw_flat_hi_S, qw_rho_hi_S)} with provable L1 error bounds."""
    prod_2d = np.ones((M, M), dtype=np.complex128)
    abs_B_flat = np.abs(B_flat)
    abs_B_rho = np.abs(B_rho)
    n_odd = 0
    out = {}
    for r in all_ps:
        if r < 5:
            continue
        xr = psi[:, r % M][:, None]
        yr = psi[:, r % M][None, :]
        if r in q_set:
            fq2 = local_F_2d_q(r, xr, yr)
            mat = prod_2d * fq2
            abs_mat = np.abs(mat)
            err_fac = (16.0 * (n_odd + 10) + 4096.0) * EPS_MACH

            val_flat = float(np.sum(B_flat * mat).real)
            l1_flat = float(np.sum(abs_B_flat * abs_mat))
            qw_flat_hi_S = float_ceil_S(val_flat + err_fac * l1_flat + 1e-18)

            val_rho = float(np.sum(B_rho * mat).real)
            l1_rho = float(np.sum(abs_B_rho * abs_mat))
            qw_rho_hi_S = float_ceil_S(val_rho + err_fac * l1_rho + 1e-18)

            out[r] = (qw_flat_hi_S, qw_rho_hi_S)
        prod_2d *= local_F_2d(r, xr, yr, D_PRIOR_FLT)
        n_odd += 1
    return out


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    global _G_IS_PRIME, _G_ALL_PS, _G_PSI, _G_C1, _G_C2, _G_F0_1D, _G_BASE_BKT_CACHE
    t_start = perf_counter()
    M = 385
    max_cutoff_main = 10_000_000
    max_q_all = 10000

    # 1. Sieve primality bytearray up to 2 * max_cutoff_main + 1
    t0 = perf_counter()
    _G_IS_PRIME = build_is_prime_bytearray(2 * max_cutoff_main + 1)
    _G_ALL_PS = h16.primes_upto(max_q_all)
    qs_main = [q for q in _G_ALL_PS if 500 < q <= 2000]
    qs_hi = [q for q in _G_ALL_PS if 2000 < q <= 10000]
    q_all_set = set(qs_main) | set(qs_hi)
    print(f"Sieved primes up to {2*max_cutoff_main+1:,} in {perf_counter()-t0:.2f}s "
          f"(main={len(qs_main)} primes in (500,2000], hi={len(qs_hi)} primes in (2000,10000])", flush=True)

    # 2. Build M=385 DFT basis and Bmats + 2D wheel sweep up to q=10,000
    t_dft = perf_counter()
    _, _G_PSI, _G_C1, _G_C2 = build_mod_basis(M)
    B_flat, B_rho = build_Bmat_flat_and_rho(_G_PSI, _G_C1, _G_C2)
    qw_map = sweep_2d_wheel_hi_S(M, max_q_all, q_all_set, _G_PSI, B_flat, B_rho, _G_ALL_PS)
    # Precompute 1D f0 cache for all odd primes < max_q_all
    _G_F0_1D = {r: local_f_1d(r, 0, _G_PSI[:, r % M], D_PRIOR_FLT) for r in _G_ALL_PS if r >= 5}
    _G_BASE_BKT_CACHE = {}
    print(f"Built M={M} DFT basis, Bmats, and 2D wheel sweep (up to q={max_q_all}) in {perf_counter()-t_dft:.2f}s", flush=True)

    # 3. Main attack on (500, 2000] (208 primes)
    t_main = perf_counter()
    n_workers = max(1, os.cpu_count() or 1)
    tasks_main = [
        (q, 10_000_000 if q <= 700 else 5_000_000, 500, qw_map[q][0], qw_map[q][1], True)
        for q in qs_main
    ]
    print(f"\n=== ATTACKING (500, 2000] ({len(qs_main)} primes, {n_workers} workers, S=10^24) ===", flush=True)
    with Pool(processes=n_workers) as pool:
        rows_main = pool.map(process_one_q, tasks_main, chunksize=4)
    rows_main.sort(key=lambda r: r["q"])
    t_main_elapsed = perf_counter() - t_main

    # Exact integer sums for (500, 2000]
    sum_qw_rho_S = sum(int(r["stg_qw_rho_hi_S"]) for r in rows_main)
    sum_stg_78_S = sum(int(r["stg_78_hi_S"]) for r in rows_main)
    sum_stg_756_S = sum(int(r["stg_756_hi_S"]) for r in rows_main)
    sum_stg_rho_S = sum(int(r["stg_rho_hi_S"]) for r in rows_main)
    sum_aff_sav_S = sum(int(r["aff_sav_lo_stg_S"]) for r in rows_main)
    sum_stg_fin_S = sum(int(r["stg_fin_hi_S"]) for r in rows_main)
    sum_n_surv = sum(r["n_surv"] for r in rows_main)

    # Verify sum consistency exactly in integer S=10^24 arithmetic
    check_fin_from_parts_S = sum(
        cdiv((int(r["q_comb_rho_hi_S"]) - int(r["aff_save_lo_S"])) * 100, 51) for r in rows_main
    )
    if check_fin_from_parts_S != sum_stg_fin_S:
        raise ValueError(f"Sum consistency failed: {check_fin_from_parts_S} != {sum_stg_fin_S}")
    if any(int(r["q_final_hi_S"]) < 0 for r in rows_main):
        raise ValueError("Negative q_final_hi_S detected")

    f_qw_rho = sum_qw_rho_S / S
    f_78 = sum_stg_78_S / S
    f_756 = sum_stg_756_S / S
    f_rho = sum_stg_rho_S / S
    f_aff = sum_aff_sav_S / S
    f_fin = sum_stg_fin_S / S
    delta_main = f_fin - W16A_500_2000_BEFORE
    delta_main_pct = 100.0 * delta_main / W16A_500_2000_BEFORE

    print(f"Done (500, 2000] in {t_main_elapsed:.2f}s | n_surv={sum_n_surv:,}")
    print(f"  Before (Wave 16A Track 1: M=385, 1M, d200, max_rho)     = {W16A_500_2000_BEFORE:.6f}")
    print(f"  Wheel only (bucketed rho_exact, no head deduction)       = {f_qw_rho:.6f}")
    print(f"  Deep (7/8)*D0 = 4536/2257                                = {f_78:.6f} ({f_78 - W16A_500_2000_BEFORE:+.6f})")
    print(f"  Deep max_rho = 756/383                                   = {f_756:.6f} ({f_756 - W16A_500_2000_BEFORE:+.6f})")
    print(f"  Deep bucketed rho_exact(A,B) (no affine)                 = {f_rho:.6f} ({f_rho - W16A_500_2000_BEFORE:+.6f})")
    print(f"  Exact surviving-head affine savings on (Z/144Z)^2        = -{f_aff:.6f}")
    print(f"  FINAL (500, 2000] subtotal (exact S=10^24 ceil)          = {f_fin:.9f} ({delta_main:+.6f}, {delta_main_pct:+.2f}%)")

    # 4. Bonus: tighten (2000, 10000] (926 primes) if fast (under ~60s)
    t_hi = perf_counter()
    print(f"\n=== TIGHTENING (2000, 10000] ({len(qs_hi)} primes, e_cut=5M, dmax=500, bucketed rho_exact + affine) ===", flush=True)
    tasks_hi = [(q, 5_000_000, 500, qw_map[q][0], qw_map[q][1], True) for q in qs_hi]
    with Pool(processes=n_workers) as pool:
        rows_hi = pool.map(process_one_q, tasks_hi, chunksize=16)
    rows_hi.sort(key=lambda r: r["q"])
    t_hi_elapsed = perf_counter() - t_hi

    hi_qw_rho_S = sum(int(r["stg_qw_rho_hi_S"]) for r in rows_hi)
    hi_78_S = sum(int(r["stg_78_hi_S"]) for r in rows_hi)
    hi_756_S = sum(int(r["stg_756_hi_S"]) for r in rows_hi)
    hi_rho_S = sum(int(r["stg_rho_hi_S"]) for r in rows_hi)
    hi_aff_S = sum(int(r["aff_sav_lo_stg_S"]) for r in rows_hi)
    hi_fin_S = sum(int(r["stg_fin_hi_S"]) for r in rows_hi)
    hi_n_surv = sum(r["n_surv"] for r in rows_hi)

    hi_check_S = sum(
        cdiv((int(r["q_comb_rho_hi_S"]) - int(r["aff_save_lo_S"])) * 100, 51) for r in rows_hi
    )
    if hi_check_S != hi_fin_S:
        raise ValueError(f"Hi band sum consistency failed: {hi_check_S} != {hi_fin_S}")

    f_hi_qw_rho = hi_qw_rho_S / S
    f_hi_78 = hi_78_S / S
    f_hi_756 = hi_756_S / S
    f_hi_rho = hi_rho_S / S
    f_hi_aff = hi_aff_S / S
    f_hi_fin = hi_fin_S / S
    delta_hi = f_hi_fin - W16A_2000_10000_BEFORE
    delta_hi_pct = 100.0 * delta_hi / W16A_2000_10000_BEFORE

    print(f"Done (2000, 10000] in {t_hi_elapsed:.2f}s | n_surv={hi_n_surv:,}")
    print(f"  Before (Wave 16A Track 1: M=385, wheel only)             = {W16A_2000_10000_BEFORE:.6f}")
    print(f"  Wheel only (bucketed rho_exact, no head deduction)       = {f_hi_qw_rho:.6f}")
    print(f"  Deep (7/8)*D0 = 4536/2257                                = {f_hi_78:.6f}")
    print(f"  Deep max_rho = 756/383                                   = {f_hi_756:.6f}")
    print(f"  Deep bucketed rho_exact(A,B) (no affine)                 = {f_hi_rho:.6f}")
    print(f"  Exact surviving-head affine savings on (Z/144Z)^2        = -{f_hi_aff:.6f}")
    print(f"  FINAL (2000, 10000] subtotal (exact S=10^24 ceil)        = {f_hi_fin:.9f} ({delta_hi:+.6f}, {delta_hi_pct:+.2f}%)")

    # Updated MID [101, 17483) and MID + SUF totals
    new_mid_main_only = W16A_MID_AFTER_W16B01 + delta_main
    new_mid_suf_main_only = new_mid_main_only + W16A_SUF
    new_mid_both = W16A_MID_AFTER_W16B01 + delta_main + delta_hi
    new_mid_suf_both = new_mid_both + W16A_SUF

    total_time = perf_counter() - t_start
    print(f"\n=== WAVE 17A-02 FINAL SUMMARY (total wall time: {total_time:.2f}s) ===")
    print(f"  [101, 500]    (Wave 16B-01 certified)                    = {W16B01_101_500_FINAL:.6f} (was {W16A_101_500_BEFORE:.6f})")
    print(f"  (500, 2000]   (Wave 17A-02 certified, 208 primes)        = {f_fin:.6f} (was {W16A_500_2000_BEFORE:.6f}, {delta_main:+.6f}, {delta_main_pct:+.2f}%)")
    print(f"  (2000, 10000] (Wave 17A-02 certified, 926 primes)        = {f_hi_fin:.6f} (was {W16A_2000_10000_BEFORE:.6f}, {delta_hi:+.6f}, {delta_hi_pct:+.2f}%)")
    print(f"  (10000, 17483) (Wave 16A Track 1 unchanged)              = {W16A_10000_17483_BEFORE:.6f}")
    print(f"  Updated MID [101, 17483)  ((500,2000] only)              = {new_mid_main_only:.6f} (was {W16A_MID_AFTER_W16B01:.6f})")
    print(f"  Updated MID + SUF (>=101) ((500,2000] only)              = {new_mid_suf_main_only:.6f} (was {W16A_MID_AFTER_W16B01 + W16A_SUF:.6f})")
    print(f"  Updated MID [101, 17483)  (incl. (2000,10000])           = {new_mid_both:.6f} (was {W16A_MID_AFTER_W16B01:.6f})")
    print(f"  Updated MID + SUF (>=101) (incl. (2000,10000])           = {new_mid_suf_both:.6f} (was {W16A_MID_AFTER_W16B01 + W16A_SUF:.6f})")

    script_path = os.path.abspath(__file__)
    out_path = os.path.join(os.path.dirname(script_path), "w17a02_midband_results.json")
    payload = {
        "constants": {
            "M": M,
            "S": str(S),
            "D0": f"{D0_F.numerator}/{D0_F.denominator}",
            "C_eff_coupled": f"{C_EFF_COUPLED_F.numerator}/{C_EFF_COUPLED_F.denominator}",
            "D_r": f"{D_PRIOR_F.numerator}/{D_PRIOR_F.denominator}",
            "delta": f"{DELTA_F.numerator}/{DELTA_F.denominator}",
            "charge_den": f"{CHARGE_DEN_F.numerator}/{CHARGE_DEN_F.denominator}",
            "rho_exact": {f"{k[0]},{k[1]}": f"{v.numerator}/{v.denominator}" for k, v in RHO_EXACT_F.items()},
        },
        "summary_500_2000": {
            "n_primes": len(rows_main),
            "w16a_before": W16A_500_2000_BEFORE,
            "wheel_rho_exact_S": str(sum_qw_rho_S),
            "wheel_rho_exact": f_qw_rho,
            "deep_78_S": str(sum_stg_78_S),
            "deep_78": f_78,
            "deep_maxrho_756_383_S": str(sum_stg_756_S),
            "deep_maxrho_756_383": f_756,
            "deep_rho_exact_noaff_S": str(sum_stg_rho_S),
            "deep_rho_exact_noaff": f_rho,
            "aff_save_lo_stg_S": str(sum_aff_sav_S),
            "aff_save_lo_stg": f_aff,
            "final_S": str(sum_stg_fin_S),
            "final": f_fin,
            "delta": delta_main,
            "delta_pct": delta_main_pct,
            "total_surv": sum_n_surv,
            "runtime_s": t_main_elapsed,
            "cutoffs": "10M for q<=700, 5M for q>700",
            "dmax": 500,
        },
        "summary_2000_10000": {
            "n_primes": len(rows_hi),
            "w16a_before": W16A_2000_10000_BEFORE,
            "wheel_rho_exact_S": str(hi_qw_rho_S),
            "wheel_rho_exact": f_hi_qw_rho,
            "deep_78_S": str(hi_78_S),
            "deep_78": f_hi_78,
            "deep_maxrho_756_383_S": str(hi_756_S),
            "deep_maxrho_756_383": f_hi_756,
            "deep_rho_exact_noaff_S": str(hi_rho_S),
            "deep_rho_exact_noaff": f_hi_rho,
            "aff_save_lo_stg_S": str(hi_aff_S),
            "aff_save_lo_stg": f_hi_aff,
            "final_S": str(hi_fin_S),
            "final": f_hi_fin,
            "delta": delta_hi,
            "delta_pct": delta_hi_pct,
            "total_surv": hi_n_surv,
            "runtime_s": t_hi_elapsed,
            "cutoffs": "5M",
            "dmax": 500,
        },
        "totals": {
            "w16a_101_500_before": W16A_101_500_BEFORE,
            "w16b01_101_500_final": W16B01_101_500_FINAL,
            "w16a_500_2000_before": W16A_500_2000_BEFORE,
            "w17a02_500_2000_final": f_fin,
            "w16a_2000_10000_before": W16A_2000_10000_BEFORE,
            "w17a02_2000_10000_final": f_hi_fin,
            "w16a_10000_17483_unchanged": W16A_10000_17483_BEFORE,
            "suf_m385_17483": W16A_SUF,
            "old_mid_before_w16b01": W16A_MID_BEFORE_W16B01,
            "old_mid_after_w16b01": W16A_MID_AFTER_W16B01,
            "new_mid_500_2000_only": new_mid_main_only,
            "new_mid_suf_500_2000_only": new_mid_suf_main_only,
            "new_mid_both": new_mid_both,
            "new_mid_suf_both": new_mid_suf_both,
            "total_wall_time_s": total_time,
        },
        "rows_500_2000": rows_main,
        "rows_2000_10000": rows_hi,
    }
    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved {out_path}")
    print(f"SHA256 script: {sha256_file(script_path)}")
    print(f"SHA256 json:   {sha256_file(out_path)}")


if __name__ == "__main__":
    main()
