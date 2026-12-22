#!/usr/bin/env python3
"""Wave 16B-01: Deep Attack on the 70-Prime Bottleneck [101, 500] under M=385.

Stages:
  1. Reproduce Wave 16A Track 1 baseline: M=385, e<=1M, dmax=200, cap=(7/8)*D0=4536/2257.
  2. Apply max_rho=756/383 (coupled B0b uniform cap).
  3. Apply exact bucketed rho_exact(A,B) directly inside Q_wheel(q,385), M_d^(385), Delta_d^(385).
  4. Extend prime-removal deductions to e<=5M (and 10M for q<=211) with dmax=500.
  5. Add exact surviving-head affine-line intersections on (Z/144Z)^2 (zero double counting).
  6. Compute exact remaining tail breakdown (e > e_cut and d > dmax) inside [101, 500].
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, prod
from time import perf_counter
import argparse
import json
import math
import sys
import numpy as np

sys.path.insert(0, '/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine')
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

D_PRIOR = 20.0 / 17.0
D_PRIOR_F = F(20, 17)
DELTA_F = F(3, 20)
CHARGE_DEN = 51.0 / 100.0
D0 = float(F(5184, 2257))
CAP_78 = float(F(4536, 2257))      # (7/8)*D0
MAX_RHO = 756.0 / 383.0            # coupled B0b max_rho

# Exact coupled rho_exact(A, B) from w15b04_coupled_results.json
RHO_EXACT = {
    (0, 0): 1.0,
    (0, 1): float(F(350, 269)),
    (0, 2): float(F(5913, 4514)),
    (1, 0): float(F(7596, 5135)),
    (1, 1): float(F(17712, 9467)),
    (1, 2): float(F(17712, 9467)),
    (2, 0): float(F(7704, 4759)),
    (2, 1): float(F(756, 383)),
    (2, 2): float(F(756, 383)),
    (3, 0): float(F(7704, 4747)),
    (3, 1): float(F(756, 383)),
    (3, 2): float(F(756, 383)),
    (4, 0): float(F(7704, 4747)),
    (4, 1): float(F(756, 383)),
    (4, 2): float(F(756, 383)),
}
# Verify monotonicity in A and B
for _a in range(4):
    for _b in range(3):
        assert RHO_EXACT[(_a, _b)] <= RHO_EXACT[(_a + 1, _b)] + 1e-15
for _a in range(5):
    for _b in range(2):
        assert RHO_EXACT[(_a, _b)] <= RHO_EXACT[(_a, _b + 1)] + 1e-15

# Wave 16A Track 1 constants from prompt
W16A_MID_TOTAL = 2.090106
W16A_70_BEFORE = 1.213945
W16A_SUF = 0.099989

# ---------- DFT Basis for M = 385 ----------
def prime_factors_sqfree(M):
    ps = []
    d = 2
    n = M
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            n //= d
            assert n % d != 0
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
    raise RuntimeError(p)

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

def local_F_2d(r, x, y, D=D_PRIOR):
    return 1.0 - D + D * (1.0 - x * y / (r * r)) / ((1.0 - x / r) * (1.0 - y / r) * (1.0 - x * y / r))

def local_F_2d_q(q, x, y):
    return (x / (q - x)) * (y / (q - y))

def local_f_1d(r, k, x, D=D_PRIOR):
    if k == 0:
        return 1.0 + D * x / (r - x)
    return D * (x ** k) / ((r ** (k - 1)) * (r - x))

def local_f_1d_q(q, x):
    return x / (q - x)

def _G_ge_1d(p, k, x):
    return (x / p) ** k / (1.0 - x / p)

def _G_eq_1d(p, k, x):
    return (x / p) ** k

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
    """Build both flat Bmat (weight 1) and exact rho_exact(A,B)-weighted Bmat_rho.
    Uses exact inclusion-exclusion over A_cap in {0,1,2,3} (3 represents >=3) and
    B_cap in {0,1,2} (2 represents >=2).
    """
    M = psi.shape[0]
    x2 = psi[:, 2]
    x3 = psi[:, 3]
    X2, Y2 = x2[:, None], x2[None, :]
    X3, Y3 = x3[:, None], x3[None, :]
    ONE = np.ones((M, M), dtype=np.complex128)

    # 1D helpers
    def S2_eq(k, l):
        return ((X2 / 2.0) ** k) * ((Y2 / 2.0) ** l) / (2.0 ** (max(k, l) - k - l))
        # simplify: 2^{-max(k,l)} * X2^k * Y2^l
    def S2_exact(k, l):
        return (X2 ** k) * (Y2 ** l) / (2.0 ** max(k, l))
    def S3_exact(k, l):
        return (X3 ** k) * (Y3 ** l) / (3.0 ** max(k, l))

    # Build exact cumulative 2-adic and 3-adic arrays for max(a,a') <= A (A=0,1,2,3)
    # Wait: even cleaner, compute exact bucketed (A_cap, B_cap) in {0,1,2,3} x {0,1,2}
    # For a pair (i, j) in {1,2}^2, the allowed (a, b) x (a', b') separates into:
    #   (i=1, j=1): [a>=1,a'>=1] - [a>=3,b>=1,a'>=1] - [a>=1,a'>=3,b'>=1] + [a>=3,b>=1,a'>=3,b'>=1]
    #   (i=1, j=2): [a>=1,a'>=2,b'>=1] - [a>=3,b>=1,a'>=2,b'>=1] + [a>=1,a'=0,b'=0] - [a>=3,b>=1,a'=0,b'=0]
    #   (i=2, j=1): symmetric to (1,2)
    #   (i=2, j=2): [a>=2,b>=1,a'>=2,b'>=1] + [a=0,b=0,a'>=2,b'>=1] + [a>=2,b>=1,a'=0,b'=0] + [a=0,b=0,a'=0,b'=0]
    def g2_max_eq(k, l, A_cap):
        """Sum_{a>=k, a'>=l, min(max(a,a'),3)==A_cap} 2^{-max(a,a')} X2^a Y2^{a'}."""
        if A_cap < 3:
            res = np.zeros((M, M), dtype=np.complex128)
            for a in range(k, A_cap + 1):
                for ap in range(l, A_cap + 1):
                    if max(a, ap) == A_cap:
                        res += S2_exact(a, ap)
            return res
        else:
            # max(a, a') >= 3 = all(a>=k, a'>=l) - sum_{A<3}
            return _G_ge_2d(2, k, l, x2, x2) - sum(g2_max_eq(k, l, A) for A in range(3))

    def g2_0_ge(l, A_cap):
        """a==0, a'>=l, min(a', 3)==A_cap."""
        if A_cap < 3:
            return S2_exact(0, A_cap) if l <= A_cap else np.zeros((M, M), dtype=np.complex128)
        else:
            start = max(l, 3)
            return ((Y2 / 2.0) ** start) / (1.0 - Y2 / 2.0)

    def g2_ge_0(k, A_cap):
        if A_cap < 3:
            return S2_exact(A_cap, 0) if k <= A_cap else np.zeros((M, M), dtype=np.complex128)
        else:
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
        else:
            return _G_ge_2d(3, k, l, x3, x3) - sum(g3_max_eq(k, l, B) for B in range(2))

    def g3_0_ge(l, B_cap):
        if B_cap < 2:
            return S3_exact(0, B_cap) if l <= B_cap else np.zeros((M, M), dtype=np.complex128)
        else:
            start = max(l, 2)
            return ((Y3 / 3.0) ** start) / (1.0 - Y3 / 3.0)

    def g3_ge_0(k, B_cap):
        if B_cap < 2:
            return S3_exact(B_cap, 0) if k <= B_cap else np.zeros((M, M), dtype=np.complex128)
        else:
            start = max(k, 2)
            return ((X3 / 3.0) ** start) / (1.0 - X3 / 3.0)

    # Precompute C_{ij}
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

            b11 = z2_11*z3_00 - z2_31*z3_10 - z2_13*z3_01 + z2_33*z3_11
            b12 = z2_12*z3_01 - z2_32*z3_11 + z2_10*z3_ge0_0 - z2_30*z3_ge1_0
            b21 = z2_21*z3_10 - z2_23*z3_11 + z2_01*z3_0_ge0 - z2_03*z3_0_ge1
            b22 = z2_22*z3_11 + z2_02*z3_0_ge1 + z2_20*z3_ge1_0 + z2_00*z3_eq00

            block = C11*b11 + C12*b12 + C21*b21 + C22*b22
            Bmat_flat += block
            Bmat_rho += RHO_EXACT[(A, B)] * block

    return Bmat_flat, Bmat_rho


def build_base_1d_bucket(psi, c1, c2, a_min, b_min, a_cap_eq, b_cap_eq):
    """Exact 1D DFT vector for M_d^{(u)} where u=(a_cap_eq, b_cap_eq) in {0..3}x{0..2}.
    a_cap_eq < 3 means v_2(e) == a_cap_eq; == 3 means v_2(e) >= 3.
    b_cap_eq < 2 means v_3(e) == b_cap_eq; == 2 means v_3(e) >= 2.
    """
    M = psi.shape[0]
    x2 = psi[:, 2]
    x3 = psi[:, 3]
    out = np.zeros(M, dtype=np.complex128)
    a_range = [a_cap_eq] if a_cap_eq < 3 else None
    b_range = [b_cap_eq] if b_cap_eq < 2 else None

    for i in (1, 2):
        ci = c1 if i == 1 else c2
        # Check allowed(i, a, b)
        # Partition into: (a, b) with a in bucket, b in bucket, a>=a_min, b>=b_min
        if a_cap_eq < 3 and a_cap_eq < a_min:
            continue
        if b_cap_eq < 2 and b_cap_eq < b_min:
            continue
        a_lo = max(a_min, a_cap_eq)
        b_lo = max(b_min, b_cap_eq)
        if i == 1:
            # allowed(1, a, b) iff a>=1 and not (a>=3 and b>=1)
            if a_cap_eq == 0:
                continue
            if a_cap_eq < 3:
                f2 = (x2 / 2.0) ** a_cap_eq
                if b_cap_eq < 2:
                    f3 = (x3 / 3.0) ** b_cap_eq
                else:
                    f3 = _G_ge_1d(3, b_lo, x3)
                out += ci * f2 * f3
            else:
                # a >= max(a_min, 3), allowed iff b == 0
                if b_cap_eq != 0:
                    continue
                f2 = _G_ge_1d(2, a_lo, x2)
                f3 = np.ones(M, dtype=np.complex128)
                out += ci * f2 * f3
        else:
            # allowed(2, a, b) iff (a>=2 and b>=1) or (a==0 and b==0)
            if a_cap_eq == 0 and b_cap_eq == 0:
                out += ci
            elif a_cap_eq >= 2 and b_cap_eq >= 1:
                if a_cap_eq < 3:
                    f2 = (x2 / 2.0) ** a_cap_eq
                else:
                    f2 = _G_ge_1d(2, a_lo, x2)
                if b_cap_eq < 2:
                    f3 = (x3 / 3.0) ** b_cap_eq
                else:
                    f3 = _G_ge_1d(3, b_lo, x3)
                out += ci * f2 * f3
    return out


def compute_head_delta_and_survivors(q, M, cutoff, dmax, ps_set):
    """Returns:
      delta_tot[d] = total bad weight for divisor d (float)
      delta_bkt[d][(a_c, b_c)] = bucketed bad weight for divisor d (float)
      h_map[d] = float(h(d))
      survivors = list of (p, e, i, a, b, fac, odd_w_f)
      stats = dict
    """
    delta_tot = defaultdict(float)
    delta_bkt = defaultdict(lambda: defaultdict(float))
    h_map = {}
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    tail_d_count = 0
    bad_e_list = []  # for tail diagnostics

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        odd_w = (D_PRIOR ** sum(1 for r, _ in fac if r >= 5))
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
        w = (k_bad / e) * odd_w
        u = (min(a, 3), min(b, 2))
        has_big_d = False
        for d, hd in h16.divisor_weights(fac):
            if d <= dmax:
                hd_f = float(hd)
                delta_tot[d] += w
                delta_bkt[d][u] += w
                h_map[d] = hd_f
            else:
                has_big_d = True
        if has_big_d:
            tail_d_count += 1
    return delta_tot, delta_bkt, h_map, survivors, {
        'n_gen': n_gen, 'n_adm': n_adm, 'n_bad': n_bad, 'n_surv': len(survivors),
        'tail_d_orders': tail_d_count,
    }


def compute_md_dft_all(q, M, psi, c1, c2, prior_ps, d_list):
    """Fast DFT computation of both total M_d^(M) and bucketed M_d^(u) for all d in d_list.
    Returns (m_tot_dict, m_bkt_dict).
    """
    odd_ps = [r for r in prior_ps if r >= 5]
    # Precompute full odd product (without excluding any odd prime)
    full_odd = np.ones(M, dtype=np.complex128)
    f0_cache = {}
    for r in odd_ps:
        xr = psi[:, r % M]
        fr0 = local_f_1d(r, 0, xr, D_PRIOR)
        f0_cache[r] = fr0
        full_odd *= fr0
    fq = local_f_1d_q(q, psi[:, q % M])
    full_odd_q = full_odd * fq

    rest_cache = {(): full_odd_q}
    fv_cache = {}
    base_tot_cache = {}
    base_bkt_cache = {}

    m_tot = {}
    m_bkt = {}
    BUCKETS = [(a, b) for a in range(4) for b in range(3)]

    for d in d_list:
        fac = dict(h16.factors(d))
        a_d = fac.pop(2, 0)
        b_d = fac.pop(3, 0)
        odd_items = tuple(sorted(fac.items()))
        odd_primes = tuple(r for r, _ in odd_items)
        if odd_primes not in rest_cache:
            # Divide out excluded primes (never 0 since |x/r| <= 1/5)
            tab = full_odd_q.copy()
            for r in odd_primes:
                tab /= f0_cache[r]
            rest_cache[odd_primes] = tab
        tab = rest_cache[odd_primes]
        if odd_items:
            tab = tab.copy()
            for r, v in odd_items:
                if (r, v) not in fv_cache:
                    fv_cache[(r, v)] = local_f_1d(r, v, psi[:, r % M], D_PRIOR)
                tab *= fv_cache[(r, v)]

        b_dict = {}
        tot_sum = 0.0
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
            val = np.dot(bvec, tab).real
            if val > 0.0:
                b_dict[u] = val
                tot_sum += val
        m_tot[d] = tot_sum
        m_bkt[d] = b_dict
    return m_tot, m_bkt


def compute_affine_savings(q, survivors, alpha_cache, h2_cache, h3_cache, use_rho_exact=True):
    """Exact surviving-head affine-line intersection savings on (Z/144Z)^2.
    For every pair of surviving genuine primes (p, p') in survivors x survivors:
      Compare generic bound G(p, p') vs affine-line bound A(p, p').
      Zero double counting with Wheel M=385 and Delta_d^(385) because BOTH p, p'
      are wheel-admissible surviving genuine primes in the head.
    Returns (total_savings_in_Q_units, total_generic_in_head, total_affine_in_head, n_pairs_improved).
    """
    if not survivors:
        return 0.0, 0.0, 0.0, 0

    # Precompute normalized gradients and group by (g2, g3, min(a,4), min(b,2))
    # Even faster: group by (g2, g3) and inside each class keep per-(p) odd_fac and base weight.
    # For odd_fac, we compute exact W_odd(p, p') = w_odd(p)*w_odd(p')/(e_p_odd*e_{p'}_odd) * prod_{r|gcd, r>=5} (r^{min}/D_r).
    items = []
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        # e_odd = e / (2^a * 3^b) — note this includes q^{v_q(e)}!
        e_odd = e // ((1 << a) * (3 ** b))
        # Pull out v_q(e) since Q_wheel uses q^{-v_q - v_q'} (independent at q)
        base_odd = odd_w / e_odd
        # Note: odd_dict does NOT contain q because smooth_orders yields fac without q
        items.append((g2, g3, a, b, base_odd, odd_dict))

    # Group by (g2, g3) -> reduces pairs massively for checking H2, H3 and alpha_B0b(H2, H3)
    by_grad = defaultdict(list)
    for idx, it in enumerate(items):
        by_grad[(it[0], it[1])].append(it)

    grad_keys = list(by_grad.keys())
    # Precompute H2, H3 sizes and alpha_B0b
    h_info = {}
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
            alpha_cache[akey] = float(aff.compute_exact_alpha_for_H(pts2, pts3))
        return len(pts2), len(pts3), alpha_cache[akey]

    def odd_gcd_boost(d1, d2):
        boost = 1.0
        if len(d1) > len(d2):
            d1, d2 = d2, d1
        for r, k1 in d1.items():
            k2 = d2.get(r)
            if k2 is not None:
                m = k1 if k1 < k2 else k2
                boost *= (r ** m) / D_PRIOR
        return boost

    tot_save = 0.0
    tot_gen = 0.0
    tot_aff = 0.0
    n_improved = 0

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            h_dens = (sz2 / 256.0) * (sz3 / 81.0)
            rho_H_dec = alpha_H * D0
            same_grad = (idx1 == idx2)

            # Fast check: can this gradient pair EVER improve over generic?
            # We check exact per-(p, p') inside.
            if same_grad:
                n1 = len(lst1)
                for ii in range(n1):
                    _, _, a1, b1, bw1, od1 = lst1[ii]
                    for jj in range(ii, n1):
                        _, _, a2, b2, bw2, od2 = lst1[jj]
                        mult = 1.0 if ii == jj else 2.0
                        A = a1 if a1 > a2 else a2
                        B = b1 if b1 > b2 else b2
                        A_cap = A if A < 4 else 4
                        B_cap = B if B < 2 else 2
                        rho_g = RHO_EXACT[(A_cap, B_cap)] if use_rho_exact else MAX_RHO
                        gen_23 = rho_g * (2.0 ** (-A)) * (3.0 ** (-B))
                        a_rem = A - 4 if A > 4 else 0
                        b_rem = B - 2 if B > 2 else 0
                        aff_23 = rho_H_dec * h_dens * (2.0 ** (-a_rem)) * (3.0 ** (-b_rem))
                        if ii == jj:
                            # Diagonal: single line of type (A_cap, B_cap), keep coupled rho_exact
                            aff_23 = min(aff_23, gen_23)
                        w_odd = bw1 * bw2 * odd_gcd_boost(od1, od2) * mult
                        g_val = gen_23 * w_odd
                        a_val = min(gen_23, aff_23) * w_odd
                        tot_gen += g_val
                        tot_aff += a_val
                        if a_val < g_val:
                            tot_save += (g_val - a_val)
                            n_improved += (1 if ii == jj else 2)
            else:
                for _, _, a1, b1, bw1, od1 in lst1:
                    for _, _, a2, b2, bw2, od2 in lst2:
                        A = a1 if a1 > a2 else a2
                        B = b1 if b1 > b2 else b2
                        A_cap = A if A < 4 else 4
                        B_cap = B if B < 2 else 2
                        rho_g = RHO_EXACT[(A_cap, B_cap)] if use_rho_exact else MAX_RHO
                        gen_23 = rho_g * (2.0 ** (-A)) * (3.0 ** (-B))
                        a_rem = A - 4 if A > 4 else 0
                        b_rem = B - 2 if B > 2 else 0
                        aff_23 = rho_H_dec * h_dens * (2.0 ** (-a_rem)) * (3.0 ** (-b_rem))
                        w_odd = 2.0 * bw1 * bw2 * odd_gcd_boost(od1, od2)
                        g_val = gen_23 * w_odd
                        a_val = min(gen_23, aff_23) * w_odd
                        tot_gen += g_val
                        tot_aff += a_val
                        if a_val < g_val:
                            tot_save += (g_val - a_val)
                            n_improved += 2

    return tot_save, tot_gen, tot_aff, n_improved


def main():
    t_start = perf_counter()
    M = 385
    qs = [q for q in h16.primes_upto(500) if q >= 101]
    ps_set = set(h16.primes_upto(2 * 10_000_000 + 1))
    print(f"Sieving primes up to 20,000,001 done in {perf_counter()-t_start:.2f}s ({len(ps_set):,} primes)")

    t_dft = perf_counter()
    _, psi, c1, c2 = build_mod_basis(M)
    B_flat, B_rho = build_Bmat_flat_and_rho(psi, c1, c2)
    print(f"Built M={M} DFT basis + flat/rho Bmats in {perf_counter()-t_dft:.2f}s")

    # Incrementally maintain 2D odd product across q
    all_ps = h16.primes_upto(500)
    prior_prod_2d = np.ones((M, M), dtype=np.complex128)
    for r in all_ps:
        if 5 <= r < 101:
            xr = psi[:, r % M][:, None]
            yr = psi[:, r % M][None, :]
            prior_prod_2d *= local_F_2d(r, xr, yr, D_PRIOR)

    # First verify M=385, e<=1M, dmax=200 baseline vs Wave 16A Track 1 (1.213945)
    t_base = perf_counter()
    base_prod = prior_prod_2d.copy()
    last_q = 101
    tot_base_78 = 0.0
    tot_base_maxrho = 0.0
    tot_base_rho_exact = 0.0
    tot_base_qw = 0.0
    tot_base_qr = 0.0
    for q in qs:
        for r in all_ps:
            if last_q <= r < q:
                xr = psi[:, r % M][:, None]
                yr = psi[:, r % M][None, :]
                base_prod *= local_F_2d(r, xr, yr, D_PRIOR)
        last_q = q
        xq = psi[:, q % M][:, None]
        yq = psi[:, q % M][None, :]
        fq2 = local_F_2d_q(q, xq, yq)
        mat = base_prod * fq2
        qw_flat = np.sum(B_flat * mat).real
        qw_rho = np.sum(B_rho * mat).real

        prior_ps = [r for r in all_ps if r < q]
        dtot, dbkt, hmap, _, _ = compute_head_delta_and_survivors(q, M, 1_000_000, 200, ps_set)
        mtot, mbkt = compute_md_dft_all(q, M, psi, c1, c2, prior_ps, list(dtot.keys()))
        corr_flat = 0.0
        corr_rho = 0.0
        for d, x in dtot.items():
            m = mtot[d]
            assert 0.0 <= x <= m + 1e-12, f"q={q} d={d} x={x} m={m}"
            x = min(x, m)
            corr_flat += hmap[d] * x * (2.0 * m - x)
            # exact bucketed rho deduction
            bd = dbkt[d]
            bm = mbkt[d]
            s_r = 0.0
            for u, xu in bd.items():
                mu = bm[u]
                xu = min(xu, mu)
                for v, mv in bm.items():
                    xv = min(bd.get(v, 0.0), mv)
                    A_uv = max(u[0], v[0])
                    B_uv = max(u[1], v[1])
                    s_r += RHO_EXACT[(A_uv, B_uv)] * (xu * mv + mu * xv - xu * xv)
            corr_rho += hmap[d] * s_r
        q_comb_flat = qw_flat - corr_flat
        q_comb_rho = qw_rho - corr_rho
        tot_base_qw += qw_flat
        tot_base_qr += qw_rho
        tot_base_78 += (CAP_78 * q_comb_flat) / CHARGE_DEN
        tot_base_maxrho += (MAX_RHO * q_comb_flat) / CHARGE_DEN
        tot_base_rho_exact += q_comb_rho / CHARGE_DEN

    print(f"\n=== BASELINE CHECK (M=385, e<=1M, dmax=200) in {perf_counter()-t_base:.2f}s ===")
    print(f"  Wave 16A Track 1 prompt target [101, 500]  = {W16A_70_BEFORE:.6f}")
    print(f"  Reproduced (7/8)*D0 = 4536/2257            = {tot_base_78:.6f}  (diff = {tot_base_78 - W16A_70_BEFORE:+.6f})")
    print(f"  With max_rho = 756/383                     = {tot_base_maxrho:.6f}  (delta = {tot_base_maxrho - tot_base_78:+.6f})")
    print(f"  With bucketed rho_exact(A,B) in Qw,Md,Dd   = {tot_base_rho_exact:.6f}  (delta = {tot_base_rho_exact - tot_base_78:+.6f})")

    # Now DEEP ATTACK: e<=5M (and 10M for q<=211), dmax=500, rho_exact(A,B) + affine-line intersections!
    print(f"\n=== DEEP ATTACK: M=385, e<=5M (10M for q<=211), dmax=500, rho_exact(A,B) + Affine (Z/144Z)^2 ===")
    t_deep = perf_counter()
    deep_prod = prior_prod_2d.copy()
    last_q = 101
    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    # Totals
    sum_qw_flat = 0.0
    sum_qw_rho = 0.0
    sum_stg_78 = 0.0
    sum_stg_maxrho = 0.0
    sum_stg_rho_noaff = 0.0
    sum_stg_rho_aff = 0.0
    sum_aff_save_stg = 0.0
    sum_gen_in_head_stg = 0.0
    sum_aff_in_head_stg = 0.0
    sum_n_surv = 0
    rows = []

    hdr = (
        f"{'q':>3s} | {'cut':>3s} | {'stg_78':>9s} | {'stg_756':>9s} | {'stg_rho':>9s} | {'aff_sav':>9s} | "
        f"{'stg_fin':>9s} | {'tail_pct':>8s} | {'surv':>4s} | {'t_s':>5s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for q in qs:
        t0 = perf_counter()
        cutoff = 10_000_000 if q <= 211 else 5_000_000
        dmax = 500
        for r in all_ps:
            if last_q <= r < q:
                xr = psi[:, r % M][:, None]
                yr = psi[:, r % M][None, :]
                deep_prod *= local_F_2d(r, xr, yr, D_PRIOR)
        last_q = q
        xq = psi[:, q % M][:, None]
        yq = psi[:, q % M][None, :]
        mat = deep_prod * local_F_2d_q(q, xq, yq)
        qw_flat = np.sum(B_flat * mat).real
        qw_rho = np.sum(B_rho * mat).real

        prior_ps = [r for r in all_ps if r < q]
        dtot, dbkt, hmap, survivors, stats = compute_head_delta_and_survivors(q, M, cutoff, dmax, ps_set)
        mtot, mbkt = compute_md_dft_all(q, M, psi, c1, c2, prior_ps, list(dtot.keys()))

        corr_flat = 0.0
        corr_rho = 0.0
        for d, x in dtot.items():
            m = mtot[d]
            x = min(x, m)
            corr_flat += hmap[d] * x * (2.0 * m - x)
            bd = dbkt[d]
            bm = mbkt[d]
            s_r = 0.0
            for u, xu in bd.items():
                mu = bm[u]
                xu = min(xu, mu)
                for v, mv in bm.items():
                    xv = min(bd.get(v, 0.0), mv)
                    A_uv = max(u[0], v[0])
                    B_uv = max(u[1], v[1])
                    s_r += RHO_EXACT[(A_uv, B_uv)] * (xu * mv + mu * xv - xu * xv)
            corr_rho += hmap[d] * s_r

        q_comb_flat = qw_flat - corr_flat
        q_comb_rho = qw_rho - corr_rho
        # Safety margin for float64 DFT rounding
        q_comb_flat = max(0.0, q_comb_flat + 1e-12)
        q_comb_rho = max(0.0, q_comb_rho + 1e-12)

        aff_save, gen_head, aff_head, n_imp = compute_affine_savings(
            q, survivors, alpha_cache, h2_cache, h3_cache, use_rho_exact=True
        )
        # Ensure affine savings never exceed surviving head generic weight
        assert aff_save <= gen_head + 1e-12
        q_final = q_comb_rho - aff_save
        assert q_final >= -1e-12
        q_final = max(0.0, q_final)

        stg_78 = (CAP_78 * q_comb_flat) / CHARGE_DEN
        stg_756 = (MAX_RHO * q_comb_flat) / CHARGE_DEN
        stg_rho = q_comb_rho / CHARGE_DEN
        aff_sav_stg = aff_save / CHARGE_DEN
        stg_fin = q_final / CHARGE_DEN
        gen_head_stg = gen_head / CHARGE_DEN
        aff_head_stg = aff_head / CHARGE_DEN
        # Tail fraction = (q_comb_rho - gen_head) / q_comb_rho
        tail_rho = max(0.0, q_comb_rho - gen_head)
        tail_pct = 100.0 * tail_rho / q_comb_rho if q_comb_rho > 0 else 0.0

        sum_qw_flat += qw_flat
        sum_qw_rho += qw_rho
        sum_stg_78 += stg_78
        sum_stg_maxrho += stg_756
        sum_stg_rho_noaff += stg_rho
        sum_stg_rho_aff += stg_fin
        sum_aff_save_stg += aff_sav_stg
        sum_gen_in_head_stg += gen_head_stg
        sum_aff_in_head_stg += aff_head_stg
        sum_n_surv += stats['n_surv']

        dt = perf_counter() - t0
        cut_lbl = '10M' if cutoff == 10_000_000 else '5M'
        print(
            f"{q:3d} | {cut_lbl:>3s} | {stg_78:9.6f} | {stg_756:9.6f} | {stg_rho:9.6f} | {aff_sav_stg:9.6f} | "
            f"{stg_fin:9.6f} | {tail_pct:7.2f}% | {stats['n_surv']:4d} | {dt:4.2f}s",
            flush=True,
        )
        rows.append({
            'q': q, 'cutoff': cutoff, 'dmax': dmax,
            'qw_flat': qw_flat, 'qw_rho': qw_rho,
            'q_comb_flat': q_comb_flat, 'q_comb_rho': q_comb_rho,
            'aff_save_q': aff_save, 'q_final': q_final,
            'gen_head_q': gen_head, 'aff_head_q': aff_head,
            'stg_78': stg_78, 'stg_756': stg_756, 'stg_rho': stg_rho,
            'aff_sav_stg': aff_sav_stg, 'stg_fin': stg_fin,
            'tail_stg': tail_rho / CHARGE_DEN, 'tail_pct': tail_pct,
            'n_surv': stats['n_surv'], 'n_adm': stats['n_adm'], 'n_bad': stats['n_bad'],
            'n_gen': stats['n_gen'], 'n_d': len(dtot), 'tail_d_orders': stats['tail_d_orders'],
            'n_pairs_improved': n_imp, 'runtime_s': dt,
        })

    print("-" * len(hdr))
    tot_tail_stg = max(0.0, sum_stg_rho_noaff - sum_gen_in_head_stg)
    tot_tail_pct_of_comb = 100.0 * tot_tail_stg / sum_stg_rho_noaff
    tot_tail_pct_of_fin = 100.0 * tot_tail_stg / sum_stg_rho_aff
    print(
        f"SUM |     | {sum_stg_78:9.6f} | {sum_stg_maxrho:9.6f} | {sum_stg_rho_noaff:9.6f} | {sum_aff_save_stg:9.6f} | "
        f"{sum_stg_rho_aff:9.6f} | {tot_tail_pct_of_comb:7.2f}% | {sum_n_surv:4d} |"
    )

    total_time = perf_counter() - t_start
    delta_70 = sum_stg_rho_aff - W16A_70_BEFORE
    new_mid = W16A_MID_TOTAL + delta_70
    new_mid_suf = new_mid + W16A_SUF

    print(f"\n=== WAVE 16B-01 FINAL SUMMARY (total wall time: {total_time:.2f}s) ===")
    print(f"  Before [101, 500] (Wave 16A Track 1: M=385, 1M, d200, 4536/2257) = {W16A_70_BEFORE:.6f}")
    print(f"  Reproduced baseline                                              = {tot_base_78:.6f}")
    print(f"  Deep M=385, 5M/10M, d500, (7/8)*D0                               = {sum_stg_78:.6f} ({sum_stg_78 - W16A_70_BEFORE:+.6f})")
    print(f"  Deep M=385, 5M/10M, d500, max_rho=756/383                        = {sum_stg_maxrho:.6f} ({sum_stg_maxrho - W16A_70_BEFORE:+.6f})")
    print(f"  Deep M=385, 5M/10M, d500, bucketed rho_exact(A,B)                = {sum_stg_rho_noaff:.6f} ({sum_stg_rho_noaff - W16A_70_BEFORE:+.6f})")
    print(f"  Exact surviving-head affine savings on (Z/144Z)^2                = -{sum_aff_save_stg:.6f}")
    print(f"  FINAL [101, 500] subtotal                                        = {sum_stg_rho_aff:.6f} ({delta_70:+.6f}, {100.0*delta_70/W16A_70_BEFORE:+.2f}%)")
    print(f"  Updated MID [101, 17483)  (was {W16A_MID_TOTAL:.6f})                         = {new_mid:.6f}")
    print(f"  Updated MID + SUF (>=101) (was {W16A_MID_TOTAL+W16A_SUF:.6f})                         = {new_mid_suf:.6f}")
    print(f"\n  Surviving-head decomposition (in stage-charge units):")
    print(f"    Generic weight of surviving head (e<=cut)                      = {sum_gen_in_head_stg:.6f}")
    print(f"    Affine-line weight of surviving head (e<=cut)                  = {sum_aff_in_head_stg:.6f} (ratio={sum_aff_in_head_stg/sum_gen_in_head_stg:.4f})")
    print(f"    Remaining tail (e > cut and d > 500)                           = {tot_tail_stg:.6f}")
    print(f"    Tail fraction of pre-affine Q_comb_rho                         = {tot_tail_pct_of_comb:.2f}%")
    print(f"    Tail fraction of final [101, 500] subtotal                     = {tot_tail_pct_of_fin:.2f}%")
    print(f"  Unique (H2, H3) alpha evaluations cached                         = {len(alpha_cache)}")

    out_path = '/working_dir/c_57752a0240576781/wave16b01_results.json'
    with open(out_path, 'w') as fh:
        json.dump({
            'summary': {
                'w16a_before_70': W16A_70_BEFORE,
                'reproduced_base_78': tot_base_78,
                'reproduced_base_maxrho': tot_base_maxrho,
                'reproduced_base_rho_exact': tot_base_rho_exact,
                'deep_stg_78': sum_stg_78,
                'deep_stg_maxrho_756_383': sum_stg_maxrho,
                'deep_stg_rho_exact_noaff': sum_stg_rho_noaff,
                'aff_save_stg': sum_aff_save_stg,
                'final_70_subtotal': sum_stg_rho_aff,
                'delta_70': delta_70,
                'delta_70_pct': 100.0 * delta_70 / W16A_70_BEFORE,
                'old_mid': W16A_MID_TOTAL,
                'new_mid': new_mid,
                'suf': W16A_SUF,
                'old_mid_suf': W16A_MID_TOTAL + W16A_SUF,
                'new_mid_suf': new_mid_suf,
                'gen_in_head_stg': sum_gen_in_head_stg,
                'aff_in_head_stg': sum_aff_in_head_stg,
                'tail_stg': tot_tail_stg,
                'tail_pct_of_pre_aff': tot_tail_pct_of_comb,
                'tail_pct_of_final': tot_tail_pct_of_fin,
                'total_surv': sum_n_surv,
                'unique_H_cached': len(alpha_cache),
                'total_runtime_s': total_time,
            },
            'rows': rows,
        }, fh, indent=2)
    print(f"Saved JSON results to {out_path}")

if __name__ == '__main__':
    main()
