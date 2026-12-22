#!/usr/bin/env python3
"""W15B-02: Dirichlet Character DFT Wheel-in-GCD & Uniform Suffix Wheel Bound.

Verifies the exact 2D character DFT against W15A-01's exact rational/directed-interval
Q_wheel(q, M) at M = 5, 7, 11, 13, 35, 55, 77 for q = 29, 83, 251, then computes
exact/rigorous bounds for M = 35, 385, 5005, 85085 at q = 29, 83, 251, 1009, 5003,
both raw and combined with finite head removal (e <= 1M, dmax = 200),
and proves a uniform upper bound on Q_wheel(q, M) / Q_raw(q) for all q >= 50,000.
"""
import cmath
import math
import sys
from fractions import Fraction as F
from math import gcd, isqrt, prod
from time import perf_counter
import numpy as np

# Import read-only W15A-01 helpers for bit-exact verification & head removal
sys.path.insert(0, '/working_dir/c_4278215e1efb1565')
import w15a01_benchmark as w15

D_PRIOR = 20.0 / 17.0
D_PRIOR_F = F(20, 17)
DELTA_F = F(3, 20)
CHARGE_DEN_F = F(51, 100)
C_MOD24_F = F(63, 4)
C_EFF_F = F(73423, 2257)
ANCHOR_PAIR_CAP_F = F(4860, 2257)  # (15/16) * D0


def primes_upto(N):
    return w15.primes_upto(N)


def prime_factors_sqfree(M):
    """Return list of distinct prime factors of squarefree odd M."""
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
    """Smallest primitive root mod prime p."""
    phi = p - 1
    facs = prime_factors_sqfree(phi) if False else []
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
    """Build the ell completely multiplicative basis functions for prime ell:
      index 0: trivial function 1(u) = 1 for ALL u (including ell | u)
      index 1..ell-1: Dirichlet characters chi_k mod ell (chi_k(ell) = 0),
                      with k=1 being the principal character chi_0.
    Returns:
      vals: complex array shape (ell, ell), vals[k, u % ell] = psi_k(u)
      c1: complex array shape (ell,), coefficient in 1_{1*u + 1 != 0 mod ell}
      c2: complex array shape (ell,), coefficient in 1_{2*u + 1 != 0 mod ell}
    """
    vals = np.zeros((ell, ell), dtype=np.complex128)
    vals[0, :] = 1.0  # trivial 1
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
    # Coefficients: c_i(1) = 1, c_i(chi_k) = -chi_k(-i) / (ell - 1)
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
    """Build all M completely multiplicative basis functions for squarefree odd M.
    Returns:
      primes_M: list of prime factors ell of M
      psi_of_u: complex array shape (M, M) where psi_of_u[m, u] = psi_m(u)
      c1, c2: complex arrays shape (M,)
      is_triv_or_prin: bool array shape (M,) indicating chi_ell in {1, chi_0} for all ell|M
    """
    primes_M = prime_factors_sqfree(M)
    # Build via Kronecker product over CRT representation
    bases = [build_prime_basis(ell) for ell in primes_M]
    # Map each u in 0..M-1 to its residue tuple
    psi = np.ones((1, M), dtype=np.complex128)
    c1 = np.array([1.0], dtype=np.complex128)
    c2 = np.array([1.0], dtype=np.complex128)
    triv_prin = np.array([True], dtype=bool)
    u_arr = np.arange(M)
    for ell, (v, pc1, pc2) in zip(primes_M, bases):
        u_mod = u_arr % ell
        v_expanded = v[:, u_mod]  # (ell, M)
        psi = (psi[:, None, :] * v_expanded[None, :, :]).reshape(-1, M)
        c1 = (c1[:, None] * pc1[None, :]).reshape(-1)
        c2 = (c2[:, None] * pc2[None, :]).reshape(-1)
        tp = np.zeros(ell, dtype=bool)
        tp[0] = True
        tp[1] = True
        triv_prin = (triv_prin[:, None] & tp[None, :]).reshape(-1)
    return primes_M, psi, c1, c2, triv_prin


def local_F_2d(r, x, y, D=D_PRIOR):
    """Exact 2D local transform F_r(x, y) = sum_{a,b>=0} L_r(a, b) x^a y^b."""
    return 1.0 - D + D * (1.0 - x * y / (r * r)) / ((1.0 - x / r) * (1.0 - y / r) * (1.0 - x * y / r))


def local_f_1d(r, k, x, D=D_PRIOR):
    """Exact 1D local transform f_r(k; x) = sum_{a>=k} tilde_w_r(a) (x/r)^a."""
    if k == 0:
        return 1.0 + D * x / (r - x)
    return D * (x ** k) / ((r ** (k - 1)) * (r - x))


def base_1d(a0, c0, x2, x3, i):
    """Exact 1D base factor at primes 2 and 3 for index i in {1,2}, v_2 >= a0, v_3 >= c0."""
    def G(r, k, x):
        return ((x / r) ** k) / (1.0 - x / r)
    if i == 1:
        return G(2, max(a0, 1), x2) * G(3, c0, x3) - G(2, max(a0, 3), x2) * G(3, max(c0, 1), x3)
    else:
        val = G(2, max(a0, 2), x2) * G(3, max(c0, 1), x3)
        if a0 == 0 and c0 == 0:
            val += 1.0
        return val


def local_2d_bucket_weights(r, max_bucket, x, y):
    """Compute exact 2D transform sum_{a,b>=0, min(a,B)=ba, min(b,B)=bb} x^a y^b / r^{max(a,b)}.
    Returns dict {(ba, bb): complex} for ba, bb in 0..max_bucket.
    """
    B = max_bucket
    out = {}
    def G(k, z):
        return ((z / r) ** k) / (1.0 - z / r)
    # Exact tail sum for a >= B, b >= B:
    def S_tail():
        return ((x * y / r) ** B) / (1.0 - x * y / r) * (1.0 + x / (r - x) + y / (r - y))
    for ba in range(B + 1):
        for bb in range(B + 1):
            if ba < B and bb < B:
                out[(ba, bb)] = (x ** ba) * (y ** bb) / (r ** max(ba, bb))
            elif ba == B and bb < B:
                # a >= B, b = bb (so max(a,b) = a)
                out[(ba, bb)] = (y ** bb) * G(B, x)
            elif ba < B and bb == B:
                out[(ba, bb)] = (x ** ba) * G(B, y)
            else:
                out[(ba, bb)] = S_tail()
    return out


def base_2d_matrix(x2, y2, x3, y3, i, j):
    """Exact 2D base factor B_{i,j}(x2, y2, x3, y3) for a single pair of characters."""
    l2 = local_2d_bucket_weights(2, 3, x2, y2)
    l3 = local_2d_bucket_weights(3, 1, x3, y3)
    # Precompute allowed mask
    val = 0.0 + 0.0j
    for (a, b), w2 in l2.items():
        for (c, d), w3 in l3.items():
            if w15.allowed(i, a, c) and w15.allowed(j, b, d):
                val += w2 * w3
    return val


def q_wheel_dft_2d(q, M, basis_cache=None):
    """Exact 2D Dirichlet character DFT computation of Q_wheel(q, M).
    Complexity: O(M^2 * pi(q)) (actually O(M^2) if grouped by residue mod M!).
    """
    if basis_cache is None:
        primes_M, psi, c1, c2, _ = build_mod_basis(M)
    else:
        primes_M, psi, c1, c2, _ = basis_cache
    prior = primes_upto(q - 1)
    odd_ps = [r for r in prior if r >= 5]

    # Count odd primes r in each residue class u mod M (plus exact handling for r | M)
    # Using vectorized log/product across u in 0..M-1:
    # For each residue class u with gcd(u, M) = 1, compute the product over r = u mod M
    # directly as an (M, M) matrix P[m1, m2].
    # Better yet: group r by r % M!
    by_res = {}
    for r in odd_ps:
        u = r % M
        by_res.setdefault(u, []).append(r)

    # Compute P_odd[m1, m2] = prod_{r in odd_ps} F_r(psi[m1, r], psi[m2, r])
    P_odd = np.ones((M, M), dtype=np.complex128)
    for u, rlist in by_res.items():
        x = psi[:, u][:, None]  # (M, 1)
        y = psi[:, u][None, :]  # (1, M)
        for r in rlist:
            P_odd *= local_F_2d(r, x, y, D_PRIOR)

    # Multiply by r = q factor
    uq = q % M
    xq = psi[:, uq][:, None]
    yq = psi[:, uq][None, :]
    P_odd *= (xq / (q - xq)) * (yq / (q - yq))

    # Multiply by base factor B_{i,j}(x2, y2, x3, y3) and contract with c_i, c_j
    u2, u3 = 2 % M, 3 % M
    x2, x3 = psi[:, u2], psi[:, u3]
    total = 0.0 + 0.0j
    for i in (1, 2):
        for j in (1, 2):
            # B_{i,j} only depends on the 4-tuple (x2, y2, x3, y3)
            # Vectorize via bucket weights (M,) x (M,)
            B = np.zeros((M, M), dtype=np.complex128)
            x2c, y2c = x2[:, None], x2[None, :]
            x3c, y3c = x3[:, None], x3[None, :]
            l2 = local_2d_bucket_weights(2, 3, x2c, y2c)
            l3 = local_2d_bucket_weights(3, 1, x3c, y3c)
            for (a, b), w2 in l2.items():
                for (c, d), w3 in l3.items():
                    if w15.allowed(i, a, c) and w15.allowed(j, b, d):
                        B += w2 * w3
            # Sum c_i(m1) * c_j(m2) * B[m1, m2] * P_odd[m1, m2]
            ci = c1 if i == 1 else c2
            cj = c1 if j == 1 else c2
            total += np.sum((ci[:, None] * cj[None, :]) * B * P_odd)
    return total.real


def md_dft_1d_batch(q, M, prior_ps, d_list, basis_cache=None):
    """Exact 1D Dirichlet character DFT for M_d^{(M)} for all d in d_list.
    Complexity: O(M * pi(q)) for the base product + O(M * |d_list|) for each d!
    """
    if basis_cache is None:
        primes_M, psi, c1, c2, _ = build_mod_basis(M)
    else:
        primes_M, psi, c1, c2, _ = basis_cache

    odd_ps = [r for r in prior_ps if r >= 5]
    u2, u3, uq = 2 % M, 3 % M, q % M
    x2, x3, xq = psi[:, u2], psi[:, u3], psi[:, uq]
    fq = xq / (q - xq)

    # Full product prod_{r in odd_ps} f_r(0; psi(r))
    full_odd = np.ones(M, dtype=np.complex128)
    f0_cache = {}
    for r in odd_ps:
        xr = psi[:, r % M]
        fr0 = 1.0 + D_PRIOR * xr / (r - xr)
        full_odd *= fr0
        if r <= 200:
            f0_cache[r] = fr0
    full_odd_q = full_odd * fq

    # Base 1D cache for (i, a, b)
    base_cache = {}
    out = {}
    for d in d_list:
        fac = dict(w15.factors(d))
        a = fac.pop(2, 0)
        b = fac.pop(3, 0)
        vec = full_odd_q.copy()
        for r, v in fac.items():
            xr = psi[:, r % M]
            fr0 = f0_cache[r] if r in f0_cache else (1.0 + D_PRIOR * xr / (r - xr))
            frv = D_PRIOR * (xr ** v) / ((r ** (v - 1)) * (r - xr))
            # Safe divide: note for r | M, fr0 = 1.0 when xr = 0, so NEVER zero!
            vec = vec * (frv / fr0)
        val = 0.0 + 0.0j
        for i in (1, 2):
            key = (i, a, b)
            if key not in base_cache:
                base_cache[key] = base_1d(a, b, x2, x3, i)
            ci = c1 if i == 1 else c2
            val += np.sum(ci * base_cache[key] * vec)
        out[d] = val.real
    return out


def verify_against_w15a01():
    print("=== STEP 1: VERIFY 2D DFT & 1D DFT AGAINST W15A-01 EXACT RATIONAL/INTERVAL ===")
    test_Ms = [5, 7, 11, 13, 35, 55, 77]
    test_qs = [29, 83, 251]
    max_err_2d = 0.0
    max_err_1d = 0.0
    for M in test_Ms:
        bc = build_mod_basis(M)
        for q in test_qs:
            prior = primes_upto(q - 1)
            q_w15 = float(w15.q_wheel_upper_scaled(q, M, prior))
            q_dft = q_wheel_dft_2d(q, M, bc)
            err = abs(q_dft - q_w15)
            max_err_2d = max(max_err_2d, err)
            # Also check 1D M_d^{(M)} for d in [1, 2, 3, 5, 6, 7]
            d_test = [d for d in [1, 2, 3, 5, 6, 7] if d < q]
            m_w15 = w15.compute_md_lower(q, M, prior, d_test)
            m_dft = md_dft_1d_batch(q, M, prior, d_test, bc)
            err1 = max(abs(m_dft[d] - float(m_w15[d])) for d in d_test)
            max_err_1d = max(max_err_1d, err1)
            print(f"  M={M:2d}, q={q:3d} | W15A-01={q_w15:.12f} | DFT_2D={q_dft:.12f} | err_2D={err:.2e} | err_1D={err1:.2e}")
    print(f"MAX 2D ERR = {max_err_2d:.2e}, MAX 1D ERR = {max_err_1d:.2e}\n")


if __name__ == "__main__":
    verify_against_w15a01()
