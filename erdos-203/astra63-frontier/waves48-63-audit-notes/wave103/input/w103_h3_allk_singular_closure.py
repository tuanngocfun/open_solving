#!/usr/bin/env python3
"""
Wave 103 Track 4: Issue #4 All-k Full Determinant (1 - eps) & Singular Loci Closure.

Portable, self-contained symbolic (SymPy) and exact arithmetic (Fraction / Z / F_p)
verification of the full normalized 3x3 binomial matrix columns:
    U_s(c, d; eps) = sum_{j=0}^{s} C(c, s-j) * C(d, j) * eps^j
    F(c, d; eps)   = [1, c + d*eps, C(c,2) + c*d*eps + C(d,2)*eps^2]^T
    B = F(c, d; eps),  C = F(c - w, d; eps),  D_hat = F(c, d - w; eps)

Exact identities:
    det([B, C, D_hat]) = w^2 * (w + 1) * eps * (1 - eps) / 2
    At w = 2*r:
    det([B, C, D_hat]) = 2 * r^2 * (2*r + 1) * eps * (1 - eps)

Analyzes:
  1. Full normalized determinant and direct integer binomial columns.
  2. The eps = 1 (m = 1) boundary: exact rank, kernel, degeneracy, and base-case pole.
  3. All singular prime characteristics p | 2*r*(2*r+1) for r = 1..12:
     exact rank over F_p(c, d, eps) (and concrete specializations), kernel dimension,
     kernel basis, and whether rank drop is genuine vs lifted by inhomogeneous terms.
  4. Inhomogeneous base case r = 1 (char 0 and singular primes p = 2, 3) and exact
     validity conditions for the generic char-0 recurrence for r = 1..12.

No hardcoded paths, zero assert statements, zero bare excepts.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import product
import json
from math import comb, factorial, gcd
from pathlib import Path
import sys
from typing import Any, Dict, List, Tuple

import sympy as sp


def check_eq(label: str, lhs: Any, rhs: Any, failures: List[str]) -> bool:
    """Explicit equality check without assert (identical under -B and -BO)."""
    if lhs != rhs:
        failures.append(f"MISMATCH [{label}]: lhs={lhs!r} != rhs={rhs!r}")
        return False
    return True


def check_true(label: str, cond: bool, detail: str, failures: List[str]) -> bool:
    """Explicit truth check without assert (identical under -B and -BO)."""
    if not cond:
        failures.append(f"FAILED [{label}]: {detail}")
        return False
    return True


def binomial_poly(x: sp.Expr, n: int) -> sp.Expr:
    return sp.expand(sp.prod(x - j for j in range(n)) / sp.Integer(factorial(n)))


def normalized_coeff(s: int, c: sp.Expr, d: sp.Expr, eps: sp.Expr) -> sp.Expr:
    """Coefficient of z^s in (1 + z)^c * (1 + eps*z)^d."""
    return sp.expand(
        sum(binomial_poly(c, s - j) * binomial_poly(d, j) * eps**j for j in range(s + 1))
    )


def det3_cols(a: List[Any], b: List[Any], c: List[Any]) -> Any:
    """Explicit Leibniz 3x3 determinant from column vectors."""
    return (
        a[0] * b[1] * c[2]
        + a[1] * b[2] * c[0]
        + a[2] * b[0] * c[1]
        - a[0] * b[2] * c[1]
        - a[2] * b[1] * c[0]
        - a[1] * b[0] * c[2]
    )


def orig_int_columns(c: int, d: int, w: int, m: int) -> List[List[int]]:
    """Direct integer binomial columns from (x + y)^c * (x + m*y)^d."""
    def coeff(s: int, cp: int, dp: int) -> int:
        total = 0
        for l_idx in range(max(0, s - cp), min(s, dp) + 1):
            total += comb(cp, s - l_idx) * comb(dp, l_idx) * (m ** (dp - l_idx))
        return total

    return [[coeff(s, cp, dp) for s in range(3)] for cp, dp in ((c, d), (c - w, d), (c, d - w))]


def norm_int_mod_p(s: int, c: int, d: int, eps: int, p: int) -> int:
    """Normalized U_s(c, d; eps) mod p using integer binomial coefficients (safe for p=2)."""
    total = 0
    for j in range(s + 1):
        total += comb(c, s - j) * comb(d, j) * (eps**j)
    return total % p


def rref_mod_p(rows: List[List[int]], p: int) -> Tuple[List[List[int]], List[int]]:
    """Reduced row echelon form over F_p. Returns (rref_matrix, pivot_cols)."""
    mat = [[v % p for v in row] for row in rows]
    nrows = len(mat)
    ncols = len(mat[0]) if nrows > 0 else 0
    pivot_cols: List[int] = []
    r_idx = 0
    for col in range(ncols):
        if r_idx >= nrows:
            break
        pivot_row = None
        for i in range(r_idx, nrows):
            if mat[i][col] % p != 0:
                pivot_row = i
                break
        if pivot_row is None:
            continue
        mat[r_idx], mat[pivot_row] = mat[pivot_row], mat[r_idx]
        inv = pow(mat[r_idx][col], p - 2, p)
        mat[r_idx] = [(v * inv) % p for v in mat[r_idx]]
        for i in range(nrows):
            if i != r_idx and mat[i][col] != 0:
                factor = mat[i][col]
                mat[i] = [(mat[i][j] - factor * mat[r_idx][j]) % p for j in range(ncols)]
        pivot_cols.append(col)
        r_idx += 1
    return mat, pivot_cols


def kernel_basis_mod_p(cols: List[List[int]], p: int) -> Tuple[int, List[List[int]]]:
    """Compute exact rank and kernel basis of matrix formed by column vectors over F_p."""
    nrows = len(cols[0])
    ncols = len(cols)
    rows = [[cols[j][i] % p for j in range(ncols)] for i in range(nrows)]
    rref, pivot_cols = rref_mod_p(rows, p)
    rank = len(pivot_cols)
    free_cols = [j for j in range(ncols) if j not in pivot_cols]
    basis: List[List[int]] = []
    for fcol in free_cols:
        vec = [0] * ncols
        vec[fcol] = 1
        for r_idx, pcol in enumerate(pivot_cols):
            vec[pcol] = (-rref[r_idx][fcol]) % p
        basis.append(vec)
    return rank, basis


def is_consistent_mod_p(cols: List[List[int]], rhs: List[int], p: int) -> bool:
    """Check whether M * x = rhs (mod p) has a solution."""
    nrows = len(cols[0])
    ncols = len(cols)
    aug = [[cols[j][i] % p for j in range(ncols)] + [rhs[i] % p] for i in range(nrows)]
    _, pivot_cols = rref_mod_p(aug, p)
    return ncols not in pivot_cols


def prime_factors(n: int) -> List[int]:
    n = abs(n)
    factors: List[int] = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors


def next_nondividing_prime(n: int) -> int:
    def is_prime(k: int) -> bool:
        if k < 2:
            return False
        d = 2
        while d * d <= k:
            if k % d == 0:
                return False
            d += 1
        return True

    p = 2
    while True:
        if is_prime(p) and (n % p != 0):
            return p
        p += 1


def symbolic_analysis(failures: List[str]) -> Dict[str, Any]:
    c, d, w, r, eps, x = sp.symbols("c d w r eps x")

    # Full normalized columns B = F(c,d), C = F(c-w,d), D_hat = F(c,d-w)
    B = [normalized_coeff(s, c, d, eps) for s in range(3)]
    C = [normalized_coeff(s, c - w, d, eps) for s in range(3)]
    D_hat = [normalized_coeff(s, c, d - w, eps) for s in range(3)]

    det_gen_w = sp.factor(det3_cols(B, C, D_hat))
    target_w = w**2 * (w + 1) * eps * (1 - eps) / sp.Integer(2)
    check_eq("det_general_w", sp.expand(det_gen_w - target_w), sp.Integer(0), failures)

    # Confirm c and d independence
    check_eq("d_det_w_dc", sp.simplify(sp.diff(det_gen_w, c)), sp.Integer(0), failures)
    check_eq("d_det_w_dd", sp.simplify(sp.diff(det_gen_w, d)), sp.Integer(0), failures)

    # Specialization w = 2*r
    Br = [sp.expand(e.subs(w, 2 * r)) for e in B]
    Cr = [sp.expand(e.subs(w, 2 * r)) for e in C]
    Dr = [sp.expand(e.subs(w, 2 * r)) for e in D_hat]
    det_w2r = sp.factor(det3_cols(Br, Cr, Dr))
    target_2r = 2 * r**2 * (2 * r + 1) * eps * (1 - eps)
    check_eq("det_w2r", sp.expand(det_w2r - target_2r), sp.Integer(0), failures)

    # Column reduction identity: (D_hat - B) - eps*(C - B) = [0, 0, w*(w+1)/2 * eps*(eps - 1)]^T
    col_rel = [sp.factor((D_hat[s] - B[s]) - eps * (C[s] - B[s])) for s in range(3)]
    expected_rel = [sp.Integer(0), sp.Integer(0), w * (w + 1) * eps * (eps - 1) / sp.Integer(2)]
    for s in range(3):
        check_eq(f"col_rel_row_{s}", sp.expand(col_rel[s] - expected_rel[s]), sp.Integer(0), failures)

    # Comparison with Wave 102 leading-term vectors V(x), W(c), V'(c)
    def sym_V(arg: sp.Expr) -> sp.Matrix:
        return sp.Matrix([1, arg, arg * (arg - 1) / sp.Integer(2)])

    W_c = sp.Matrix([0, 1, c])
    V_prime_c = sp.diff(sym_V(x), x).subs(x, c)
    det_norm_W = sp.factor(sp.Matrix.hstack(sym_V(c), sym_V(c - 2 * r), W_c).det())
    det_scaled_W = sp.factor(sp.Matrix.hstack(sym_V(c), sym_V(c - 2 * r), -2 * r * W_c).det())
    det_Vprime = sp.factor(sp.Matrix.hstack(sym_V(c), sym_V(c - 2 * r), V_prime_c).det())

    check_eq("det_w2r_eps1_coeff_matches_scaled", sp.simplify(sp.expand(det_w2r).coeff(eps, 1) - det_scaled_W), sp.Integer(0), failures)
    check_eq("det_norm_W", sp.simplify(det_norm_W - (-r * (2 * r + 1))), sp.Integer(0), failures)
    check_eq("det_scaled_W", sp.simplify(det_scaled_W - (2 * r**2 * (2 * r + 1))), sp.Integer(0), failures)
    check_eq("det_Vprime", sp.simplify(det_Vprime - (-2 * r**2)), sp.Integer(0), failures)

    # Verify (D_hat - B)/eps at eps = 0 equals -2*r*W(c)
    D_diff_leading = [sp.factor(sp.expand((Dr[s] - Br[s]) / eps).subs(eps, 0)) for s in range(3)]
    expected_D_lead = [sp.Integer(0), -2 * r, -2 * r * c]
    for s in range(3):
        check_eq(f"D_diff_leading_row_{s}", sp.expand(D_diff_leading[s] - expected_D_lead[s]), sp.Integer(0), failures)

    # eps = 1 boundary (m = 1): Vandermonde collapse F(c, d; 1) = V(c + d)
    B_e1 = [sp.simplify(e.subs(eps, 1)) for e in B]
    C_e1 = [sp.simplify(e.subs(eps, 1)) for e in C]
    D_e1 = [sp.simplify(e.subs(eps, 1)) for e in D_hat]
    V_cpd = [sp.expand(e) for e in sym_V(c + d)]
    V_cpdmw = [sp.expand(e) for e in sym_V(c + d - w)]
    for s in range(3):
        check_eq(f"eps1_B_eq_V_cpd_row_{s}", sp.expand(B_e1[s] - V_cpd[s]), sp.Integer(0), failures)
        check_eq(f"eps1_C_eq_V_cpdmw_row_{s}", sp.expand(C_e1[s] - V_cpdmw[s]), sp.Integer(0), failures)
        check_eq(f"eps1_D_eq_V_cpdmw_row_{s}", sp.expand(D_e1[s] - V_cpdmw[s]), sp.Integer(0), failures)
        check_eq(f"eps1_C_eq_D_row_{s}", sp.expand(C_e1[s] - D_e1[s]), sp.Integer(0), failures)

    M_eps1 = sp.Matrix.hstack(sp.Matrix(B_e1), sp.Matrix(C_e1), sp.Matrix(D_e1))
    check_eq("det_at_eps1_is_0", sp.simplify(M_eps1.det()), sp.Integer(0), failures)
    eps1_rank_Q = M_eps1.rank()
    check_eq("eps1_rank_over_Q", eps1_rank_Q, 2, failures)
    eps1_nullspace_Q = [[str(v) for v in vec] for vec in M_eps1.nullspace()]

    # Inhomogeneous base case r = 1 (w = 2): A = [U_2, U_3, U_4]
    A_vec = [normalized_coeff(s + 2, c, d, eps) for s in range(3)]
    B_r1 = [sp.expand(e.subs(w, 2)) for e in B]
    C_r1 = [sp.expand(e.subs(w, 2)) for e in C]
    D_r1 = [sp.expand(e.subs(w, 2)) for e in D_hat]
    neg_A = [-e for e in A_vec]

    det_r1 = sp.factor(det3_cols(B_r1, C_r1, D_r1))
    numer_b1 = sp.factor(det3_cols(neg_A, C_r1, D_r1))
    numer_c1 = sp.factor(det3_cols(B_r1, neg_A, D_r1))
    numer_d1 = sp.factor(det3_cols(B_r1, C_r1, neg_A))

    L_c = binomial_poly(c + 1, 4)
    L_cpd = binomial_poly(c + d + 1, 4)

    check_eq("det_r1", sp.expand(det_r1 - 6 * eps * (1 - eps)), sp.Integer(0), failures)
    check_eq("numer_d1_eps0", sp.expand(numer_d1.subs(eps, 0) - 6 * L_c), sp.Integer(0), failures)
    check_eq("numer_d1_eps1", sp.expand(numer_d1.subs(eps, 1) - 6 * L_cpd), sp.Integer(0), failures)
    check_eq("numer_b1_eps0", sp.expand(numer_b1.subs(eps, 0) - (-6 * L_c)), sp.Integer(0), failures)
    check_eq("numer_b1_eps1", sp.expand(numer_b1.subs(eps, 1)), sp.Integer(0), failures)
    check_eq("numer_c1_eps0", sp.expand(numer_c1.subs(eps, 0)), sp.Integer(0), failures)
    check_eq("numer_c1_eps1", sp.expand(numer_c1.subs(eps, 1) - (-6 * L_cpd)), sp.Integer(0), failures)

    # Leading-order (eps -> 0) solution for r = 1: b_1 = -L, c_1 = 0, d_1 = L
    # Note: numer_b1 + numer_d1 vanishes at eps = 0 -> S_1 = b_1(0) + d_1(0) = 0
    check_eq("r1_eps0_b1_plus_d1_eq_0", sp.expand(numer_b1.subs(eps, 0) + numer_d1.subs(eps, 0)), sp.Integer(0), failures)
    # Note: at eps = 1, b_1 and (c_1 + d_1) are coupled; numer_c1(1) = +6*C(c+d+1,4), numer_d1(1) = +6*C(c+d+1,4)
    # Wait: check sign of numer_c1 + numer_d1 at eps=1
    M_r1_eps1_aug = sp.Matrix.hstack(
        sp.Matrix([e.subs(eps, 1) for e in B_r1]),
        sp.Matrix([e.subs(eps, 1) for e in C_r1]),
        sp.Matrix([e.subs(eps, 1) for e in neg_A]),
    )
    det_aug_r1_eps1 = sp.factor(M_r1_eps1_aug.det())
    check_eq("det_aug_r1_eps1", sp.expand(det_aug_r1_eps1 - 6 * L_cpd), sp.Integer(0), failures)

    # Explicit Cramer ratios in char 0 (divisible by eps*(1-eps)?)
    # Check that numer_d1 has NO factor of (1-eps) generically (genuine pole at eps=1)
    check_true(
        "r1_d1_genuine_pole_at_eps1",
        sp.expand(numer_d1.subs(eps, 1)) != 0,
        "numer_d1(eps=1) must be nonzero generically",
        failures,
    )

    # Direct integer binomial matrix verification (no fractions)
    int_checks = 0
    for w0 in range(1, 13):
        for c0, d0 in product(range(w0, w0 + 4), repeat=2):
            for m0 in (-5, -3, -1, 1, 2, 3, 5):
                cols = orig_int_columns(c0, d0, w0, m0)
                det_val = det3_cols(*cols)
                expected_val = (w0 * w0 * (w0 + 1) // 2) * (m0 - 1) * (m0 ** (3 * d0 - w0 - 2))
                check_eq(f"orig_int,w={w0},c={c0},d={d0},m={m0}", det_val, expected_val, failures)
                int_checks += 1

    return {
        "vectors": {
            "U_s(c,d;eps)": "sum_{j=0}^s C(c, s-j) * C(d, j) * eps^j",
            "F(c,d;eps)": "[1, c + d*eps, C(c,2) + c*d*eps + C(d,2)*eps^2]",
            "B": "F(c, d; eps)",
            "C": "F(c - w, d; eps)",
            "D_hat": "F(c, d - w; eps)",
        },
        "determinants": {
            "det_general_w": str(det_gen_w),
            "det_w_eq_2r": str(det_w2r),
            "c_and_d_independent": True,
            "column_relation_(D_hat-B)-eps*(C-B)": [str(e) for e in col_rel],
            "D_diff_leading_at_eps0_w2r": [str(e) for e in D_diff_leading],
            "wave102_comparison": {
                "det([V(c), V(c-2r), W(c)])": str(det_norm_W),
                "det([V(c), V(c-2r), -2r*W(c)])": str(det_scaled_W),
                "det([V(c), V(c-2r), V'(c)])": str(det_Vprime),
                "matches_eps1_coeff_of_full_det": True,
            },
        },
        "eps_eq_1_boundary": {
            "slope_m": 1,
            "geometric_meaning": (
                "Degenerate slope collapse: (x+y)^c*(x+m*y)^d collapses to (x+y)^(c+d) "
                "by Vandermonde identity, making C = D_hat = V(c+d-w) identically."
            ),
            "B_at_eps1": [str(e) for e in B_e1],
            "C_at_eps1": [str(e) for e in C_e1],
            "D_hat_at_eps1": [str(e) for e in D_e1],
            "det_at_eps1": "0",
            "rank_over_Q": eps1_rank_Q,
            "kernel_dim_over_Q": 3 - eps1_rank_Q,
            "kernel_basis_over_Q": eps1_nullspace_Q,
            "admissible_or_degenerate": "DEGENERATE",
            "r1_inhomogeneous_consistency_over_Q": (
                "INCONSISTENT for all c+d >= 3: det([B, C, -A])|_{eps=1} = 6*C(c+d+1, 4) != 0, "
                "so -A(1) lies outside span(V(c+d), V(c+d-2))."
            ),
        },
        "base_case_r1_inhomogeneous": {
            "det_r1": str(det_r1),
            "numer_b1_eps0": str(sp.factor(numer_b1.subs(eps, 0))),
            "numer_c1_eps0": str(sp.factor(numer_c1.subs(eps, 0))),
            "numer_d1_eps0": str(sp.factor(numer_d1.subs(eps, 0))),
            "solution_leading_eps0": {"b1(0)": "-C(c+1, 4)", "c1(0)": "0", "d1(0)": "C(c+1, 4)"},
            "numer_b1_eps1": str(sp.factor(numer_b1.subs(eps, 1))),
            "numer_c1_eps1": str(sp.factor(numer_c1.subs(eps, 1))),
            "numer_d1_eps1": str(sp.factor(numer_d1.subs(eps, 1))),
            "pole_at_eps1": "Simple pole of residue proportional to 6*C(c+d+1, 4) for c+d >= 3.",
        },
        "integer_column_determinant_checks": int_checks,
    }


def analyze_singular_primes(failures: List[str]) -> Dict[str, Any]:
    """Analyze ALL singular primes p | 2*r*(2*r+1) for r = 1..12 over F_p."""
    r_entries: List[Dict[str, Any]] = []
    total_mod_checks = 0

    for r0 in range(1, 13):
        w0 = 2 * r0
        det_factor_int = 2 * (r0**2) * (2 * r0 + 1)
        primes = prime_factors(2 * r0 * (2 * r0 + 1))
        check_eq(f"primes_match_full_det,r={r0}", primes, prime_factors(det_factor_int), failures)
        check_eq(f"gcd(r,2r+1),r={r0}", gcd(r0, 2 * r0 + 1), 1, failures)

        prime_details: List[Dict[str, Any]] = []
        for p in primes:
            divides_r = (r0 % p == 0)
            divides_2rp1 = ((2 * r0 + 1) % p == 0)

            # Classify generic (c, d, eps) rank and kernel mod p
            if p == 2:
                expected_rank_gen = 2 if (r0 % 2 == 1) else 1
                expected_rank_eps1 = expected_rank_gen
                regime = "char_2_r_odd" if (r0 % 2 == 1) else "char_2_r_even"
                kernel_desc = (
                    "span{(eps^2 + 1, eps^2, 1)} mod 2 (dim 1)" if (r0 % 2 == 1)
                    else "{(x, y, z) : x + y + z = 0 mod 2} (dim 2)"
                )
                lifted_note = (
                    "Genuine rank drop (rank 2, dim(ker)=1) for all eps in F_2; "
                    "B, C, D_hat satisfy (D_hat-B) = eps^2*(C-B) mod 2."
                    if (r0 % 2 == 1)
                    else "Genuine rank-1 collapse: B = C = D_hat mod 2 identically in (c, d, eps); "
                    "dim(ker)=2; no higher-order eps term restores rank."
                )
            elif divides_r:
                expected_rank_gen = 1
                expected_rank_eps1 = 1
                regime = "odd_p_divides_r"
                kernel_desc = "{(x, y, z) : x + y + z = 0 mod p} (dim 2)"
                lifted_note = (
                    "Genuine rank-1 collapse: w = 2r = 0 mod p implies B = C = D_hat mod p "
                    "identically in (c, d, eps). Homogeneous kernel has dim 2."
                )
            else:
                expected_rank_gen = 2
                expected_rank_eps1 = 2
                regime = "odd_p_divides_2r_plus_1"
                kernel_desc = "span{(eps - 1, -eps, 1)} mod p (dim 1)"
                lifted_note = (
                    "Genuine rank drop (rank 2, dim(ker)=1): (D_hat - B) - eps*(C - B) = 0 mod p "
                    "identically in (c, d, eps). Only 2 independent equations remain for 3 unknowns."
                )

            # Verify numerically over concrete (c0, d0, eps0) grid mod p
            c_vals = [w0 + 1, w0 + 2, w0 + 3]
            d_vals = [w0 + 1, w0 + 2]
            eps_vals = list(range(p))  # includes eps = 0 and eps = 1
            ranks_seen: Dict[str, int] = {}
            sample_kernel_eps_ne01: List[int] = []
            sample_kernels_dim: List[int] = []
            r1_inhom_status: List[Dict[str, Any]] = []

            for c0 in c_vals:
                for d0 in d_vals:
                    for eps0 in eps_vals:
                        B_p = [norm_int_mod_p(s, c0, d0, eps0, p) for s in range(3)]
                        C_p = [norm_int_mod_p(s, c0 - w0, d0, eps0, p) for s in range(3)]
                        D_p = [norm_int_mod_p(s, c0, d0 - w0, eps0, p) for s in range(3)]
                        rk, kbasis = kernel_basis_mod_p([B_p, C_p, D_p], p)
                        ranks_seen[str(rk)] = ranks_seen.get(str(rk), 0) + 1
                        sample_kernels_dim.append(len(kbasis))
                        check_eq(f"rank,r={r0},p={p},c={c0},d={d0},eps={eps0}", rk, expected_rank_gen, failures)
                        check_eq(f"ker_dim,r={r0},p={p},c={c0},d={d0},eps={eps0}", len(kbasis), 3 - expected_rank_gen, failures)

                        # Verify determinant is 0 mod p
                        det_p = det3_cols(B_p, C_p, D_p) % p
                        check_eq(f"det0,r={r0},p={p},c={c0},d={d0},eps={eps0}", det_p, 0, failures)

                        # Verify exact symbolic kernel vector
                        if regime == "odd_p_divides_2r_plus_1":
                            test_vec = [(eps0 - 1) % p, (-eps0) % p, 1 % p]
                            for s in range(3):
                                val = (test_vec[0] * B_p[s] + test_vec[1] * C_p[s] + test_vec[2] * D_p[s]) % p
                                check_eq(f"ker_vec_2rp1,r={r0},p={p},eps={eps0},s={s}", val, 0, failures)
                            if not sample_kernel_eps_ne01 and eps0 not in (0, 1):
                                sample_kernel_eps_ne01 = test_vec
                        elif regime == "char_2_r_odd":
                            test_vec = [(eps0 * eps0 + 1) % 2, (eps0 * eps0) % 2, 1]
                            for s in range(3):
                                val = (test_vec[0] * B_p[s] + test_vec[1] * C_p[s] + test_vec[2] * D_p[s]) % 2
                                check_eq(f"ker_vec_p2_odd,r={r0},eps={eps0},s={s}", val, 0, failures)
                            if not sample_kernel_eps_ne01 and eps0 == 0:
                                sample_kernel_eps_ne01 = test_vec

                        # Check inhomogeneous base case r = 1: M * x = -A (mod p)
                        if r0 == 1 and c0 == 3 and d0 == 3:
                            A_p = [(-norm_int_mod_p(s + 2, c0, d0, eps0, p)) % p for s in range(3)]
                            consistent = is_consistent_mod_p([B_p, C_p, D_p], A_p, p)
                            r1_inhom_status.append(
                                {
                                    "c": c0,
                                    "d": d0,
                                    "eps": eps0,
                                    "consistent": consistent,
                                    "surviving_solution_count": (p ** (3 - rk)) if consistent else 0,
                                }
                            )
                        total_mod_checks += 1

            # Also check balanced families (c, d) = (2k, 2k) and (2k+1, 2k+1) for r=1 inhomogeneous
            r1_balanced_status: List[Dict[str, Any]] = []
            if r0 == 1:
                for k_val in (2, 3, 4):
                    for n_side in (2 * k_val, 2 * k_val + 1):
                        for eps0 in range(p):
                            B_p = [norm_int_mod_p(s, n_side, n_side, eps0, p) for s in range(3)]
                            C_p = [norm_int_mod_p(s, n_side - 2, n_side, eps0, p) for s in range(3)]
                            D_p = [norm_int_mod_p(s, n_side, n_side - 2, eps0, p) for s in range(3)]
                            rhs_p = [(-norm_int_mod_p(s + 2, n_side, n_side, eps0, p)) % p for s in range(3)]
                            rk, _ = kernel_basis_mod_p([B_p, C_p, D_p], p)
                            cons = is_consistent_mod_p([B_p, C_p, D_p], rhs_p, p)
                            r1_balanced_status.append(
                                {
                                    "k": k_val,
                                    "c": n_side,
                                    "d": n_side,
                                    "eps": eps0,
                                    "rank": rk,
                                    "consistent": cons,
                                    "surviving_solution_count": (p ** (3 - rk)) if cons else 0,
                                }
                            )

            # Check non-singular prime p_good (outside {2, p|r, p|2r+1})
            p_good = next_nondividing_prime(det_factor_int)
            good_eps = 2 if p_good > 2 else 0
            B_g = [norm_int_mod_p(s, w0 + 3, w0 + 1, good_eps, p_good) for s in range(3)]
            C_g = [norm_int_mod_p(s, 3, w0 + 1, good_eps, p_good) for s in range(3)]
            D_g = [norm_int_mod_p(s, w0 + 3, 1, good_eps, p_good) for s in range(3)]
            rk_good, _ = kernel_basis_mod_p([B_g, C_g, D_g], p_good)
            check_eq(f"nonsing_rank3,r={r0},p={p_good}", rk_good, 3, failures)

            entry: Dict[str, Any] = {
                "p": p,
                "regime": regime,
                "divides_r": divides_r,
                "divides_2r_plus_1": divides_2rp1,
                "exact_rank_mod_p": expected_rank_gen,
                "exact_rank_at_eps1_mod_p": expected_rank_eps1,
                "kernel_dim_mod_p": 3 - expected_rank_gen,
                "kernel_description": kernel_desc,
                "ranks_seen_across_grid": ranks_seen,
                "higher_order_or_inhomogeneous_note": lifted_note,
                "first_nonsingular_prime": p_good,
                "first_nonsingular_prime_rank": rk_good,
            }
            if sample_kernel_eps_ne01:
                entry["sample_kernel_vector"] = sample_kernel_eps_ne01
            if r0 == 1:
                entry["r1_inhom_sample_c3_d3"] = r1_inhom_status
                entry["r1_balanced_families_k2_to_4"] = r1_balanced_status
            prime_details.append(entry)

        # Generic recurrence validity conditions at step r0
        recurrence_excluded_primes = prime_factors(factorial(r0))
        all_step_excluded_primes = sorted(set(primes) | set(recurrence_excluded_primes))
        r_entries.append(
            {
                "r": r0,
                "w": w0,
                "det_factor_int": det_factor_int,
                "singular_primes_2r_2rp1": primes,
                "recurrence_factorial_primes_div_r_fact": recurrence_excluded_primes,
                "combined_excluded_primes_through_step_r": all_step_excluded_primes,
                "prime_analyses": prime_details,
            }
        )

    return {
        "r_range": "1..12",
        "total_mod_p_grid_checks": total_mod_checks,
        "entries": r_entries,
    }


def verify_generic_recurrence(failures: List[str]) -> Dict[str, Any]:
    """Verify inhomogeneous base case r=1 and char-0 recurrence for r=1..12 (k=2..12)."""
    rec_checks = 0
    terminal_checks = 0
    sample_values: List[Dict[str, Any]] = []

    for k in range(2, 13):
        for n in (2 * k, 2 * k + 1):
            L = comb(n + 1, 4)
            b = [Fraction(1)]
            d_seq = [Fraction(1)]
            for r0 in range(1, k + 1):
                if r0 == 1:
                    d_r = Fraction(L)
                    b_r = Fraction(-L)
                else:
                    d_r = -sum((r0 - j) * b[j] * d_seq[r0 - j] for j in range(1, r0)) / r0
                    b_r = -d_r - sum(b[j] * d_seq[r0 - j] for j in range(1, r0))
                expected_d = Fraction(L**r0, factorial(r0))
                expected_b = Fraction((-L) ** r0, factorial(r0))
                check_eq(f"rec_d,k={k},n={n},r={r0}", d_r, expected_d, failures)
                check_eq(f"rec_b,k={k},n={n},r={r0}", b_r, expected_b, failures)
                d_seq.append(d_r)
                b.append(b_r)
                rec_checks += 1

            # Terminal obstruction at r = k + 1
            T1 = sum((-2 * (k + 1 - j)) * b[j] * d_seq[k + 1 - j] for j in range(1, k + 1))
            expected_neg_T1 = Fraction(-2 * (L ** (k + 1)), factorial(k))
            check_eq(f"terminal,k={k},n={n}", -T1, expected_neg_T1, failures)
            check_true(f"terminal_nonzero,k={k},n={n}", T1 != 0, "terminal coeff must be nonzero", failures)
            terminal_checks += 1

            if k in (2, 3, 4) and n == 2 * k:
                sample_values.append(
                    {
                        "k": k,
                        "c_eq_d_eq_n": n,
                        "L_eq_C(n+1,4)": L,
                        "d_seq_1_to_k": [str(x) for x in d_seq[1:]],
                        "b_seq_1_to_k": [str(x) for x in b[1:]],
                        "terminal_neg_T1_at_k_plus_1": str(-T1),
                    }
                )

    return {
        "k_range": "2..12",
        "recurrence_checks": rec_checks,
        "terminal_checks": terminal_checks,
        "conditions_for_generic_char0_recurrence": [
            "1. Field characteristic char(K) = 0, or char(K) = p > k and p not dividing 2*(2r+1) for all r = 1..k (so both r! and the 3x3 determinant factor 2*r^2*(2r+1) are invertible).",
            "2. Formal parameter eps = m^{-1} is indeterminate (or finite slope satisfies m != 0 and m != 1, i.e., eps not in {0, 1}).",
            "3. Base case r = 1 inhomogeneous gauge A_2 = 1 holds, giving d_1(0) = L = C(c+1, 4), b_1(0) = -L, c_1(0) = 0, with c = d >= 3 so L != 0.",
            "4. Translation-normalized h_1 = 0, reciprocal A/B degree-3 model, and finite polynomial C/D model hold (as scoped in ALLK_REVIEW.md; finite-characteristic transfer remains separate).",
            "5. At terminal weight r = k + 1, the obstruction coefficient is -2*L^{k+1}/k!, which is nonzero in char 0 for all k >= 2 (and mod p iff p does not divide 2*L, while remaining strictly invertible through step k).",
        ],
        "sample_balanced_families": sample_values,
    }


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Portable Wave 103 Track 4 All-k full determinant and singular-loci verifier."
    )
    parser.add_argument(
        "--out",
        type=str,
        default=None,
        help="Optional output path for the JSON report (parent dirs created automatically). Prints JSON to stdout if omitted.",
    )
    args = parser.parse_args(argv)

    failures: List[str] = []
    sym_res = symbolic_analysis(failures)
    sing_res = analyze_singular_primes(failures)
    rec_res = verify_generic_recurrence(failures)

    report: Dict[str, Any] = {
        "task": "Wave 103 Track 4: Issue #4 All-k Full Determinant (1-eps) & Singular Loci Closure",
        "scope": (
            "Exact original normalized 3x3 binomial columns, eps=1 boundary analysis, "
            "all singular primes p | 2*r*(2*r+1) for r=1..12 over F_p, and conditional "
            "char-0 recurrence verification. Not a finite-field covering exclusion."
        ),
        "python_version": sys.version,
        "sympy_version": sp.__version__,
        "optimize_flag": sys.flags.optimize,
        "symbolic_and_integer_verification": sym_res,
        "singular_primes_r1_to_r12": sing_res,
        "generic_recurrence_verification": rec_res,
        "failure_count": len(failures),
        "failures": failures,
        "status": "PASS" if not failures else "FAIL",
    }

    payload = json.dumps(report, indent=2) + "\n"
    if args.out is not None:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(payload, encoding="utf-8")
        print(
            f"status={report['status']} optimize={sys.flags.optimize} "
            f"failures={len(failures)} "
            f"int_checks={sym_res['integer_column_determinant_checks']} "
            f"mod_checks={sing_res['total_mod_p_grid_checks']} "
            f"rec_checks={rec_res['recurrence_checks']} "
            f"terminal_checks={rec_res['terminal_checks']} "
            f"out={out_path}"
        )
    else:
        sys.stdout.write(payload)

    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
