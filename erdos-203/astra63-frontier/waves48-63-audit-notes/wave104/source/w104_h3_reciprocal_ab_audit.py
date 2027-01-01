#!/usr/bin/env python3
"""Wave 104 Track 4: Issue #4 H3 Original Reciprocal A/B Model Audit.

Directly analyzes and compares:
  1. The original reciprocal A/B complete homogeneous Lagrange moment model
     A(t) = prod_{x in A} (1 - x*t)^{-1} = sum_{k>=0} h_k(A) t^k
     B(t) = prod_{y in B} (1 - y*t)^{-1} = sum_{k>=0} h_k(B) t^k
     C(t) = prod_{u in C} (1 - u*t)      = sum_{j=0}^c (-1)^j e_j(C) t^j
     D(t) = prod_{v in D} (1 - v*t)      = sum_{j=0}^d (-1)^j e_j(D) t^j
     where A_k, B_k satisfy order-alpha / order-beta linear recurrences
     (e_j(A) = 0 for j > alpha, e_j(B) = 0 for j > beta), NOT A_k = 0 / B_k = 0.
  2. The Wave 103 truncated non-reciprocal proxy:
     act_k = [alpha >= k, beta >= k, c >= k, d >= k],
     which falsely sets A_k = 0 for k > alpha and B_k = 0 for k > beta.
  3. Exact verification of the historical q=13, m=2, (4, 11, 7, 6) local cover
     witness (A6 = 7 mod 13, A8 = 3, A12 = 1, A14 = 5, B12 = 1, B14 = 3).
  4. Normalized 3x3 minor rank / determinant / augmented consistency audit over
     Q and F_p for p in {5, 7, 11, 13, 17, 19, 23, 29, 31} and k = 2..6.

Governance note:
  All finite-field F_p results are strictly local diagnostics. They do NOT
  establish global Issue #4 closure or actual-prime covering elimination.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple

PRIMES: Tuple[int, ...] = (5, 7, 11, 13, 17, 19, 23, 29, 31)
K_VALUES: Tuple[int, ...] = (2, 3, 4, 5, 6)

# Concrete balanced and benchmark tuples (alpha, beta, c, d)
BENCHMARK_TUPLES: Tuple[Tuple[int, int, int, int], ...] = (
    (4, 11, 7, 6),   # Historical q=13, m=2 local cover witness
    (2, 2, 2, 2),    # Balanced small tuple (k=2 active; k>2 truncated in proxy)
    (3, 3, 3, 3),    # Balanced tuple (k<=3 active; k>3 truncated in proxy)
    (4, 4, 4, 4),    # Balanced tuple (k<=4 active; k>4 truncated in proxy)
    (5, 5, 5, 5),    # Balanced tuple (k<=5 active; k>5 truncated in proxy)
    (3, 5, 4, 4),    # Asymmetric A/B, balanced C/D
    (4, 6, 5, 5),    # Asymmetric A/B, balanced C/D
)


# ---------------------------------------------------------------------------
# Exact polynomial / power-series arithmetic over F_p and Q
# ---------------------------------------------------------------------------

def poly_mul_mod(p1: Sequence[int], p2: Sequence[int], mod: int, deg: int) -> List[int]:
    """Multiply two polynomials modulo `mod`, truncated to degree `deg`."""
    res = [0] * (deg + 1)
    n1 = min(len(p1), deg + 1)
    for i in range(n1):
        a = p1[i] % mod
        if a == 0:
            continue
        limit = min(len(p2), deg + 1 - i)
        for j in range(limit):
            res[i + j] = (res[i + j] + a * (p2[j] % mod)) % mod
    return res


def poly_inv_mod(p: Sequence[int], mod: int, deg: int) -> List[int]:
    """Invert formal power series p(t) mod (mod, t^{deg+1})."""
    if p[0] % mod == 0:
        raise ValueError("Constant term is zero modulo p; series is not invertible.")
    inv = [0] * (deg + 1)
    inv0 = pow(p[0] % mod, -1, mod)
    inv[0] = inv0
    for k in range(1, deg + 1):
        s = 0
        limit = min(len(p), k + 1)
        for i in range(1, limit):
            s = (s + (p[i] % mod) * inv[k - i]) % mod
        inv[k] = (-s * inv0) % mod
    return inv


def prod_linear_mod(elements: Sequence[int], mod: int, deg: int, sign: int = -1) -> List[int]:
    """Compute prod_{s in elements} (1 + sign*s*t) mod (mod, t^{deg+1})."""
    res = [1] + [0] * deg
    for s in elements:
        res = poly_mul_mod(res, [1, (sign * s) % mod], mod, deg)
    return res


def complete_homogeneous_mod(elements: Sequence[int], mod: int, deg: int) -> List[int]:
    """Compute h_k(elements) = [t^k] prod_{s in elements} (1 - s*t)^{-1} mod p."""
    denom = prod_linear_mod(elements, mod, deg, sign=-1)
    return poly_inv_mod(denom, mod, deg)


def elementary_signed_mod(elements: Sequence[int], mod: int, deg: int) -> List[int]:
    """Compute (-1)^k e_k(elements) = [t^k] prod_{s in elements} (1 - s*t) mod p."""
    return prod_linear_mod(elements, mod, deg, sign=-1)


# ---------------------------------------------------------------------------
# Exact linear algebra over Q (Fraction) and F_p
# ---------------------------------------------------------------------------

def rref_rank_mod(matrix: Sequence[Sequence[int]], mod: int) -> Tuple[int, List[int]]:
    """Compute rank and pivot columns of a matrix over F_p via Gauss-Jordan."""
    if not matrix or not matrix[0]:
        return 0, []
    rows = [[val % mod for val in row] for row in matrix]
    nrows = len(rows)
    ncols = len(rows[0])
    pivots: List[int] = []
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        pivot_row = -1
        for i in range(r, nrows):
            if rows[i][c] != 0:
                pivot_row = i
                break
        if pivot_row == -1:
            continue
        rows[r], rows[pivot_row] = rows[pivot_row], rows[r]
        inv_p = pow(rows[r][c], -1, mod)
        rows[r] = [(v * inv_p) % mod for v in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [(rows[i][j] - factor * rows[r][j]) % mod for j in range(ncols)]
        pivots.append(c)
        r += 1
    return r, pivots


def rref_rank_q(matrix: Sequence[Sequence[Fraction]]) -> Tuple[int, List[int]]:
    """Compute exact rank and pivot columns of a matrix over Q."""
    if not matrix or not matrix[0]:
        return 0, []
    rows = [[Fraction(val) for val in row] for row in matrix]
    nrows = len(rows)
    ncols = len(rows[0])
    pivots: List[int] = []
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        pivot_row = -1
        for i in range(r, nrows):
            if rows[i][c] != 0:
                pivot_row = i
                break
        if pivot_row == -1:
            continue
        rows[r], rows[pivot_row] = rows[pivot_row], rows[r]
        pv = rows[r][c]
        rows[r] = [v / pv for v in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [rows[i][j] - factor * rows[r][j] for j in range(ncols)]
        pivots.append(c)
        r += 1
    return r, pivots


def det_3x3_mod(mat: Sequence[Sequence[int]], mod: int) -> int:
    """Exact 3x3 determinant modulo `mod`."""
    a, b, c = mat[0]
    d, e, f = mat[1]
    g, h, i = mat[2]
    return (a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)) % mod


def det_3x3_q(mat: Sequence[Sequence[Fraction]]) -> Fraction:
    """Exact 3x3 determinant over Q."""
    a, b, c = mat[0]
    d, e, f = mat[1]
    g, h, i = mat[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def comb_int(n: int, k: int) -> int:
    """Exact binomial coefficient C(n, k) for integers."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


# ---------------------------------------------------------------------------
# Part 1: Historical q=13, m=2, (4, 11, 7, 6) reciprocal witness verification
# ---------------------------------------------------------------------------

def audit_q13_witness() -> Dict[str, object]:
    """Reproduce exact q=13, m=2, (4, 11, 7, 6) local cover witness."""
    q = 13
    m = 2
    a_set = [1, 2, 11, 12]
    b_set = [x for x in range(q) if x not in (6, 7)]
    c_set = [0, 1, 2, 6, 7, 11, 12]
    d_set = [4, 5, 6, 7, 8, 9]

    c_lookup = set(c_set)
    d_lookup = set(d_set)
    uncovered = [
        (x, y)
        for x in a_set
        for y in b_set
        if (x + y) % q not in c_lookup and (x + m * y) % q not in d_lookup
    ]

    max_w = 15
    h_a = complete_homogeneous_mod(a_set, q, max_w)
    h_b = complete_homogeneous_mod(b_set, q, max_w)
    e_a = elementary_signed_mod(a_set, q, max_w)
    e_b = elementary_signed_mod(b_set, q, max_w)
    e_c = elementary_signed_mod(c_set, q, max_w)
    e_d = elementary_signed_mod(d_set, q, max_w)

    alpha, beta, c_len, d_len = len(a_set), len(b_set), len(c_set), len(d_set)

    # Verify reciprocal recurrence: sum_{j=0}^{min(w, len)} e_j * h_{w-j} == 0 for w >= 1
    recurrence_residuals_a = []
    recurrence_residuals_b = []
    for w in range(1, max_w + 1):
        res_a = sum(e_a[j] * h_a[w - j] for j in range(min(w, alpha) + 1)) % q
        res_b = sum(e_b[j] * h_b[w - j] for j in range(min(w, beta) + 1)) % q
        recurrence_residuals_a.append(res_a)
        recurrence_residuals_b.append(res_b)

    weight_rows = []
    falsely_truncated_weights = []
    for w in range(1, max_w + 1):
        vec = [h_a[w], h_b[w], e_c[w], e_d[w]]
        falsely_inactive = []
        if w > alpha and h_a[w] != 0:
            falsely_inactive.append("A")
        if w > beta and h_b[w] != 0:
            falsely_inactive.append("B")
        if falsely_inactive:
            falsely_truncated_weights.append({"w": w, "vec": vec, "falsely_inactive": falsely_inactive})
        weight_rows.append(
            {
                "w": w,
                "reciprocal_vec_ABCD": vec,
                "proxy_active_mask": [alpha >= w, beta >= w, c_len >= w, d_len >= w],
                "falsely_inactive_AB": falsely_inactive,
            }
        )

    # Check finite polynomial truncation of C and D holds identically
    c_tail_zero = all(e_c[w] == 0 for w in range(c_len + 1, max_w + 1))
    d_tail_zero = all(e_d[w] == 0 for w in range(d_len + 1, max_w + 1))
    # Check that A, B tails do NOT vanish
    a_tail_nonzero = any(h_a[w] != 0 for w in range(alpha + 1, max_w + 1))
    b_tail_nonzero = any(h_b[w] != 0 for w in range(beta + 1, max_w + 1))

    return {
        "q": q,
        "m": m,
        "tuple": [alpha, beta, c_len, d_len],
        "A_size": alpha,
        "B_size": beta,
        "C_size": c_len,
        "D_size": d_len,
        "uncovered_count": len(uncovered),
        "A_points": a_set,
        "B_size_verified": len(b_set),
        "C_points": c_set,
        "D_points": d_set,
        "A6_actual": h_a[6],
        "A8_actual": h_a[8],
        "A12_actual": h_a[12],
        "B12_actual": h_b[12],
        "A14_actual": h_a[14],
        "B14_actual": h_b[14],
        "recurrence_a_all_zero": all(x == 0 for x in recurrence_residuals_a),
        "recurrence_b_all_zero": all(x == 0 for x in recurrence_residuals_b),
        "c_polynomial_tail_zero": c_tail_zero,
        "d_polynomial_tail_zero": d_tail_zero,
        "a_reciprocal_tail_nonzero": a_tail_nonzero,
        "b_reciprocal_tail_nonzero": b_tail_nonzero,
        "falsely_truncated_weights": falsely_truncated_weights,
        "weight_rows": weight_rows,
    }


# ---------------------------------------------------------------------------
# Part 2: Exact Reciprocal vs Truncated-Proxy Active-Slot Space Comparison
# ---------------------------------------------------------------------------

def compare_reciprocal_vs_truncated_spaces(
    tuples: Sequence[Tuple[int, int, int, int]],
    k_values: Sequence[int],
    primes: Sequence[int],
) -> Dict[str, object]:
    """Compare free-variable dimensions and linear-system ranks for:
      - Original reciprocal A/B model: A_j, B_j remain LIVE for all j >= 1
        (governed by order-alpha / order-beta recurrences), while C_j = 0 for j > c
        and D_j = 0 for j > d.
      - Wave 103 truncated proxy: act_j = [alpha >= j, beta >= j, c >= j, d >= j],
        falsely forcing A_j = 0 for j > alpha and B_j = 0 for j > beta.
    """
    records = []
    for alpha, beta, c_len, d_len in tuples:
        for k in k_values:
            # At weight k, the moment variables are (A_k, B_k, C_k, D_k)
            recip_active = [True, True, c_len >= k, d_len >= k]
            proxy_active = [alpha >= k, beta >= k, c_len >= k, d_len >= k]
            missing_ab_slots = [
                name
                for name, ra, pa in zip(("A", "B"), recip_active[:2], proxy_active[:2])
                if ra and not pa
            ]

            # Build linearized weight-k constraint row for a homogeneous relation
            # u_A * A_k + u_B * B_k + u_C * C_k + u_D * D_k = rhs_k
            # using generic nonzero coefficients [1, 1, 1, 1] restricted to active slots.
            # This measures the exact difference in admissible linear DOF at weight k.
            recip_active_count = sum(1 for flag in recip_active if flag)
            proxy_active_count = sum(1 for flag in proxy_active if flag)

            # Across weights 1..k, compare total free parameters in (A,B,C,D):
            # - Reciprocal model: A_1..A_k come from (e_1(A)..e_min(k,alpha)(A)),
            #   so the independent parameter count in A is min(k, alpha), NOT zero for j>alpha;
            #   moreover the coordinate A_j itself is NONZERO for j > alpha.
            # - Cumulative truncated proxy erroneously drops A_j, B_j terms from the
            #   weight-j equations whenever j > alpha or j > beta.
            recip_coord_count = 2 * k + min(k, c_len) + min(k, d_len)
            proxy_coord_count = min(k, alpha) + min(k, beta) + min(k, c_len) + min(k, d_len)
            truncated_moment_coords = recip_coord_count - proxy_coord_count

            # Check whether the exact reciprocal moment h_k of a concrete symmetric
            # test set of size alpha actually vanishes mod p (to confirm non-degeneracy)
            # Test set A_test = {1, -1, 2, -2, ...} mod p when p > 2*alpha
            prime_witnesses = {}
            for p in primes:
                if p > alpha and p > beta:
                    a_test = []
                    x = 1
                    while len(a_test) < alpha and x < p:
                        a_test.append(x)
                        if len(a_test) < alpha and (p - x) % p != x:
                            a_test.append((p - x) % p)
                        x += 1
                    h_a_test = complete_homogeneous_mod(a_test, p, k)
                    e_a_test = elementary_signed_mod(a_test, p, k)
                    prime_witnesses[str(p)] = {
                        "h_k_A_test": h_a_test[k],
                        "proxy_e_k_A_test": e_a_test[k],
                        "differs": h_a_test[k] != e_a_test[k],
                        "h_k_nonzero_when_proxy_zero": (k > alpha and h_a_test[k] != 0),
                    }

            records.append(
                {
                    "tuple": [alpha, beta, c_len, d_len],
                    "k": k,
                    "recip_active_at_k": recip_active,
                    "proxy_active_at_k": proxy_active,
                    "missing_AB_slots_at_k": missing_ab_slots,
                    "recip_active_count_at_k": recip_active_count,
                    "proxy_active_count_at_k": proxy_active_count,
                    "cumulative_recip_moment_coords": recip_coord_count,
                    "cumulative_proxy_moment_coords": proxy_coord_count,
                    "falsely_truncated_moment_coords": truncated_moment_coords,
                    "prime_witnesses": prime_witnesses,
                }
            )

    summary = {
        "total_tuple_k_cases": len(records),
        "cases_with_missing_AB_at_k": sum(1 for rec in records if rec["missing_AB_slots_at_k"]),
        "cases_with_cumulative_truncation": sum(
            1 for rec in records if rec["falsely_truncated_moment_coords"] > 0
        ),
    }
    return {"summary": summary, "records": records}


# ---------------------------------------------------------------------------
# Part 3: Normalized 3x3 Minor & Augmented System over Q and F_p
# ---------------------------------------------------------------------------

def normalized_f_vec_int(c: int, d: int, eps: int) -> List[int]:
    """First three coefficients of (1+z)^c (1+eps*z)^d as exact integers."""
    return [
        1,
        c + d * eps,
        comb_int(c, 2) + c * d * eps + comb_int(d, 2) * eps * eps,
    ]


def normalized_f_vec_q(c: int, d: int, eps: Fraction) -> List[Fraction]:
    """First three coefficients of (1+z)^c (1+eps*z)^d over Q."""
    return [
        Fraction(1),
        Fraction(c) + Fraction(d) * eps,
        Fraction(comb_int(c, 2)) + Fraction(c * d) * eps + Fraction(comb_int(d, 2)) * eps * eps,
    ]


def audit_normalized_minor_and_singular(
    k_values: Sequence[int],
    primes: Sequence[int],
) -> Dict[str, object]:
    """Audit the normalized 3x3 minor det(B, C, D) = 2 r^2 (2r+1) eps (1-eps)
    and the eps=1 augmented system over Q and F_p.
    """
    records = []
    # Map k to r = 1..3 (w = 2r) and balanced c = d >= w
    for k in k_values:
        r = max(1, k // 2)
        w = 2 * r
        c_val = max(w, k + 1)
        d_val = max(w, k + 1)

        # Over Q at generic eps = 2 (eps != 0, 1) and singular eps = 1
        b_q = normalized_f_vec_q(c_val, d_val, Fraction(2))
        c_q = normalized_f_vec_q(c_val - w, d_val, Fraction(2))
        d_q = normalized_f_vec_q(c_val, d_val - w, Fraction(2))
        mat_q = [[b_q[i], c_q[i], d_q[i]] for i in range(3)]
        det_q_val = det_3x3_q(mat_q)
        det_q_formula = Fraction(2 * r * r * (2 * r + 1) * 2 * (1 - 2))
        rank_q_generic, _ = rref_rank_q(mat_q)

        # Over Q at eps = 1 (singular): det = 0, rank = 2
        b_s = normalized_f_vec_q(c_val, d_val, Fraction(1))
        c_s = normalized_f_vec_q(c_val - w, d_val, Fraction(1))
        d_s = normalized_f_vec_q(c_val, d_val - w, Fraction(1))
        mat_s = [[b_s[i], c_s[i], d_s[i]] for i in range(3)]
        rank_q_eps1, _ = rref_rank_q(mat_s)

        # Augmented determinant formula at eps=1, r=1: 6 * C(N+1, 4) where N = c+d
        n_sum = c_val + d_val
        aug_det_formula_int = 6 * comb_int(n_sum + 1, 4)

        prime_results = {}
        for p in primes:
            # Generic eps = 2 mod p
            eps_gen = 2 % p
            b_m = normalized_f_vec_int(c_val, d_val, eps_gen)
            c_m = normalized_f_vec_int(c_val - w, d_val, eps_gen)
            d_m = normalized_f_vec_int(c_val, d_val - w, eps_gen)
            mat_m = [[b_m[i] % p, c_m[i] % p, d_m[i] % p] for i in range(3)]
            det_m = det_3x3_mod(mat_m, p)
            det_formula_m = (2 * r * r * (2 * r + 1) * eps_gen * (1 - eps_gen)) % p
            rank_m, _ = rref_rank_mod(mat_m, p)

            # Classify rank drop mechanism
            if r % p == 0:
                mechanism = "p_divides_r_collapse_rank1"
            elif (2 * r + 1) % p == 0:
                mechanism = "p_divides_2r_plus_1_rank2"
            else:
                mechanism = "full_rank3_generic_eps2"

            # Singular eps = 1 mod p check
            b_1 = normalized_f_vec_int(c_val, d_val, 1)
            c_1 = normalized_f_vec_int(c_val - w, d_val, 1)
            d_1 = normalized_f_vec_int(c_val, d_val - w, 1)
            mat_1 = [[b_1[i] % p, c_1[i] % p, d_1[i] % p] for i in range(3)]
            rank_eps1, _ = rref_rank_mod(mat_1, p)

            prime_results[str(p)] = {
                "det_mod_p_eps2": det_m,
                "det_formula_matches": det_m == det_formula_m,
                "rank_mod_p_eps2": rank_m,
                "rank_drop_mechanism": mechanism,
                "rank_mod_p_eps1": rank_eps1,
                "aug_det_6_binom_N1_4_mod_p": aug_det_formula_int % p,
                "aug_det_zero_mod_p": (aug_det_formula_int % p) == 0,
            }

        records.append(
            {
                "k": k,
                "r": r,
                "w": w,
                "c": c_val,
                "d": d_val,
                "N_c_plus_d": n_sum,
                "det_Q_eps2": str(det_q_val),
                "det_Q_formula_matches": det_q_val == det_q_formula,
                "rank_Q_eps2": rank_q_generic,
                "rank_Q_eps1": rank_q_eps1,
                "aug_det_6_binom_N1_4_Q": aug_det_formula_int,
                "by_prime": prime_results,
            }
        )

    return {"records": records}


# ---------------------------------------------------------------------------
# Part 4: Concrete Reciprocal-vs-Truncated Moment System for Balanced Tuples
# ---------------------------------------------------------------------------

def audit_balanced_reciprocal_recurrence_system(
    k_values: Sequence[int],
    primes: Sequence[int],
) -> Dict[str, object]:
    """Build and solve the exact linear recurrence relation linking h_1..h_k
    to e_1..e_alpha (reciprocal A/B model) vs truncating h_j = 0 for j > alpha.

    For a given (alpha, k) with k > alpha, the generating-function relation
        (1 + e_1 t + ... + e_alpha t^alpha) * (1 + h_1 t + ... + h_k t^k) = 1
    determines h_{alpha+1}, ..., h_k uniquely as nonzero polynomials in
    (e_1, ..., e_alpha). Setting h_j = 0 for j > alpha (the W103 proxy) imposes
    EXTRA over-constrained equations that do NOT hold for genuine reciprocal A/B.
    """
    cases = []
    for alpha in (2, 3, 4):
        for k in k_values:
            # Count equations & unknowns in the recurrence system
            num_h = k
            num_e = min(k, alpha)
            # Reciprocal system: k equations (weights 1..k), k+alpha unknowns (e_1..e_alpha, h_1..h_k)
            # Wait: for fixed e_1..e_alpha, h_1..h_k are uniquely determined => dof = num_e
            recip_dof = num_e
            # Truncated proxy additionally forces h_j = 0 for j = alpha+1..k
            extra_false_constraints = max(0, k - alpha)

            # Check concrete specialization e = (0, 1, 0, ..., 0) (corresponding to
            # symmetric pairs like {a, -a}) over Q and F_p
            # Recurrence: h_j = -sum_{i=1}^{min(j,alpha)} e_i h_{j-i}
            e_vec_q = [Fraction(1)] + [Fraction(0)] * alpha
            if alpha >= 2:
                e_vec_q[2] = Fraction(-1)  # (1 - t^2) => h_{2m} = 1, h_{2m+1} = 0
            h_vec_q = [Fraction(1)] + [Fraction(0)] * k
            for j in range(1, k + 1):
                s = Fraction(0)
                for i in range(1, min(j, alpha) + 1):
                    s += e_vec_q[i] * h_vec_q[j - i]
                h_vec_q[j] = -s

            false_zero_violations_q = [j for j in range(alpha + 1, k + 1) if h_vec_q[j] != 0]

            prime_violations = {}
            for p in primes:
                h_vec_p = [int(val) % p for val in h_vec_q]
                viols = [j for j in range(alpha + 1, k + 1) if h_vec_p[j] != 0]
                prime_violations[str(p)] = {
                    "h_values": h_vec_p[1:],
                    "false_zero_violations": viols,
                    "proxy_inconsistent_with_true_reciprocal": len(viols) > 0,
                }

            cases.append(
                {
                    "alpha": alpha,
                    "k": k,
                    "reciprocal_dof": recip_dof,
                    "extra_false_zero_constraints_in_proxy": extra_false_constraints,
                    "h_values_Q": [str(val) for val in h_vec_q[1:]],
                    "false_zero_violations_Q": false_zero_violations_q,
                    "proxy_inconsistent_with_true_reciprocal_Q": len(false_zero_violations_q) > 0,
                    "by_prime": prime_violations,
                }
            )

    return {
        "total_cases": len(cases),
        "cases_where_proxy_contradicts_reciprocal_Q": sum(
            1 for item in cases if item["proxy_inconsistent_with_true_reciprocal_Q"]
        ),
        "cases": cases,
    }


def run_audit() -> Dict[str, object]:
    """Execute full Wave 104 Track 4 audit and return structured JSON payload."""
    return {
        "track": "Wave 104 Track 4 - Issue #4 H3 Original Reciprocal A/B Model Audit",
        "governance": {
            "issue_4_status": "OPEN",
            "local_fq_only": True,
            "global_closure_claimed": False,
            "note": (
                "Finite-field rank drops, determinant zeros, and truncated-proxy "
                "inconsistencies are strictly local diagnostics. They do NOT close "
                "Issue #4 or eliminate actual prime local covers."
            ),
        },
        "parameters": {
            "primes": list(PRIMES),
            "k_values": list(K_VALUES),
            "benchmark_tuples": [list(t) for t in BENCHMARK_TUPLES],
        },
        "q13_m2_witness_audit": audit_q13_witness(),
        "reciprocal_vs_truncated_space_comparison": compare_reciprocal_vs_truncated_spaces(
            BENCHMARK_TUPLES, K_VALUES, PRIMES
        ),
        "normalized_minor_and_singular_audit": audit_normalized_minor_and_singular(
            K_VALUES, PRIMES
        ),
        "reciprocal_recurrence_violation_audit": audit_balanced_reciprocal_recurrence_system(
            K_VALUES, PRIMES
        ),
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Audit the original reciprocal A/B model vs truncated proxy for H3 (Issue #4)."
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional output path for JSON results (prints summary to stdout).",
    )
    args = parser.parse_args(argv)

    result = run_audit()
    payload = json.dumps(result, indent=2)

    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(payload + "\n")
    else:
        sys.stdout.write(payload + "\n")

    # Compact summary to stderr when writing file so stdout stays clean
    if args.out:
        w = result["q13_m2_witness_audit"]
        sp = result["reciprocal_vs_truncated_space_comparison"]["summary"]
        rr = result["reciprocal_recurrence_violation_audit"]
        print(
            f"[OK] q13 witness uncovered={w['uncovered_count']} "
            f"A6={w['A6_actual']} recA_zero={w['recurrence_a_all_zero']} "
            f"recB_zero={w['recurrence_b_all_zero']} | "
            f"missing_AB_cases={sp['cases_with_missing_AB_at_k']}/{sp['total_tuple_k_cases']} | "
            f"proxy_contradictions_Q={rr['cases_where_proxy_contradicts_reciprocal_Q']}/{rr['total_cases']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
