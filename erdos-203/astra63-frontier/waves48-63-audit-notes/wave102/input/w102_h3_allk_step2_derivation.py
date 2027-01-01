#!/usr/bin/env python3
"""
Wave 102 Track 6/10: Issue #4 All-k Step 2 Symbolic Matrix Reduction & Proof Completeness.

Self-contained exact symbolic (SymPy) and exact rational (fractions.Fraction)
derivation and verification of the normalized leading-term 3x3 determinant:
    V(x) = (1, x, x*(x-1)/2)
    W(c) = (0, 1, c)
    B = V(c), C = V(c - 2r), D = V(c) - 2r * eps * W(c) + O(eps^2)

Designed with ZERO `assert` statements so behavior is identical under
`python3 -B` and `python3 -BO`.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

import sympy as sp


def check_eq(label: str, lhs: Any, rhs: Any, failures: List[str]) -> bool:
    """Explicit equality check without assert (safe under python3 -O)."""
    if lhs != rhs:
        failures.append(f"MISMATCH [{label}]: lhs={lhs!r} != rhs={rhs!r}")
        return False
    return True


def frac_v(x: Fraction) -> Tuple[Fraction, Fraction, Fraction]:
    return (Fraction(1), x, x * (x - 1) / 2)


def frac_w(c: Fraction) -> Tuple[Fraction, Fraction, Fraction]:
    return (Fraction(0), Fraction(1), c)


def frac_cross(
    u: Tuple[Fraction, Fraction, Fraction],
    v: Tuple[Fraction, Fraction, Fraction],
) -> Tuple[Fraction, Fraction, Fraction]:
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def frac_dot(
    u: Tuple[Fraction, Fraction, Fraction],
    v: Tuple[Fraction, Fraction, Fraction],
) -> Fraction:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def frac_det3_cols(
    col0: Tuple[Fraction, Fraction, Fraction],
    col1: Tuple[Fraction, Fraction, Fraction],
    col2: Tuple[Fraction, Fraction, Fraction],
) -> Fraction:
    # Cofactor expansion along row 0
    return (
        col0[0] * (col1[1] * col2[2] - col1[2] * col2[1])
        - col1[0] * (col0[1] * col2[2] - col0[2] * col2[1])
        + col2[0] * (col0[1] * col1[2] - col0[2] * col1[1])
    )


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


def main() -> int:
    failures: List[str] = []

    # Symbolic variables
    r, c, eps, x = sp.symbols("r c eps x")
    d0, d1, d2 = sp.symbols("d0 d1 d2")  # generic O(eps^2) remainder components

    def sym_V(arg: sp.Expr) -> sp.Matrix:
        return sp.Matrix([1, arg, arg * (arg - 1) / sp.Integer(2)])

    def sym_W(arg: sp.Expr) -> sp.Matrix:
        return sp.Matrix([0, 1, arg])

    V_c = sym_V(c)
    V_c_minus_2r = sym_V(c - 2 * r)
    W_c = sym_W(c)

    # 1. Column reduction from [B, C, D]
    B = V_c
    C = V_c_minus_2r
    R2 = sp.Matrix([d0, d1, d2])
    D = V_c - 2 * r * eps * W_c + eps**2 * R2

    # Raw determinant before dividing by eps
    M_BCD = sp.Matrix.hstack(B, C, D)
    det_BCD_expanded = sp.expand(M_BCD.det())
    det_BCD_coeff_eps0 = sp.simplify(det_BCD_expanded.coeff(eps, 0))
    det_BCD_coeff_eps1 = sp.factor(det_BCD_expanded.coeff(eps, 1))
    det_BCD_coeff_eps2 = sp.factor(det_BCD_expanded.coeff(eps, 2))

    # Normalized column D' = (D - B) / eps (requires eps != 0)
    D_reduced = sp.simplify((D - B) / eps)
    D_reduced_leading = sp.simplify(D_reduced.subs(eps, 0))

    # 2. Core 3x3 determinants
    M_norm = sp.Matrix.hstack(V_c, V_c_minus_2r, W_c)
    M_scaled = sp.Matrix.hstack(V_c, V_c_minus_2r, -2 * r * W_c)
    M_perm_CBW = sp.Matrix.hstack(V_c_minus_2r, V_c, W_c)

    det_norm = sp.factor(M_norm.det())
    det_scaled = sp.factor(M_scaled.det())
    det_perm_CBW = sp.factor(M_perm_CBW.det())

    # Cross product and scalar triple product
    cross_BC = V_c.cross(V_c_minus_2r)
    cross_BC_simplified = sp.Matrix([sp.factor(e) for e in cross_BC])
    triple_product = sp.factor(cross_BC.dot(W_c))

    # Audit comparison with V'(c) = (0, 1, c - 1/2)
    V_prime_c = sp.diff(sym_V(x), x).subs(x, c)
    M_with_Vprime = sp.Matrix.hstack(V_c, V_c_minus_2r, V_prime_c)
    det_with_Vprime = sp.factor(M_with_Vprime.det())

    # Cleared-denominator integer-form matrix: diag(1, 1, 2) * M_norm
    M_int = sp.diag(1, 1, 2) * M_norm
    det_int = sp.factor(M_int.det())
    M_int_scaled = sp.diag(1, 1, 2) * M_scaled
    det_int_scaled = sp.factor(M_int_scaled.det())

    # Verify elementary column reduction C - B explicitly
    C_minus_B = sp.Matrix([sp.factor(e) for e in (V_c_minus_2r - V_c)])
    # Also check determinant of reduced 2x2 minor after subtracting col0 from col1
    M_col_op = sp.Matrix.hstack(V_c, V_c_minus_2r - V_c, W_c)
    det_2x2_minor = sp.factor(M_col_op[1:, 1:].det())

    # Explicit symbolic checks
    expected_det_norm = -r * (2 * r + 1)
    expected_det_scaled = 2 * r**2 * (2 * r + 1)
    expected_det_perm = r * (2 * r + 1)
    expected_det_int = -2 * r * (2 * r + 1)
    expected_det_int_scaled = 4 * r**2 * (2 * r + 1)
    expected_det_Vprime = -2 * r**2

    check_eq("det_BCD_eps0", sp.simplify(det_BCD_coeff_eps0), sp.Integer(0), failures)
    check_eq(
        "det_BCD_eps1",
        sp.simplify(det_BCD_coeff_eps1 - expected_det_scaled),
        sp.Integer(0),
        failures,
    )
    check_eq("D_reduced_leading", sp.simplify(D_reduced_leading - (-2 * r * W_c)), sp.zeros(3, 1), failures)
    check_eq("det_norm", sp.simplify(det_norm - expected_det_norm), sp.Integer(0), failures)
    check_eq("det_scaled", sp.simplify(det_scaled - expected_det_scaled), sp.Integer(0), failures)
    check_eq("det_perm_CBW", sp.simplify(det_perm_CBW - expected_det_perm), sp.Integer(0), failures)
    check_eq("triple_product_equals_det_norm", sp.simplify(triple_product - det_norm), sp.Integer(0), failures)
    check_eq("det_2x2_minor", sp.simplify(det_2x2_minor - expected_det_norm), sp.Integer(0), failures)
    check_eq("det_int", sp.simplify(det_int - expected_det_int), sp.Integer(0), failures)
    check_eq("det_int_scaled", sp.simplify(det_int_scaled - expected_det_int_scaled), sp.Integer(0), failures)
    check_eq("det_with_Vprime", sp.simplify(det_with_Vprime - expected_det_Vprime), sp.Integer(0), failures)

    # Confirm c-independence explicitly
    check_eq("d_det_norm_dc", sp.simplify(sp.diff(det_norm, c)), sp.Integer(0), failures)
    check_eq("d_det_scaled_dc", sp.simplify(sp.diff(det_scaled, c)), sp.Integer(0), failures)

    # 3. Singular loci (symbolic roots)
    roots_norm_r = [str(rt) for rt in sp.solve(sp.Eq(det_norm, 0), r)]
    roots_scaled_r = [str(rt) for rt in sp.solve(sp.Eq(det_scaled, 0), r)]

    # 4. Separate explicit base case r = 1 verification
    r1_det_norm_sym = sp.factor(M_norm.subs(r, 1).det())
    r1_det_scaled_sym = sp.factor(M_scaled.subs(r, 1).det())
    r1_cross_sym = [str(sp.factor(e.subs(r, 1))) for e in cross_BC]
    r1_c_samples = [
        Fraction(0),
        Fraction(1),
        Fraction(2),
        Fraction(3),
        Fraction(5),
        Fraction(-4),
        Fraction(7, 3),
    ]
    r1_sample_results: List[Dict[str, Any]] = []
    for c_val in r1_c_samples:
        vc = frac_v(c_val)
        vcm2 = frac_v(c_val - Fraction(2))
        wc = frac_w(c_val)
        w_scaled = (Fraction(0), Fraction(-2) * wc[1], Fraction(-2) * wc[2])
        dn = frac_det3_cols(vc, vcm2, wc)
        ds = frac_det3_cols(vc, vcm2, w_scaled)
        tp = frac_dot(frac_cross(vc, vcm2), wc)
        check_eq(f"r=1,c={c_val},det_norm", dn, Fraction(-3), failures)
        check_eq(f"r=1,c={c_val},det_scaled", ds, Fraction(6), failures)
        check_eq(f"r=1,c={c_val},triple_prod", tp, Fraction(-3), failures)
        r1_sample_results.append(
            {
                "c": str(c_val),
                "det_norm": str(dn),
                "det_scaled": str(ds),
                "triple_product": str(tp),
            }
        )

    # 5. Verification for r = 2..12 with arbitrary symbolic c (SymPy) and rational c (Fraction)
    c_test_values = [Fraction(0), Fraction(1), Fraction(5), Fraction(-3), Fraction(11, 7)]
    r_sweep: List[Dict[str, Any]] = []
    for r_int in range(1, 13):
        rf = Fraction(r_int)
        sym_dn = sp.simplify(M_norm.subs(r, r_int).det())
        sym_ds = sp.simplify(M_scaled.subs(r, r_int).det())
        exp_dn = -r_int * (2 * r_int + 1)
        exp_ds = 2 * (r_int**2) * (2 * r_int + 1)
        check_eq(f"sympy,r={r_int},det_norm", sym_dn, sp.Integer(exp_dn), failures)
        check_eq(f"sympy,r={r_int},det_scaled", sym_ds, sp.Integer(exp_ds), failures)

        # Pure Fraction checks across c values
        all_c_ok = True
        for c_val in c_test_values:
            vc = frac_v(c_val)
            vcm2r = frac_v(c_val - 2 * rf)
            wc = frac_w(c_val)
            w_scaled = (Fraction(0), -2 * rf * wc[1], -2 * rf * wc[2])
            dn = frac_det3_cols(vc, vcm2r, wc)
            ds = frac_det3_cols(vc, vcm2r, w_scaled)
            tp = frac_dot(frac_cross(vc, vcm2r), wc)
            ok = (
                check_eq(f"frac,r={r_int},c={c_val},det_norm", dn, Fraction(exp_dn), failures)
                and check_eq(f"frac,r={r_int},c={c_val},det_scaled", ds, Fraction(exp_ds), failures)
                and check_eq(f"frac,r={r_int},c={c_val},triple_prod", tp, Fraction(exp_dn), failures)
            )
            all_c_ok = all_c_ok and ok

        # Characteristic p divisibility checks
        p_norm = prime_factors(exp_dn)
        p_scaled = prime_factors(exp_ds)
        p_good = next_nondividing_prime(exp_ds)
        mod_checks_ok = (
            all(exp_dn % p == 0 for p in p_norm)
            and all(exp_ds % p == 0 for p in p_scaled)
            and (exp_dn % p_good != 0)
            and (exp_ds % p_good != 0)
        )
        check_eq(f"mod_checks,r={r_int}", mod_checks_ok, True, failures)

        # Verify gcd(r, 2r+1) == 1
        gcd_r_2rp1 = int(sp.gcd(r_int, 2 * r_int + 1))
        check_eq(f"gcd(r,2r+1),r={r_int}", gcd_r_2rp1, 1, failures)

        r_sweep.append(
            {
                "r": r_int,
                "det_norm": exp_dn,
                "abs_det_norm": abs(exp_dn),
                "det_scaled": exp_ds,
                "gcd_r_2r_plus_1": gcd_r_2rp1,
                "singular_primes_det_norm": p_norm,
                "singular_primes_det_scaled": p_scaled,
                "first_nonsingular_prime": p_good,
                "all_c_values_exact_match": all_c_ok,
                "mod_checks_ok": mod_checks_ok,
            }
        )

    report: Dict[str, Any] = {
        "task": "Wave 102 Track 6/10: Issue #4 All-k Step 2 Symbolic Matrix Reduction & Proof Completeness",
        "python_version": sys.version,
        "sympy_version": sp.__version__,
        "optimize_flag": sys.flags.optimize,
        "vectors": {
            "V(x)": "[1, x, x*(x-1)/2]",
            "W(c)": "[0, 1, c]",
            "B": "V(c)",
            "C": "V(c - 2*r)",
            "D": "V(c) - 2*r*eps*W(c) + eps^2*(d0, d1, d2) + O(eps^3)",
        },
        "column_reduction": {
            "C_minus_B": [str(e) for e in C_minus_B],
            "D_minus_B_over_eps": [str(sp.simplify(e)) for e in D_reduced],
            "D_reduced_leading_eps0": [str(e) for e in D_reduced_leading],
            "det_BCD_coeff_eps0": str(det_BCD_coeff_eps0),
            "det_BCD_coeff_eps1": str(det_BCD_coeff_eps1),
            "det_BCD_coeff_eps2": str(det_BCD_coeff_eps2),
        },
        "determinants": {
            "det([V(c), V(c-2r), W(c)])": str(det_norm),
            "magnitude_det_norm": "r*(2*r + 1) for r > 0",
            "det([V(c), V(c-2r), -2r*W(c)])": str(det_scaled),
            "det([V(c-2r), V(c), W(c)])": str(det_perm_CBW),
            "cross(V(c), V(c-2r))": [str(e) for e in cross_BC_simplified],
            "scalar_triple_product_(V(c) x V(c-2r)).W(c)": str(triple_product),
            "det_2x2_minor_after_col1_minus_col0": str(det_2x2_minor),
            "cleared_denom_diag(1,1,2)_det_norm": str(det_int),
            "cleared_denom_diag(1,1,2)_det_scaled": str(det_int_scaled),
            "audit_comparison_with_Vprime_c": {
                "V_prime(c)": [str(sp.simplify(e)) for e in V_prime_c],
                "W(c)_minus_V_prime(c)": [str(sp.simplify(e)) for e in (W_c - V_prime_c)],
                "det([V(c), V(c-2r), V_prime(c)])": str(det_with_Vprime),
                "note": (
                    "W(c) = (0, 1, c) differs from V'(c) = (0, 1, c - 1/2) by (0, 0, 1/2). "
                    "Using W(c) gives det = -r(2r+1); using V'(c) gives det = -2r^2."
                ),
            },
        },
        "singular_loci_and_denominators": {
            "roots_det_norm_in_r": roots_norm_r,
            "roots_det_scaled_in_r": roots_scaled_r,
            "c_dependence": "None (determinant is identically independent of c).",
            "characteristic_p_norm": "p | r(2r+1) (i.e. p | r or p | 2r+1), plus p = 2 if using the un-cleared 1/2 entry in V(x).",
            "characteristic_p_scaled": "p = 2, p | r, or p | 2r+1 (equivalently p | 2*r^2*(2*r+1)).",
            "denominator_conditions": [
                "eps != 0 when replacing column D by (D - B)/eps to extract the leading term -2r*W(c).",
                "2 != 0 (char(K) != 2) if writing V(x) = (1, x, x(x-1)/2) over a field K; over Z, use binomial coefficient C(x,2) or clear row 2 by factor 2 (multiplying det by 2).",
                "Higher-order term O(eps^2) in D - B contributes eps^2 * det([V(c), V(c-2r), R2]) to det([B, C, D]) and must be strictly higher valuation than eps^1 (i.e., eps * 2r^2(2r+1) != 0).",
            ],
            "coprimality_note": "For all integers r, gcd(r, 2r+1) = 1, so primes dividing r and primes dividing 2r+1 are disjoint.",
        },
        "base_case_r_eq_1": {
            "V(c)": [str(e) for e in V_c],
            "V(c-2)": [str(sp.simplify(e)) for e in V_c_minus_2r.subs(r, 1)],
            "W(c)": [str(e) for e in W_c],
            "cross(V(c), V(c-2))": r1_cross_sym,
            "det_norm": str(r1_det_norm_sym),
            "abs_det_norm": 3,
            "det_scaled": str(r1_det_scaled_sym),
            "singular_primes_norm": [3],
            "singular_primes_scaled": [2, 3],
            "c_samples": r1_sample_results,
        },
        "r_sweep_1_to_12": r_sweep,
        "c_test_values_fraction": [str(cv) for cv in c_test_values],
        "failure_count": len(failures),
        "failures": failures,
        "status": "PASS" if not failures else "FAIL",
    }

    out_path = Path("/tmp/w102_subagent6/track6_allk_step2_report.json")
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"status={report['status']} optimize={sys.flags.optimize} failures={len(failures)}")
    print(f"det([V(c), V(c-2r), W(c)]) = {det_norm}")
    print(f"det([V(c), V(c-2r), -2r*W(c)]) = {det_scaled}")
    print(f"det([V(c), V(c-2r), V'(c)]) = {det_with_Vprime}")
    print(f"report_written={out_path}")
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
