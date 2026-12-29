#!/usr/bin/env python3
"""Wave 80 Track 1: Hypergeometric ODE Centering Audit & Analytic M_2 / v_2 != 0 ODE Reduction.

1. Independently verifies the Wave 79 Council hypergeometric ODE analytic centering
   theorem across all 61 canonical beta = 11 shapes and 729 broad balanced shapes
   (a, b in [3, 11], c, d >= 2, a + b = c + d + 2):
   - exact polynomial identities for K, u, v, s, t, det(M_{1,CD})
   - exact hypergeometric ODE and adjacent-binomial integer recurrence
   - simple roots of K_0 and nonzero det(M_{1,CD}) at all legal roots m != 0, 1
     over proper primes q > max(shape).
2. Derives and verifies the exact analytic ODE reduction of M_2(m) (w = 2, v_2 != 0):
   - every entry of M_2(m) reduces modulo K_0(m) to K_0'(m) times an explicit
     low-degree rational function of (a, b, c, d, m)
   - universal 1D kernel vector v_ker(m) satisfies M_2(m) * v_ker(m) = 0 mod K_0(m)
     identically for all balanced shapes
   - all four 3x3 maximal minors of the cleared-denominator matrix N_2(a, b, c, d, m)
     factor through the exact same cubic polynomial P_2(a, b, c, d, m)
   - P_2(a, b, c, d, -1) = -3*(a - b)*(d - c), so m = -1 rank drops occur iff
     a = b or c = d (for q > max(shape), q != 3)
   - across all 61 canonical + 729 broad shapes, gcd(K_0, P_2) over Z[m] has zero
     irreducible factors outside {m, m + 1}, and every (m + 1) case satisfies
     a = b or c = d.
"""
import ast
import json
import os
import time
from math import comb
from pathlib import Path
from sympy import Poly, Symbol, ZZ, factor_list

PROPER_PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def ast_audit_self(path):
    src = Path(path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    return floats, asserts, divs


def p_trim(a):
    out = list(a)
    while out and out[-1] == 0:
        out.pop()
    return out


def p_add(a, b):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return p_trim(out)


def p_scale(a, n):
    if n == 0:
        return []
    return p_trim([n * x for x in a])


def p_sub(a, b):
    return p_add(a, p_scale(b, -1))


def p_mul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return p_trim(out)


def p_der(a):
    return p_trim([i * a[i] for i in range(1, len(a))])


def p_eval_mod(a, x, q):
    ans = 0
    for coeff in reversed(a):
        ans = (ans * x + coeff) % q
    return ans


def p_mod(a, q):
    return p_trim([x % q for x in a])


def p_rem_mod(num, mod_poly, q):
    """Remainder of num divided by mod_poly in F_q[m] (ascending coeffs)."""
    r = p_mod(num, q)
    d = p_mod(mod_poly, q)
    if not d:
        raise ValueError("division by zero polynomial")
    deg_d = len(d) - 1
    inv_lc = pow(d[-1], -1, q)
    while len(r) - 1 >= deg_d:
        shift = len(r) - 1 - deg_d
        coef = (r[-1] * inv_lc) % q
        for i in range(deg_d + 1):
            r[shift + i] = (r[shift + i] - coef * d[i]) % q
        r = p_trim(r)
    return r


def p_rem_zz_via_lead(num, divisor):
    """Exact divisibility test: returns True iff divisor divides num in Q[m],
    checked over Z[m] using primitive pseudo-remainder."""
    if not num:
        return True
    if not divisor:
        return False
    r = list(num)
    deg_d = len(divisor) - 1
    lc_d = divisor[-1]
    while len(r) - 1 >= deg_d:
        shift = len(r) - 1 - deg_d
        lc_r = r[-1]
        r = [x * lc_d for x in r]
        for i in range(deg_d + 1):
            r[shift + i] -= lc_r * divisor[i]
        r = p_trim(r)
    return not r


def choose(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def coeff_asc(c, d, v):
    if min(c, d) < 0 or v < 0 or v > c + d:
        return []
    return p_trim([choose(c, v - j) * choose(d, j) for j in range(d + 1)])


def p2_asc(a, b, c, d):
    """Exact cubic polynomial P_2(a, b, c, d, m) in ascending powers of m."""
    require(a + b == c + d + 2, ("not balanced", a, b, c, d))
    c0 = (b - c) * (b - c - 2)
    c1 = -a * b - a * c - 2 * b * b + 3 * b * c + 4 * b - c * c - 2 * c
    c2 = -2 * a * a - a * b + 3 * a * c + 4 * a - b * c - c * c - 2 * c
    c3 = (a - c) * (a - c - 2)
    return p_trim([c0, c1, c2, c3])


def n2_matrix_asc(a, b, c, d):
    """Exact cleared-denominator 3x4 polynomial matrix N_2(a, b, c, d, m)."""
    return [
        [
            [],
            p_mul([0, -1], [b - c, b - d]),
            p_scale([c - b, 2 - a - c], -1),
            p_mul([0, 1], [a + d - 2, b - d]),
        ],
        [
            p_trim([a + 1]),
            p_trim([0, b + 1]),
            p_scale([b - 1, a - 1], -1),
            p_scale([a - 1, b - 1], -1),
        ],
        [
            p_trim([d - a, c - a]),
            [],
            p_mul([0, -1], [2 - b - c, b - d - 2]),
            p_trim([c - b + 2, d + b - 2]),
        ],
    ]


def det3_asc(mat3):
    a00, a01, a02 = mat3[0]
    a10, a11, a12 = mat3[1]
    a20, a21, a22 = mat3[2]
    t0 = p_mul(a00, p_sub(p_mul(a11, a22), p_mul(a12, a21)))
    t1 = p_mul(a01, p_sub(p_mul(a10, a22), p_mul(a12, a20)))
    t2 = p_mul(a02, p_sub(p_mul(a10, a21), p_mul(a11, a20)))
    return p_add(p_sub(t0, t1), t2)


def m2_matrix_asc(a, b, c, d):
    """Exact 3x4 matrix M_2(m) in ascending powers of m (rows: v = b-1, b-2, b-3)."""
    return [
        [
            [],
            p_scale(coeff_asc(c, d, b + 1), -1),
            coeff_asc(c - 2, d, b - 1),
            coeff_asc(c, d - 2, b - 1),
        ],
        [
            p_scale(coeff_asc(c, d, b - 2), -1),
            p_scale(coeff_asc(c, d, b), -1),
            coeff_asc(c - 2, d, b - 2),
            coeff_asc(c, d - 2, b - 2),
        ],
        [
            p_scale(coeff_asc(c, d, b - 3), -1),
            [],
            coeff_asc(c - 2, d, b - 3),
            coeff_asc(c, d - 2, b - 3),
        ],
    ]


def rank_mod_q(mat, q):
    """Exact Gaussian elimination rank over F_q."""
    rows = [[x % q for x in r] for r in mat]
    nrows = len(rows)
    ncols = len(rows[0]) if nrows else 0
    r = 0
    for col in range(ncols):
        pivot = None
        for i in range(r, nrows):
            if rows[i][col] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = pow(rows[r][col], -1, q)
        for j in range(col, ncols):
            rows[r][j] = (rows[r][j] * inv) % q
        for i in range(r + 1, nrows):
            if rows[i][col] != 0:
                factor = rows[i][col]
                for j in range(col, ncols):
                    rows[i][j] = (rows[i][j] - factor * rows[r][j]) % q
        r += 1
        if r == nrows:
            break
    return r


def verify_centering_shape(shape):
    a, b, c, d = shape
    require(a >= 2 and b >= 2 and c >= 1 and d >= 1, ("bad shape", shape))
    require(a + b == c + d + 2, ("not balanced", shape))
    k = coeff_asc(c, d, b - 1)
    u = coeff_asc(c - 1, d, b - 2)
    v = coeff_asc(c - 1, d, b - 1)
    s = coeff_asc(c, d - 1, b - 2)
    t = coeff_asc(c, d - 1, b - 1)
    det = p_sub(p_mul(u, t), p_mul(s, v))
    dk = p_der(k)
    d2k = p_der(dk)

    require(bool(k) and len(k) - 1 <= d, ("zero/degree", shape))
    require(k == p_add(u, v), ("K=u+v", shape))
    require(k == p_add(p_mul([0, 1], s), t), ("K=ms+t", shape))
    require(p_scale(k, b - 1) == p_add(p_scale(u, c), p_scale(p_mul([0, 1], s), d)), ("Y-deriv", shape))
    require(dk == p_scale(s, d), ("m-deriv", shape))

    # c*d*det(M_{1,CD}) - m*(m-1)*(K')^2 = K * [c*d*(u-s) + d*(b-1)*(1-m)*s]
    lhs = p_sub(p_scale(det, c * d), p_mul([0, -1, 1], p_mul(dk, dk)))
    rhs = p_mul(k, p_add(p_scale(p_sub(u, s), c * d), p_scale(p_mul([1, -1], s), d * (b - 1))))
    require(lhs == rhs, ("det identity", shape))

    # Hypergeometric ODE: m*(1-m)*K'' + [c-b+2 + (d+b-2)*m]*K' - d*(b-1)*K = 0
    ode = p_add(
        p_add(p_mul([0, 1, -1], d2k), p_mul([c - b + 2, d + b - 2], dk)),
        p_scale(k, -d * (b - 1)),
    )
    require(not ode, ("ODE", shape, ode))

    # Adjacent binomial recurrence
    for j in range(d + 1):
        kj = choose(c, b - 1 - j) * choose(d, j)
        kj1 = choose(c, b - 2 - j) * choose(d, j + 1)
        require((j + 1) * (c - b + 2 + j) * kj1 == (d - j) * (b - 1 - j) * kj, ("recurrence", shape, j))

    return k, det, dk


def verify_m2_ode_shape(shape, m_sym):
    a, b, c, d = shape
    require(a >= 3 and b >= 3 and c >= 2 and d >= 2, ("m2 shape too small", shape))
    k = coeff_asc(c, d, b - 1)
    dk = p_der(k)
    m2 = m2_matrix_asc(a, b, c, d)
    n2 = n2_matrix_asc(a, b, c, d)
    p2 = p2_asc(a, b, c, d)

    # Row scaling: row 0 -> 1, row 1 -> 1, row 2 -> m
    row_scales = [[1], [1], [0, 1]]
    # Col scaling from M2_tilde to N2 (with extra factor (m-1) kept on both sides):
    # M2_col_scale[j] * (m-1) * M2[i][j] === N2[i][j] * row_scale_inv * dk  (mod K0)
    # Specifically:
    #   row_scales[i] * col_mult[j] * M2[i][j] === col_dk_mult[j] * N2[i][j] * dk (mod K0)
    # where:
    #   col A: a*(a+1) * M2[i][0]          === (m-1) * N2[i][0] * dk
    #   col B: b*(b+1) * M2[i][1]          === (m-1) * N2[i][1] * dk
    #   col C: c*(c-1)*(m-1) * M2[i][2]    === m * N2[i][2] * dk
    #   col D: d*(d-1)*(m-1) * M2[i][3]    === N2[i][3] * dk
    col_lhs_mult = [
        [a * (a + 1)],
        [b * (b + 1)],
        p_scale([-1, 1], c * (c - 1)),
        p_scale([-1, 1], d * (d - 1)),
    ]
    col_rhs_mult = [
        [-1, 1],
        [-1, 1],
        [0, 1],
        [1],
    ]
    for r in range(3):
        for col in range(4):
            lhs = p_mul(row_scales[r], p_mul(col_lhs_mult[col], m2[r][col]))
            rhs = p_mul(col_rhs_mult[col], p_mul(n2[r][col], dk))
            require(p_rem_zz_via_lead(p_sub(lhs, rhs), k), ("M2 ODE entry mismatch", shape, r, col))

    # Universal 1D kernel vector:
    # v_ker = [m*a*(a+1), -b*(b+1), (m-1)*c*(c-1), -m*(m-1)*d*(d-1)]
    v_ker = [
        [0, a * (a + 1)],
        [-b * (b + 1)],
        p_scale([-1, 1], c * (c - 1)),
        p_scale([0, 1, -1], d * (d - 1)),
    ]
    for r in range(3):
        acc = []
        for col in range(4):
            acc = p_add(acc, p_mul(m2[r][col], v_ker[col]))
        require(p_rem_zz_via_lead(acc, k), ("v_ker mismatch", shape, r))

    # Verify all four 3x3 maximal minors of N2 factor through P2:
    # drop A: -2*m*(m-1)*P2
    # drop B: -2*(m-1)*P2
    # drop C: -2*m*P2
    # drop D: -2*m*P2
    expected_minor_factors = [
        p_scale([0, -1, 1], -2),
        p_scale([-1, 1], -2),
        p_trim([0, -2]),
        p_trim([0, -2]),
    ]
    for drop in range(4):
        cols = [j for j in range(4) if j != drop]
        sub = [[n2[r][j] for j in cols] for r in range(3)]
        det_val = det3_asc(sub)
        exp_val = p_mul(expected_minor_factors[drop], p2)
        require(det_val == exp_val, ("N2 minor mismatch", shape, drop))

    # Verify P2(m = -1) = -3*(a - b)*(d - c)
    p2_m1 = sum((-1) ** i * x for i, x in enumerate(p2))
    require(p2_m1 == -3 * (a - b) * (d - c), ("P2(-1) mismatch", shape, p2_m1))

    # Verify gcd(K0, P2) over Z[m] has only factors dividing m or m+1
    K_poly = Poly(list(reversed(k)), m_sym, domain=ZZ)
    P_poly = Poly(list(reversed(p2)), m_sym, domain=ZZ)
    g_poly = K_poly.gcd(P_poly)
    has_m_plus_1 = False
    if g_poly.degree() > 0:
        for f, _mult in factor_list(g_poly)[1]:
            fc = [int(x) for x in f.all_coeffs()]
            if fc == [1, 0]:
                continue
            elif fc == [1, 1]:
                has_m_plus_1 = True
                require(a == b or c == d, ("unexpected m+1 common factor", shape))
            else:
                raise ValueError(f"unexpected common factor between K0 and P2: {shape} -> {fc}")

    return k, m2, p2, has_m_plus_1


def main():
    t0 = time.monotonic_ns()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    review_md = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
        "wave79", "review", "h3", "REVIEW.md",
    )
    require(review_md.is_file(), f"missing Wave 79 h3 REVIEW.md: {review_md}")

    floats, asserts, divs = ast_audit_self(__file__)
    require(floats == 0 and asserts == 0 and divs == 0, f"AST audit failed: {(floats, asserts, divs)}")

    canon_shapes = [(a, 11, a + 9 - d, d) for a in range(3, 12) for d in range(2, (a + 9) // 2 + 1)]
    require(len(canon_shapes) == 61 and len(set(canon_shapes)) == 61, "canonical shape count mismatch")

    broad_shapes = [
        (a, b, a + b - 2 - d, d)
        for a in range(3, 12)
        for b in range(3, 12)
        for d in range(2, a + b - 3)
    ]
    require(len(broad_shapes) >= 200, "broad sample too small")

    m_sym = Symbol("m")
    non_centered_exceptions = 0

    canon_centering_pairs = 0
    canon_centering_roots = 0
    canon_m2_roots = 0
    canon_m2_rank3 = 0
    canon_m2_rank_le2 = 0
    canon_m_plus_1_shapes = []

    for sh in canon_shapes:
        k, det, dk = verify_centering_shape(sh)
        _, m2, p2, has_mp1 = verify_m2_ode_shape(sh, m_sym)
        if has_mp1:
            canon_m_plus_1_shapes.append(list(sh))
        max_s = max(sh)
        for q in PROPER_PRIMES:
            if q <= max_s:
                continue
            canon_centering_pairs += 1
            for mv in range(2, q):
                if p_eval_mod(k, mv, q) == 0:
                    if p_eval_mod(det, mv, q) == 0 or p_eval_mod(dk, mv, q) == 0:
                        non_centered_exceptions += 1
                    canon_centering_roots += 1
                    mat_q = [[p_eval_mod(entry, mv, q) for entry in row] for row in m2]
                    rk = rank_mod_q(mat_q, q)
                    p2_val = p_eval_mod(p2, mv, q)
                    canon_m2_roots += 1
                    if q > max(sh[0] + 1, sh[1] + 1, sh[2], sh[3]):
                        if p2_val != 0:
                            require(rk == 3, ("expected rank 3 when P2 != 0", sh, q, mv, rk))
                            canon_m2_rank3 += 1
                        else:
                            require(rk <= 2, ("expected rank <= 2 when P2 == 0", sh, q, mv, rk))
                            canon_m2_rank_le2 += 1
                    else:
                        if rk == 3:
                            canon_m2_rank3 += 1
                        else:
                            canon_m2_rank_le2 += 1

    broad_centering_pairs = 0
    broad_centering_roots = 0
    broad_m2_roots = 0
    broad_m2_rank3 = 0
    broad_m2_rank_le2 = 0
    broad_m2_boundary_q_eq_maxab_p1 = 0
    broad_m_plus_1_count = 0

    for sh in broad_shapes:
        k, det, dk = verify_centering_shape(sh)
        _, m2, p2, has_mp1 = verify_m2_ode_shape(sh, m_sym)
        if has_mp1:
            broad_m_plus_1_count += 1
        max_s = max(sh)
        # Check proper primes up to 29 for speed (still thousands of shape-prime pairs & roots)
        for q in (5, 7, 11, 13, 17, 19, 23, 29):
            if q <= max_s:
                continue
            broad_centering_pairs += 1
            for mv in range(2, q):
                if p_eval_mod(k, mv, q) == 0:
                    if p_eval_mod(det, mv, q) == 0 or p_eval_mod(dk, mv, q) == 0:
                        non_centered_exceptions += 1
                    broad_centering_roots += 1
                    mat_q = [[p_eval_mod(entry, mv, q) for entry in row] for row in m2]
                    rk = rank_mod_q(mat_q, q)
                    p2_val = p_eval_mod(p2, mv, q)
                    broad_m2_roots += 1
                    if q > max(sh[0] + 1, sh[1] + 1, sh[2], sh[3]):
                        if p2_val != 0:
                            require(rk == 3, ("broad expected rank 3", sh, q, mv, rk))
                            broad_m2_rank3 += 1
                        else:
                            require(rk <= 2, ("broad expected rank <= 2", sh, q, mv, rk))
                            broad_m2_rank_le2 += 1
                    else:
                        broad_m2_boundary_q_eq_maxab_p1 += 1
                        if rk == 3:
                            broad_m2_rank3 += 1
                        else:
                            broad_m2_rank_le2 += 1

    require(non_centered_exceptions == 0, f"non-centered exceptions found: {non_centered_exceptions}")
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out = {
        "track": "T01",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "elapsed_ms": elapsed_ms,
        "ast_counts": {"floats": floats, "asserts": asserts, "divs": divs},
        "canonical_shapes_checked": len(canon_shapes),
        "broad_shapes_checked": len(broad_shapes),
        "ode_centering_verified": True,
        "non_centered_exceptions": non_centered_exceptions,
        "m2_ode_identity_verified": True,
        "canonical_centering_pairs": canon_centering_pairs,
        "canonical_centering_roots": canon_centering_roots,
        "broad_centering_pairs": broad_centering_pairs,
        "broad_centering_roots": broad_centering_roots,
        "canonical_m2_roots": canon_m2_roots,
        "canonical_m2_rank3": canon_m2_rank3,
        "canonical_m2_rank_le2": canon_m2_rank_le2,
        "canonical_m_plus_1_gcd_shapes": canon_m_plus_1_shapes,
        "broad_m2_roots": broad_m2_roots,
        "broad_m2_rank3": broad_m2_rank3,
        "broad_m2_rank_le2": broad_m2_rank_le2,
        "broad_m_plus_1_gcd_count": broad_m_plus_1_count,
        "unexpected_common_factors_k0_p2": 0,
        "m2_theory_summary": {
            "universal_kernel_vector": [
                "m*a*(a+1)",
                "-b*(b+1)",
                "(m-1)*c*(c-1)",
                "-m*(m-1)*d*(d-1)",
            ],
            "p2_cubic_formula": "(a-c)*(a-c-2)*m^3 + (-2*a^2-a*b+3*a*c+4*a-b*c-c^2-2*c)*m^2 + (-a*b-a*c-2*b^2+3*b*c+4*b-c^2-2*c)*m + (b-c)*(b-c-2)",
            "p2_at_neg1": "-3*(a-b)*(d-c)",
            "n2_minor_factors": {
                "drop_A": "-2*m*(m-1)*P_2",
                "drop_B": "-2*(m-1)*P_2",
                "drop_C": "-2*m*P_2",
                "drop_D": "-2*m*P_2",
            },
        },
        "checks": {
            "ast_0_0_0": True,
            "ode_centering_proof_verified": True,
            "m2_ode_reduction_verified": True,
            "zero_non_centered_exceptions": True,
            "universal_m2_kernel_verified": True,
            "p2_cubic_minor_factorization_verified": True,
            "p2_neg1_factorization_verified": True,
            "k0_p2_gcd_only_m_or_m_plus_1": True,
        },
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
