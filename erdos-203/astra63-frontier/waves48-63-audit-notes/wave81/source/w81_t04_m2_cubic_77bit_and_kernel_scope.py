#!/usr/bin/env python3
"""Wave 81 Track 4: Compressed 77-Bit M2 Cubic Resultant & KERNEL_SCOPE Verification.

Independently reproduces and verifies on ERDOS_REPO_DIR (default /tmp/repo_w80):
1. Hypergeometric ODE centering proof across all 61 canonical beta = 11 shapes
   (0 non-centered exceptions across proper primes q <= 47).
2. Exact N_2 / P_2 cubic minor factorization and universal 1D kernel vector v_ker
   (including N_2 kernel [m*(m-1), -(m-1), m, -m], P_2(-1) = -3*(a-b)*(d-c),
   and gcd(K_0, P_2) over Z[m] having only factors dividing m or m+1).
3. Compressed 77-bit Res(K_0_nt, P_2_nt) cubic resultant across all 61 canonical
   shapes:
   - max_cubic_resultant_bits == 77 (vs 368 bits in raw-minor resultant)
   - 56 distinct resultant primes, all < 2^64 (deterministic Miller-Rabin exact)
   - exact 75 finite proper-prime (shape, q, m) rank-drop keys + 4 generic
     m = -1 shapes matching wave76/review/rank/m2-support-ledger.json 1-to-1.
4. Explicit verification of KERNEL_SCOPE.md edge-scope witnesses:
   - (2, 5, 2, 3): gcd(K_0, P_2) contains 2m+3; at q=11, m=4 legal root,
     first M_2 row vanishes and rank <= 2.
   - (3, 4, 2, 3), q=5, m=3: K_0 = P_2 = 0 mod 5, but M_2 has rank 3 (A,B,C
     minor = 4 mod 5), excluded by q > max(a+1, b+1, c, d).
   - Rank 3 implies 1D kernel spanned by nonzero v_ker (not zero moments).
   - Independent direct-binomial edge-scope census matching kernel_scope.py.
"""
import ast
import json
import os
import time
from math import comb, isqrt, prod
from pathlib import Path
from sympy import Poly, Symbol, ZZ, factor_list, factorint, gcd as sympy_gcd, isprime

PROPER_PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
TWO_POW_64 = 1 << 64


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


def p_rem_zz_via_lead(num, divisor):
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


def coeff_val(c, d, v, m):
    if min(c, d, v) < 0 or v > c + d:
        return 0
    return sum(comb(c, v - j) * comb(d, j) * (m ** j) for j in range(d + 1) if 0 <= v - j <= c)


def p2_asc(a, b, c, d):
    require(a + b == c + d + 2, ("not balanced", a, b, c, d))
    c0 = (b - c) * (b - c - 2)
    c1 = -a * b - a * c - 2 * b * b + 3 * b * c + 4 * b - c * c - 2 * c
    c2 = -2 * a * a - a * b + 3 * a * c + 4 * a - b * c - c * c - 2 * c
    c3 = (a - c) * (a - c - 2)
    return p_trim([c0, c1, c2, c3])


def n2_matrix_asc(a, b, c, d):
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


def m2_matrix_asc(a, b, c, d):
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


def det3_asc(mat3):
    a00, a01, a02 = mat3[0]
    a10, a11, a12 = mat3[1]
    a20, a21, a22 = mat3[2]
    t0 = p_mul(a00, p_sub(p_mul(a11, a22), p_mul(a12, a21)))
    t1 = p_mul(a01, p_sub(p_mul(a10, a22), p_mul(a12, a20)))
    t2 = p_mul(a02, p_sub(p_mul(a10, a21), p_mul(a11, a20)))
    return p_add(p_sub(t0, t1), t2)


def det3_mod_q(mat3, q):
    a00, a01, a02 = mat3[0]
    a10, a11, a12 = mat3[1]
    a20, a21, a22 = mat3[2]
    t0 = a00 * (a11 * a22 - a12 * a21)
    t1 = a01 * (a10 * a22 - a12 * a20)
    t2 = a02 * (a10 * a21 - a11 * a20)
    return (t0 - t1 + t2) % q


def rank_mod_q(mat, q):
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


def strip_0_1_neg1(poly, m_sym):
    out = poly
    for root in (0, 1, -1):
        lin = Poly(m_sym - root, m_sym, domain=ZZ)
        while out.degree() > 0 and out.eval(root) == 0:
            out = out.exquo(lin)
    return out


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

    lhs = p_sub(p_scale(det, c * d), p_mul([0, -1, 1], p_mul(dk, dk)))
    rhs = p_mul(k, p_add(p_scale(p_sub(u, s), c * d), p_scale(p_mul([1, -1], s), d * (b - 1))))
    require(lhs == rhs, ("det identity", shape))

    ode = p_add(
        p_add(p_mul([0, 1, -1], d2k), p_mul([c - b + 2, d + b - 2], dk)),
        p_scale(k, -d * (b - 1)),
    )
    require(not ode, ("ODE", shape, ode))

    for j in range(d + 1):
        kj = choose(c, b - 1 - j) * choose(d, j)
        kj1 = choose(c, b - 2 - j) * choose(d, j + 1)
        require((j + 1) * (c - b + 2 + j) * kj1 == (d - j) * (b - 1 - j) * kj, ("recurrence", shape, j))

    return k, det, dk


def verify_m2_theory_shape(shape, m_sym):
    a, b, c, d = shape
    require(a >= 3 and b >= 3 and c >= 2 and d >= 2, ("m2 shape too small", shape))
    k = coeff_asc(c, d, b - 1)
    dk = p_der(k)
    m2 = m2_matrix_asc(a, b, c, d)
    n2 = n2_matrix_asc(a, b, c, d)
    p2 = p2_asc(a, b, c, d)

    row_scales = [[1], [1], [0, 1]]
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

    # Universal kernel vector of N_2: [m*(m-1), -(m-1), m, -m]
    v_n2_ker = [[0, -1, 1], [1, -1], [0, 1], [0, -1]]
    for r in range(3):
        acc = []
        for col in range(4):
            acc = p_add(acc, p_mul(n2[r][col], v_n2_ker[col]))
        require(not acc, ("N2 kernel mismatch", shape, r))

    # Universal kernel vector of M_2: [m*a*(a+1), -b*(b+1), (m-1)*c*(c-1), -m*(m-1)*d*(d-1)]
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

    p2_m1 = sum((-1) ** i * x for i, x in enumerate(p2))
    require(p2_m1 == -3 * (a - b) * (d - c), ("P2(-1) mismatch", shape, p2_m1))

    k_poly = Poly(list(reversed(k)), m_sym, domain=ZZ)
    p_poly = Poly(list(reversed(p2)), m_sym, domain=ZZ)
    g_poly = k_poly.gcd(p_poly)
    if g_poly.degree() > 0:
        for f, _mult in factor_list(g_poly)[1]:
            fc = [int(x) for x in f.all_coeffs()]
            if fc == [1, 0]:
                continue
            elif fc == [1, 1]:
                require(a == b or c == d, ("unexpected m+1 common factor", shape))
            else:
                raise ValueError(f"unexpected common factor between K0 and P2: {shape} -> {fc}")

    return k_poly, p_poly, m2, p2


def is_small_prime(q):
    return q >= 2 and all(q % i for i in range(2, isqrt(q) + 1))


def verify_kernel_scope_examples(m_sym):
    # Witness 1: Shape (2, 5, 2, 3)
    w1_shape = (2, 5, 2, 3)
    a, b, c, d = w1_shape
    k1 = Poly(list(reversed(coeff_asc(c, d, b - 1))), m_sym, domain=ZZ)
    p1 = Poly(list(reversed(p2_asc(a, b, c, d))), m_sym, domain=ZZ)
    require(k1 == Poly(2 * m_sym ** 3 + 3 * m_sym ** 2, m_sym, domain=ZZ), ("w1 K0 mismatch", k1))
    require(p1 == Poly(-16 * m_sym ** 2 - 22 * m_sym + 3, m_sym, domain=ZZ), ("w1 P2 mismatch", p1))
    g1 = k1.gcd(p1)
    require(g1.monic() == Poly(m_sym, m_sym, domain=ZZ).set_domain(g1.domain) or g1 == Poly(2 * m_sym + 3, m_sym, domain=ZZ), ("w1 gcd mismatch", g1))
    require(g1 == Poly(2 * m_sym + 3, m_sym, domain=ZZ), ("w1 expected 2m+3 gcd", g1))
    # Legal root at proper q = 11, m = 4
    q1, m1 = 11, 4
    require(q1 > max(a + 1, b + 1, c, d), "w1 strong threshold")
    require(int(k1.eval(m1)) % q1 == 0 and int(p1.eval(m1)) % q1 == 0, "w1 legal root mod 11")
    mat1 = [
        [0, -coeff_val(c, d, b + 1, m1) % q1, coeff_val(c - 2, d, b - 1, m1) % q1, coeff_val(c, d - 2, b - 1, m1) % q1],
        [-coeff_val(c, d, b - 2, m1) % q1, -coeff_val(c, d, b, m1) % q1, coeff_val(c - 2, d, b - 2, m1) % q1, coeff_val(c, d - 2, b - 2, m1) % q1],
        [-coeff_val(c, d, b - 3, m1) % q1, 0, coeff_val(c - 2, d, b - 3, m1) % q1, coeff_val(c, d - 2, b - 3, m1) % q1],
    ]
    require(mat1[0] == [0, 0, 0, 0], ("w1 first row should vanish", mat1[0]))
    rk1 = rank_mod_q(mat1, q1)
    require(rk1 <= 2, ("w1 rank should be <= 2", rk1))

    # Witness 2: Shape (3, 4, 2, 3), q = 5, m = 3
    w2_shape = (3, 4, 2, 3)
    a2, b2, c2, d2 = w2_shape
    k2 = Poly(list(reversed(coeff_asc(c2, d2, b2 - 1))), m_sym, domain=ZZ)
    p2 = Poly(list(reversed(p2_asc(a2, b2, c2, d2))), m_sym, domain=ZZ)
    q2, m2 = 5, 3
    require(q2 > max(w2_shape), "w2 exceeds max(shape)")
    require(not (q2 > max(a2 + 1, b2 + 1, c2, d2)), "w2 must be excluded by strong threshold")
    require(int(k2.eval(m2)) % q2 == 0 and int(p2.eval(m2)) % q2 == 0, "w2 K0=P2=0 mod 5")
    mat2 = [
        [0, -coeff_val(c2, d2, b2 + 1, m2) % q2, coeff_val(c2 - 2, d2, b2 - 1, m2) % q2, coeff_val(c2, d2 - 2, b2 - 1, m2) % q2],
        [-coeff_val(c2, d2, b2 - 2, m2) % q2, -coeff_val(c2, d2, b2, m2) % q2, coeff_val(c2 - 2, d2, b2 - 2, m2) % q2, coeff_val(c2, d2 - 2, b2 - 2, m2) % q2],
        [-coeff_val(c2, d2, b2 - 3, m2) % q2, 0, coeff_val(c2 - 2, d2, b2 - 3, m2) % q2, coeff_val(c2, d2 - 2, b2 - 3, m2) % q2],
    ]
    expected_mat2 = [[0, 3, 2, 3], [4, 4, 2, 2], [4, 0, 4, 0]]
    require(mat2 == expected_mat2, ("w2 matrix mismatch", mat2))
    abc_minor = det3_mod_q([row[:3] for row in mat2], q2)
    require(abc_minor == 4, ("w2 A,B,C minor mismatch", abc_minor))
    rk2 = rank_mod_q(mat2, q2)
    require(rk2 == 3, ("w2 rank should be 3", rk2))

    # Independent edge-scope finite census matching kernel_scope.py
    edge_roots = 0
    edge_rank3 = 0
    for a in range(2, 12):
        for b in range(2, 12):
            for c in range(1, a + b - 2):
                d = a + b - c - 2
                if min(a, b) > 2 and min(c, d) > 1:
                    continue
                for q in range(max(a + 1, b + 1, c, d) + 1, 50):
                    if not is_small_prime(q):
                        continue
                    for mv in range(2, q):
                        if coeff_val(c, d, b - 1, mv) % q:
                            continue
                        mat = [
                            [0, -coeff_val(c, d, b + 1, mv), coeff_val(c - 2, d, b - 1, mv), coeff_val(c, d - 2, b - 1, mv)],
                            [-coeff_val(c, d, b - 2, mv), -coeff_val(c, d, b, mv), coeff_val(c - 2, d, b - 2, mv), coeff_val(c, d - 2, b - 2, mv)],
                            [-coeff_val(c, d, b - 3, mv), 0, coeff_val(c - 2, d, b - 3, mv), coeff_val(c, d - 2, b - 3, mv)],
                        ]
                        v = [mv * a * (a + 1), -b * (b + 1), (mv - 1) * c * (c - 1), -mv * (mv - 1) * d * (d - 1)]
                        require(all(sum(x * y for x, y in zip(row, v)) % q == 0 for row in mat), "edge kernel")
                        rk = rank_mod_q(mat, q)
                        p2_val = p_eval_mod(p2_asc(a, b, c, d), mv, q)
                        require((rk == 3) == (p2_val != 0), ("edge rank criterion", (a, b, c, d), q, mv))
                        if rk == 3:
                            require(any(x % q != 0 for x in v), "rank 3 must have nonzero 1D kernel vector")
                            edge_rank3 += 1
                        edge_roots += 1

    require(edge_roots == 2777, ("expected 2777 edge roots", edge_roots))
    return {
        "witness_2_5_2_3": {"gcd": "2*m+3", "q": q1, "m": m1, "row0_zero": True, "rank": rk1},
        "witness_3_4_2_3": {"q": q2, "m": m2, "abc_minor_mod5": abc_minor, "rank": rk2, "excluded_by_strong_threshold": True},
        "edge_census_roots": edge_roots,
        "edge_census_rank3": edge_rank3,
        "edge_census_rank_le2": edge_roots - edge_rank3,
    }


def main():
    t0 = time.monotonic_ns()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    w76_ledger_path = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
        "wave76", "review", "rank", "m2-support-ledger.json",
    )
    require(w76_ledger_path.is_file(), f"missing Wave 76 ledger: {w76_ledger_path}")
    kernel_scope_md = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
        "wave80", "review", "council", "KERNEL_SCOPE.md",
    )
    require(kernel_scope_md.is_file(), f"missing KERNEL_SCOPE.md: {kernel_scope_md}")

    floats, asserts, divs = ast_audit_self(__file__)
    require(floats == 0 and asserts == 0 and divs == 0, f"AST audit failed: {(floats, asserts, divs)}")

    canon_shapes = [(a, 11, a + 9 - d, d) for a in range(3, 12) for d in range(2, (a + 9) // 2 + 1)]
    require(len(canon_shapes) == 61 and len(set(canon_shapes)) == 61, "canonical shape count mismatch")

    m_sym = Symbol("m")
    non_centered_exceptions = 0
    centering_pairs = 0
    centering_roots = 0
    rank3_nonzero_kernel_verified = 0

    found_keys = set()
    generic_m_neg1_shapes = []
    resultant_primes = set()
    largest_resultant_prime = 0
    max_cubic_resultant_bits = 0

    for sh in canon_shapes:
        a, b, c, d = sh
        k_asc, det_asc, dk_asc = verify_centering_shape(sh)
        k_poly, p_poly, m2_asc, p2_asc_poly = verify_m2_theory_shape(sh, m_sym)

        # ODE centering check across proper primes q <= 47
        max_s = max(sh)
        for q in PROPER_PRIMES:
            if q <= max_s:
                continue
            centering_pairs += 1
            for mv in range(2, q):
                if p_eval_mod(k_asc, mv, q) == 0:
                    if p_eval_mod(det_asc, mv, q) == 0 or p_eval_mod(dk_asc, mv, q) == 0:
                        non_centered_exceptions += 1
                    centering_roots += 1
                    if q > max(a + 1, b + 1, c, d) and p_eval_mod(p2_asc_poly, mv, q) != 0:
                        mat_q = [[p_eval_mod(entry, mv, q) for entry in row] for row in m2_asc]
                        rk = rank_mod_q(mat_q, q)
                        require(rk == 3, ("expected rank 3", sh, q, mv, rk))
                        v_q = [
                            (mv * a * (a + 1)) % q,
                            (-b * (b + 1)) % q,
                            ((mv - 1) * c * (c - 1)) % q,
                            (-mv * (mv - 1) * d * (d - 1)) % q,
                        ]
                        require(any(x != 0 for x in v_q), ("zero v_ker at rank 3", sh, q, mv))
                        rank3_nonzero_kernel_verified += 1

        # Generic m = -1 rank drop check
        if k_poly.eval(-1) == 0 and p_poly.eval(-1) == 0:
            generic_m_neg1_shapes.append(list(sh))

        # Compressed 77-bit cubic resultant
        k_nt = strip_0_1_neg1(k_poly, m_sym)
        p_nt = strip_0_1_neg1(p_poly, m_sym)
        res_val = abs(int(k_nt.resultant(p_nt)))
        require(res_val > 0, ("zero resultant", sh))
        bits = res_val.bit_length()
        if bits > max_cubic_resultant_bits:
            max_cubic_resultant_bits = bits

        factors = factorint(res_val)
        require(prod(int(pr) ** exp for pr, exp in factors.items()) == res_val, ("factorization mismatch", sh))

        for pr in factors:
            q = int(pr)
            require(q < TWO_POW_64, ("prime exceeds 2^64 deterministic range", q))
            require(isprime(q), ("nonprime factor", q))
            resultant_primes.add(q)
            if q > largest_resultant_prime:
                largest_resultant_prime = q
            if q <= max_s:
                continue
            g_mod = sympy_gcd(Poly(k_nt, m_sym, modulus=q), Poly(p_nt, m_sym, modulus=q))
            for f, _mult in factor_list(g_mod)[1]:
                if f.degree() != 1:
                    continue
                z = (-int(f.eval(0)) * pow(int(f.LC()), -1, q)) % q
                if z in (0, 1, q - 1):
                    continue
                require(int(k_poly.eval(z)) % q == 0 and int(p_poly.eval(z)) % q == 0, ("false root", sh, q, z))
                found_keys.add((sh, q, z))

    require(non_centered_exceptions == 0, f"non-centered exceptions: {non_centered_exceptions}")
    require(max_cubic_resultant_bits == 77, f"expected 77 bits, got {max_cubic_resultant_bits}")
    require(len(resultant_primes) == 56, f"expected 56 primes, got {len(resultant_primes)}")
    require(len(found_keys) == 75, f"expected 75 keys, got {len(found_keys)}")
    require(len(generic_m_neg1_shapes) == 4, f"expected 4 generic m=-1 shapes, got {len(generic_m_neg1_shapes)}")

    w76_data = json.loads(w76_ledger_path.read_text(encoding="utf-8"))
    w76_keys = {(tuple(item["shape"]), int(item["q"]), int(item["m"])) for item in w76_data["keys"]}
    missing_vs_w76 = sorted(w76_keys - found_keys)
    unseen_vs_w76 = sorted(found_keys - w76_keys)
    require(len(missing_vs_w76) == 0 and len(unseen_vs_w76) == 0, ("ledger mismatch", missing_vs_w76, unseen_vs_w76))

    edge_evidence = verify_kernel_scope_examples(m_sym)
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out = {
        "track": "T04",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "elapsed_ms": elapsed_ms,
        "ast_counts": {"floats": floats, "asserts": asserts, "divs": divs},
        "canonical_shapes_checked": len(canon_shapes),
        "non_centered_exceptions": non_centered_exceptions,
        "canonical_centering_pairs": centering_pairs,
        "canonical_centering_roots": centering_roots,
        "rank3_nonzero_kernel_verified": rank3_nonzero_kernel_verified,
        "max_cubic_resultant_bits": max_cubic_resultant_bits,
        "distinct_resultant_primes": len(resultant_primes),
        "largest_resultant_prime": largest_resultant_prime,
        "all_resultant_primes_lt_2p64": largest_resultant_prime < TWO_POW_64,
        "exhaustive_proper_prime_rank_drop_keys": len(found_keys),
        "generic_m_neg1_rank_drop_shapes": len(generic_m_neg1_shapes),
        "generic_m_neg1_shapes": generic_m_neg1_shapes,
        "missing_vs_w76_keys": len(missing_vs_w76),
        "unseen_vs_w76_keys": len(unseen_vs_w76),
        "kernel_scope_edge_examples_verified": True,
        "kernel_scope_evidence": edge_evidence,
        "checks": {
            "ast_0_0_0": True,
            "ode_centering_verified": True,
            "n2_p2_minor_factorization_verified": True,
            "universal_v_ker_verified": True,
            "cubic_resultant_77bit_verified": True,
            "all_primes_lt_2p64_deterministic": True,
            "exact_75_keys_matched": True,
            "generic_4_shapes_matched": True,
            "kernel_scope_verified": True,
            "rank3_means_1d_kernel_not_zero_moments": True,
        },
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
