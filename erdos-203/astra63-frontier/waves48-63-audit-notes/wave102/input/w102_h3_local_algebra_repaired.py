#!/usr/bin/env python3
"""
Wave 102 Track 5: Issue #4 Clean-Room Algebraic Repair & Independent Oracle
for P0-1, P0-2, and P0-3.

Pure-Python, zero-assert (-B and -BO safe), self-contained verification module.

Defects addressed (from Wave 63 complete_beta11_h3_47_48_and_cofactors.py):
  P0-1: Incompatible branch intersections (v3 = 0 vs v3 != 0)
        -> Must combine candidate prime supports by union (lcm), never gcd.
  P0-2: Wrong projective root for Q(t1, t2) = t2 * (bq*t1 + cq*t2), bq != 0
        -> Finite root is (-cq * inv(bq, q) % q, 1), NOT (1, -cq/bq).
  P0-3: Repeated-factor term (i2 == i3) in RHS5 4-factor product convolution
        -> Exclude i2 == i3; independently verify via direct 4-polynomial
           multiplication in F_q[x, y, eps2, eps3] / (eps2^2, eps3^2).
"""

import ast
import json
import math
import os
import random
import sys
import warnings

# ---------------------------------------------------------------------------
# P0-1: Branch Support Combination (Union / LCM vs Intersection / GCD)
# ---------------------------------------------------------------------------

def _lcm(a, b):
    """Exact non-negative integer lcm (0 treated as absorbing wildcard support)."""
    a = abs(int(a))
    b = abs(int(b))
    if a == 0 or b == 0:
        return 0
    return (a // math.gcd(a, b)) * b


def _prime_factors(n):
    """Trial-division prime factor set for positive integers (0 -> None = all primes)."""
    n = abs(int(n))
    if n == 0:
        return None
    if n == 1:
        return set()
    ps = set()
    d = 2
    while d * d <= n:
        if n % d == 0:
            ps.add(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        ps.add(n)
    return ps


def intersect_branches_buggy(cof4, nonzero_constraints, zero_constraints):
    """
    Reproduces the Wave 63 defect: sequentially takes gcd of cof4 with
    nonzero-branch resultant R5*g_u3_0 and then intersects with zero-branch R6
    constraints. Unsound because W5 holds trivially on the v3=0 branch even
    when R5 != 0 mod q, and R6 (derived under v3=0) does not constrain v3 != 0.
    """
    g = abs(int(cof4))
    for c in nonzero_constraints:
        c = abs(int(c))
        if c > 0:
            g = math.gcd(g, c)
    for c in zero_constraints:
        c = abs(int(c))
        if c > 0:
            g = math.gcd(g, c)
    return g


def union_branches_repaired(cof4, nonzero_constraints, zero_constraints,
                            nonzero_rank_exc=1, zero_rank_exc=1):
    """
    Repaired P0-1 branch support combiner.

    Proof sketch:
      Let S_total = { q | q | cof4 and (W_5, W_6, ...) has a valid solution mod q }.
      Partition solutions into two mutually exclusive branches:
        B_nz : v3 != 0  => necessary condition q | gcd(cof4, c_i * rank_exc_nz) for each valid constraint c_i on B_nz.
        B_0  : v3 == 0  => W5 holds trivially; necessary condition q | gcd(cof4, z_j * rank_exc_0) for each valid constraint z_j on B_0.
      Therefore:
        S_total subseteq S(B_nz) UNION S(B_0).
      In terms of integer modulus supports (0 represents all primes dividing cof4):
        supp(B_nz) = cof4 intersected with every active nonzero constraint * nonzero_rank_exc
        supp(B_0)  = cof4 intersected with every active zero constraint * zero_rank_exc
        supp(total) = lcm(supp(B_nz), supp(B_0)).
      Taking gcd(supp(B_nz), supp(B_0)) instead of lcm erroneously drops any prime
      surviving in only one branch!
    """
    cof4 = abs(int(cof4))
    nz_exc = abs(int(nonzero_rank_exc))
    z_exc = abs(int(zero_rank_exc))

    g_nz = cof4
    for c in nonzero_constraints:
        c = abs(int(c))
        if c > 0:
            g_nz = math.gcd(g_nz, c * nz_exc) if nz_exc > 0 else g_nz

    g_0 = cof4
    for c in zero_constraints:
        c = abs(int(c))
        if c > 0:
            g_0 = math.gcd(g_0, c * z_exc) if z_exc > 0 else g_0

    if g_nz == 0 or g_0 == 0:
        return cof4 if cof4 > 0 else 0
    return _lcm(g_nz, g_0)


def verify_p0_1():
    """Verify P0-1 on Codex's toy case plus 10 synthetic multi-branch algebraic cases."""
    cases = [
        # Codex toy case from LOCAL_ALGEBRA_AUDIT.md
        {
            "name": "codex_toy_143",
            "cof4": 143,
            "nonzero": [11],
            "zero": [13],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 143,
            "expected_buggy": 1,
        },
        # 10 synthetic multi-branch cases
        {
            "name": "syn_01_disjoint_three_primes",
            "cof4": 3 * 5 * 7 * 11,
            "nonzero": [3 * 5],
            "zero": [7],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 3 * 5 * 7,
            "expected_buggy": 1,
        },
        {
            "name": "syn_02_overlapping_prime",
            "cof4": 11 * 13 * 17,
            "nonzero": [11 * 13],
            "zero": [13 * 17],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 11 * 13 * 17,
            "expected_buggy": 13,
        },
        {
            "name": "syn_03_nz_rank_exception_preserved",
            "cof4": 19 * 23 * 29,
            "nonzero": [19],
            "zero": [23],
            "nz_exc": 29,
            "z_exc": 1,
            "expected_union": 19 * 23 * 29,
            "expected_buggy": 1,
        },
        {
            "name": "syn_04_zero_rank_exception_preserved",
            "cof4": 31 * 37 * 41,
            "nonzero": [31],
            "zero": [37],
            "nz_exc": 1,
            "z_exc": 41,
            "expected_union": 31 * 37 * 41,
            "expected_buggy": 1,
        },
        {
            "name": "syn_05_multi_constraint_per_branch",
            "cof4": 5 * 7 * 11 * 13 * 17,
            "nonzero": [5 * 7 * 11, 7 * 11 * 13],
            "zero": [11 * 13 * 17, 13 * 17],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 7 * 11 * 13 * 17,
            "expected_buggy": 1,
        },
        {
            "name": "syn_06_zero_branch_unconstrained",
            "cof4": 13 * 29,
            "nonzero": [13],
            "zero": [0],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 13 * 29,
            "expected_buggy": 13,
        },
        {
            "name": "syn_07_nonzero_branch_eliminates_all",
            "cof4": 17 * 19,
            "nonzero": [23],
            "zero": [17],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 17,
            "expected_buggy": 1,
        },
        {
            "name": "syn_08_prime_power_support",
            "cof4": (7 ** 2) * (11 ** 2),
            "nonzero": [7],
            "zero": [11 ** 2],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 7 * (11 ** 2),
            "expected_buggy": 1,
        },
        {
            "name": "syn_09_both_branches_rank_exceptions",
            "cof4": 2 * 3 * 5 * 7 * 11,
            "nonzero": [2],
            "zero": [3],
            "nz_exc": 5,
            "z_exc": 7,
            "expected_union": 2 * 3 * 5 * 7,
            "expected_buggy": 1,
        },
        {
            "name": "syn_10_equal_branches",
            "cof4": 43 * 47 * 53,
            "nonzero": [43 * 47],
            "zero": [43 * 47],
            "nz_exc": 1,
            "z_exc": 1,
            "expected_union": 43 * 47,
            "expected_buggy": 43 * 47,
        },
    ]

    results = []
    all_passed = True
    for c in cases:
        u = union_branches_repaired(
            c["cof4"], c["nonzero"], c["zero"], c["nz_exc"], c["z_exc"]
        )
        b = intersect_branches_buggy(c["cof4"], c["nonzero"], c["zero"])
        # Independent prime-set oracle check
        all_p = _prime_factors(c["cof4"])
        p_nz = set(all_p)
        for val in c["nonzero"]:
            if val > 0:
                p_nz &= _prime_factors(val * c["nz_exc"]) if c["nz_exc"] > 0 else p_nz
        p_0 = set(all_p)
        for val in c["zero"]:
            if val > 0:
                p_0 &= _prime_factors(val * c["z_exc"]) if c["z_exc"] > 0 else p_0
        oracle_primes = p_nz | p_0
        u_primes = _prime_factors(u)

        ok = (u == c["expected_union"]) and (b == c["expected_buggy"]) and (u_primes == oracle_primes)
        if not ok:
            all_passed = False
        results.append({
            "name": c["name"],
            "cof4": c["cof4"],
            "union_repaired": u,
            "intersection_buggy": b,
            "oracle_primes": sorted(oracle_primes),
            "repaired_primes": sorted(u_primes),
            "dropped_primes_by_bug": sorted(u_primes - _prime_factors(b)),
            "passed": ok,
        })

    return {
        "defect": "P0-1",
        "cases_total": len(cases),
        "cases_passed": sum(1 for r in results if r["passed"]),
        "codex_toy_verified": results[0]["passed"],
        "all_passed": all_passed,
        "cases": results,
    }


# ---------------------------------------------------------------------------
# P0-2: Projective Root Fix for Q(t1, t2) = t2 * (bq*t1 + cq*t2)
# ---------------------------------------------------------------------------

def eval_q_homog(t1, t2, bq, cq, q):
    """Evaluate homogeneous Q(t1, t2) = t2 * (bq*t1 + cq*t2) mod q."""
    return (t2 * (bq * t1 + cq * t2)) % q


def projective_roots_repaired(bq, cq, q):
    """
    Repaired P0-2: exact projective roots [t1:t2] in P^1(F_q) of
    Q(t1, t2) = t2 * (bq*t1 + cq*t2) = 0 mod q, for bq != 0 mod q.
    Returns normalized list: [(1, 0), ((-cq * inv(bq, q)) % q, 1)].
    """
    bq_m = bq % q
    cq_m = cq % q
    if bq_m == 0:
        if cq_m == 0:
            return None  # identically zero
        return [(1, 0)]
    inv_bq = pow(bq_m, -1, q)
    t1_finite = ((-cq_m) * inv_bq) % q
    return [(1, 0), (t1_finite, 1)]


def projective_roots_buggy(bq, cq, q):
    """Reproduces Wave 63 defect: swaps coordinates to (1, -cq/bq)."""
    bq_m = bq % q
    cq_m = cq % q
    if bq_m == 0:
        if cq_m == 0:
            return None
        return [(1, 0)]
    inv_bq = pow(bq_m, -1, q)
    t2_wrong = ((-cq_m) * inv_bq) % q
    return [(1, 0), (1, t2_wrong)]


def _normalize_proj(t1, t2, q):
    t1 %= q
    t2 %= q
    if t2 == 0:
        return (1, 0)
    inv_t2 = pow(t2, -1, q)
    return ((t1 * inv_t2) % q, 1)


def projective_roots_bruteforce_oracle(bq, cq, q):
    """Independent brute-force enumeration over all q + 1 points of P^1(F_q)."""
    pts = [(1, 0)] + [(x, 1) for x in range(q)]
    return sorted([p for p in pts if eval_q_homog(p[0], p[1], bq, cq, q) == 0])


def verify_p0_2():
    """Exhaustive verification over q in [5, 7, 11, 13, 17, 19, 23, 29, 31]."""
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31]
    total_pairs = 0
    repaired_exact_matches = 0
    repaired_eval_zeros = 0
    buggy_false_roots = 0
    codex_check = None

    for q in primes:
        for bq in range(1, q):
            for cq in range(0, q):
                total_pairs += 1
                rep = projective_roots_repaired(bq, cq, q)
                ora = projective_roots_bruteforce_oracle(bq, cq, q)
                bug = projective_roots_buggy(bq, cq, q)

                if sorted(rep) == ora:
                    repaired_exact_matches += 1
                if all(eval_q_homog(p[0], p[1], bq, cq, q) == 0 for p in rep):
                    repaired_eval_zeros += 1

                bug_finite = bug[1]
                bug_val = eval_q_homog(bug_finite[0], bug_finite[1], bq, cq, q)
                if bug_val != 0:
                    buggy_false_roots += 1

                if q == 13 and bq == 1 and cq == 2:
                    rep_vals = [eval_q_homog(p[0], p[1], bq, cq, q) for p in rep]
                    codex_check = {
                        "q": q,
                        "bq": bq,
                        "cq": cq,
                        "repaired_roots": [list(p) for p in rep],
                        "repaired_Q_mod_q": rep_vals,
                        "buggy_finite_root": list(bug_finite),
                        "buggy_Q_mod_q": bug_val,
                        "passed": (
                            rep == [(1, 0), (11, 1)]
                            and rep_vals == [0, 0]
                            and list(bug_finite) == [1, 11]
                            and bug_val == 6
                        ),
                    }

    all_passed = (
        repaired_exact_matches == total_pairs
        and repaired_eval_zeros == total_pairs
        and codex_check is not None
        and codex_check["passed"]
    )
    return {
        "defect": "P0-2",
        "primes_tested": primes,
        "total_bq_cq_pairs": total_pairs,
        "repaired_exact_matches": repaired_exact_matches,
        "repaired_eval_zeros": repaired_eval_zeros,
        "buggy_false_roots_detected": buggy_false_roots,
        "codex_q13_check": codex_check,
        "all_passed": all_passed,
    }


# ---------------------------------------------------------------------------
# P0-3: Product Convolution RHS5 Fix & Direct 4-Polynomial Oracle
# ---------------------------------------------------------------------------

def eval_k_mod_q(u, v, cp, dp, m, q):
    """[x^u y^v] (x + y)^cp * (x + m*y)^dp mod q."""
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return 0
    total = 0
    mpow = 1
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            total = (total + math.comb(cp, c1) * math.comb(dp, s) * mpow) % q
        mpow = (mpow * m) % q
    return total


def rhs5_convolution_buggy(a, b, c, d, m, q, v2, v3):
    """
    Reproduces Wave 63 defect (lines 525-543, 801-814): allows i2 == i3 and
    adds both degree shifts (+2 and +3) to the same directional factor.
    """
    out = []
    for t in range(6):
        i = a - 1 - 5 + t
        j = b - 1 - t
        val = 0
        for i2 in range(4):
            if v2[i2] % q == 0:
                continue
            for i3 in range(4):
                if v3[i3] % q == 0:
                    continue
                ds = [0, 0, 0, 0]
                ds[i2] += 2
                ds[i3] += 3
                kp = eval_k_mod_q(i + ds[0], j + ds[1], c - ds[2], d - ds[3], m, q)
                val = (val + v2[i2] * v3[i3] * kp) % q
        out.append((-val) % q)
    return out


def rhs5_convolution_repaired(a, b, c, d, m, q, v2, v3):
    """
    Repaired P0-3: excludes same-factor terms (i2 == i3) so that in the
    product of four polynomials at most one coefficient is selected per factor.
    """
    out = []
    for t in range(6):
        i = a - 1 - 5 + t
        j = b - 1 - t
        val = 0
        for i2 in range(4):
            c2 = v2[i2] % q
            if c2 == 0:
                continue
            for i3 in range(4):
                if i2 == i3:
                    continue
                c3 = v3[i3] % q
                if c3 == 0:
                    continue
                ds = [0, 0, 0, 0]
                ds[i2] = 2
                ds[i3] = 3
                kp = eval_k_mod_q(i + ds[0], j + ds[1], c - ds[2], d - ds[3], m, q)
                val = (val + c2 * c3 * kp) % q
        out.append((-val) % q)
    return out


def _poly_mul_biv_eps(p, q_poly, mod_q):
    """
    Multiply two polynomials in F_q[x, y, eps2, eps3] / (eps2^2, eps3^2).
    Each polynomial is a dict mapping (deg_x, deg_y) -> [c00, c10, c01, c11],
    where:
      c00 = coeff of 1
      c10 = coeff of eps2
      c01 = coeff of eps3
      c11 = coeff of eps2 * eps3
    """
    res = {}
    for (x1, y1), a in p.items():
        for (x2, y2), b in q_poly.items():
            key = (x1 + x2, y1 + y2)
            cur = res.get(key)
            if cur is None:
                cur = [0, 0, 0, 0]
                res[key] = cur
            cur[0] = (cur[0] + a[0] * b[0]) % mod_q
            cur[1] = (cur[1] + a[0] * b[1] + a[1] * b[0]) % mod_q
            cur[2] = (cur[2] + a[0] * b[2] + a[2] * b[0]) % mod_q
            cur[3] = (cur[3] + a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0]) % mod_q
    return res


def _binom_power_biv(n, alpha, mod_q):
    """Expand (x + alpha*y)^n mod mod_q as dict (deg_x, deg_y) -> coeff."""
    if n < 0:
        return {}
    out = {}
    apow = 1
    for s in range(n + 1):
        out[(n - s, s)] = (math.comb(n, s) * apow) % mod_q
        apow = (apow * alpha) % mod_q
    return out


def _add_tagged_poly(target, poly, tag_idx, coeff, mod_q):
    c = coeff % mod_q
    if c == 0:
        return
    for key, val in poly.items():
        cur = target.get(key)
        if cur is None:
            cur = [0, 0, 0, 0]
            target[key] = cur
        cur[tag_idx] = (cur[tag_idx] + c * val) % mod_q


def rhs5_direct_4poly_oracle(a, b, c, d, m, q, v2, v3):
    """
    Completely independent direct 4-polynomial multiplication oracle.
    Multiplies P1 * P2 * P3 * P4 in F_q[x, y, eps2, eps3] / (eps2^2, eps3^2):
      P1(x, y) = x^5 + v2[0]*eps2*x^3 + v3[0]*eps3*x^2
      P2(x, y) = y^5 + v2[1]*eps2*y^3 + v3[1]*eps3*y^2
      P3(x, y) = (x+y)^c + v2[2]*eps2*(x+y)^(c-2) + v3[2]*eps3*(x+y)^(c-3)
      P4(x, y) = (x+my)^d + v2[3]*eps2*(x+my)^(d-2) + v3[3]*eps3*(x+my)^(d-3)
    Then reads -[eps2*eps3 * x^(a-1+t) * y^(b-1+5-t)] (P1*P2*P3*P4) mod q
    for t = 0..5. (No eval_k_mod_q used anywhere.)
    """
    p1 = {(5, 0): [1, 0, 0, 0]}
    _add_tagged_poly(p1, {(3, 0): 1}, 1, v2[0], q)
    _add_tagged_poly(p1, {(2, 0): 1}, 2, v3[0], q)

    p2 = {(0, 5): [1, 0, 0, 0]}
    _add_tagged_poly(p2, {(0, 3): 1}, 1, v2[1], q)
    _add_tagged_poly(p2, {(0, 2): 1}, 2, v3[1], q)

    p3 = {}
    _add_tagged_poly(p3, _binom_power_biv(c, 1, q), 0, 1, q)
    _add_tagged_poly(p3, _binom_power_biv(c - 2, 1, q), 1, v2[2], q)
    _add_tagged_poly(p3, _binom_power_biv(c - 3, 1, q), 2, v3[2], q)

    p4 = {}
    _add_tagged_poly(p4, _binom_power_biv(d, m, q), 0, 1, q)
    _add_tagged_poly(p4, _binom_power_biv(d - 2, m, q), 1, v2[3], q)
    _add_tagged_poly(p4, _binom_power_biv(d - 3, m, q), 2, v3[3], q)

    prod = _poly_mul_biv_eps(
        _poly_mul_biv_eps(p1, p2, q),
        _poly_mul_biv_eps(p3, p4, q),
        q,
    )

    out = []
    for t in range(6):
        dx = (a - 1 - 5 + t) + 5
        dy = (b - 1 - t) + 5
        entry = prod.get((dx, dy))
        val = entry[3] if entry is not None else 0
        out.append((-val) % q)
    return out


def verify_p0_3(num_random=250, seed=10205):
    """Verify P0-3 on Codex's counterexample plus 250+ random tests."""
    # Codex exact counterexample
    a, b, c, d, m, q = 6, 11, 10, 5, 2, 101
    v2 = (1, 0, 0, 0)
    v3 = (1, 0, 0, 0)
    codex_buggy = rhs5_convolution_buggy(a, b, c, d, m, q, v2, v3)
    codex_repaired = rhs5_convolution_repaired(a, b, c, d, m, q, v2, v3)
    codex_oracle = rhs5_direct_4poly_oracle(a, b, c, d, m, q, v2, v3)
    codex_ok = (
        codex_repaired == [0, 0, 0, 0, 0, 0]
        and codex_oracle == [0, 0, 0, 0, 0, 0]
        and codex_buggy == [96, 45, 55, 58, 95, 31]
    )

    # 250 random tests with deterministic seed
    rng = random.Random(seed)
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 61, 101]
    exact_matches = 0
    buggy_divergences = 0

    for _ in range(num_random):
        rc = rng.randint(2, 12)
        rd = rng.randint(2, 12)
        total = rc + rd + 2
        ra = rng.randint(4, max(4, total - 4))
        rb = total - ra
        rq = rng.choice(primes)
        rm = rng.randint(1, rq - 1)
        rv2 = tuple(rng.randint(0, rq - 1) for _ in range(4))
        rv3 = tuple(rng.randint(0, rq - 1) for _ in range(4))

        rep = rhs5_convolution_repaired(ra, rb, rc, rd, rm, rq, rv2, rv3)
        ora = rhs5_direct_4poly_oracle(ra, rb, rc, rd, rm, rq, rv2, rv3)
        bug = rhs5_convolution_buggy(ra, rb, rc, rd, rm, rq, rv2, rv3)

        if rep == ora:
            exact_matches += 1
        if bug != ora:
            buggy_divergences += 1

    all_passed = codex_ok and (exact_matches == num_random)
    return {
        "defect": "P0-3",
        "codex_counterexample": {
            "params": {"a": a, "b": b, "c": c, "d": d, "m": m, "q": q, "v2": list(v2), "v3": list(v3)},
            "buggy_output": codex_buggy,
            "repaired_output": codex_repaired,
            "oracle_output": codex_oracle,
            "passed": codex_ok,
        },
        "random_tests": num_random,
        "random_seed": seed,
        "exact_matches": exact_matches,
        "buggy_divergences": buggy_divergences,
        "all_passed": all_passed,
    }


def _count_asserts_in_self():
    path = os.path.abspath(__file__)
    with open(path, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=path)
    return sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))


def main():
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p0_1 = verify_p0_1()
        p0_2 = verify_p0_2()
        p0_3 = verify_p0_3(num_random=250, seed=10205)

    assert_count = _count_asserts_in_self()
    warning_count = len(caught_warnings)
    all_passed = p0_1["all_passed"] and p0_2["all_passed"] and p0_3["all_passed"] and assert_count == 0 and warning_count == 0

    report = {
        "track": "Wave 102 Track 5/10 - Issue #4 Clean-Room Algebraic Repair",
        "module": os.path.abspath(__file__),
        "python_version": sys.version,
        "optimize_flag": sys.flags.optimize,
        "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
        "assert_count": assert_count,
        "warning_count": warning_count,
        "all_passed": all_passed,
        "p0_1": p0_1,
        "p0_2": p0_2,
        "p0_3": p0_3,
    }

    report_path = "/tmp/w102_subagent5/track5_h3_p0_report.json"
    with open(report_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)

    print(json.dumps({
        "all_passed": all_passed,
        "optimize_flag": sys.flags.optimize,
        "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
        "assert_count": assert_count,
        "warning_count": warning_count,
        "p0_1_passed": f"{p0_1['cases_passed']}/{p0_1['cases_total']}",
        "p0_2_passed": f"{p0_2['repaired_exact_matches']}/{p0_2['total_bq_cq_pairs']}",
        "p0_2_codex_q13_ok": p0_2["codex_q13_check"]["passed"],
        "p0_3_random_matched": f"{p0_3['exact_matches']}/{p0_3['random_tests']}",
        "p0_3_codex_ok": p0_3["codex_counterexample"]["passed"],
        "report_path": report_path,
    }, indent=2))
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
