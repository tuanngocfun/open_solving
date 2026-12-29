#!/usr/bin/env python3
"""Wave 80 Track T02: Complete exhaustive M_2(m) rank-drop classification
across all 61 canonical beta = 11 shapes at proper primes q > max(shape).

Note on matrix dimensions:
For weight w = 2, the ordinary remainder matrix M_2(m) has 3 rows indexed by
(u, v) in {(a-3, b-1), (a-2, b-2), (a-1, b-3)} and 4 columns (e_{A,2}, e_{B,2},
e_{C,2}, e_{D,2}). Its full row rank is 3 (nullity 1). A rank drop means
rank(M_2) < 3 (nullity >= 2), equivalently all four maximal 3x3 minors vanish.
"""
import ast
import json
import os
import sys
import time
from itertools import combinations
from math import comb, gcd, isqrt, prod

import sympy as sp

X = sp.Symbol("m")


def fail(msg):
    raise RuntimeError(msg)


def check_ast_000(script_path):
    with open(script_path, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=script_path)
    float_count = 0
    assert_count = 0
    div_count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_count += 1
        elif isinstance(node, ast.Assert):
            assert_count += 1
        elif isinstance(node, ast.Div):
            div_count += 1
    return {
        "floats": float_count,
        "asserts": assert_count,
        "divs": div_count,
        "ok": (float_count == 0 and assert_count == 0 and div_count == 0),
    }


def poly_zz(expr):
    return sp.Poly(expr, X, domain=sp.ZZ)


def cf(u, v, c, d):
    if u < 0 or v < 0 or c < 0 or d < 0 or u + v != c + d:
        return poly_zz(0)
    lo = max(0, v - c)
    hi = min(d, v)
    acc = 0
    for j in range(lo, hi + 1):
        acc += comb(c, v - j) * comb(d, j) * (X ** j)
    return poly_zz(acc)


def strip_01_neg1(p):
    if p.is_zero:
        return p
    cur = p
    for z in (0, 1, -1):
        lin = poly_zz(X - z)
        while cur.eval(z) == 0:
            cur = cur.exquo(lin)
    return cur


def det3_zz(mat):
    a00, a01, a02 = mat[0]
    a10, a11, a12 = mat[1]
    a20, a21, a22 = mat[2]
    t0 = a00 * (a11 * a22 - a12 * a21)
    t1 = a01 * (a10 * a22 - a12 * a20)
    t2 = a02 * (a10 * a21 - a11 * a20)
    return poly_zz((t0 - t1 + t2).as_expr())


def is_prime_int(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    return bool(sp.isprime(n))


def factor_int_exact(n):
    if n <= 0:
        fail("non-positive integer to factor: " + str(n))
    rem = n
    out = {}
    for p in sp.primerange(2, 1001):
        pi = int(p)
        if rem % pi == 0:
            e = 0
            while rem % pi == 0:
                rem //= pi
                e += 1
            out[pi] = e
    if rem > 1:
        rest = sp.factorint(rem)
        for p, e in rest.items():
            pi = int(p)
            ei = int(e)
            if not is_prime_int(pi):
                fail("composite factor returned: " + str(pi))
            out[pi] = out.get(pi, 0) + ei
    if prod(p ** e for p, e in out.items()) != n:
        fail("factorization product mismatch")
    return out


def mod_roots_fq(p, q):
    if p.is_zero:
        fail("identically zero polynomial mod q=" + str(q))
    if p.degree() <= 0:
        return []
    xx = sp.Poly(X, X, modulus=q)
    rr = sp.Poly(1, X, modulus=q)
    zz = xx.rem(p)
    n = q
    while n > 0:
        if n % 2 == 1:
            rr = (rr * zz).rem(p)
        zz = (zz * zz).rem(p)
        n //= 2
    h = sp.gcd(p, rr - xx)
    if h.degree() <= 0:
        return []
    fl = sp.factor_list(h)[1]
    roots = []
    for fac, _exp in fl:
        if fac.degree() != 1:
            fail("nonlinear factor in split gcd mod q=" + str(q))
        c0 = int(fac.eval(0)) % q
        lc = int(fac.LC()) % q
        roots.append((-c0 * pow(lc, -1, q)) % q)
    return sorted(set(roots))


def matrix_rank_mod_q(mat_zz, m_val, q):
    rows = [[int(entry.eval(m_val)) % q for entry in row] for row in mat_zz]
    nrows = len(rows)
    ncols = len(rows[0])
    r = 0
    for c in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if rows[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, q)
        for j in range(c, ncols):
            rows[r][j] = (rows[r][j] * inv) % q
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                for j in range(c, ncols):
                    rows[i][j] = (rows[i][j] - fac * rows[r][j]) % q
        r += 1
        if r == nrows:
            break
    return r


def main():
    t0 = time.monotonic()
    repo_dir = os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80")
    ledger76_path = os.path.join(
        repo_dir,
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave76",
        "review",
        "rank",
        "m2-support-ledger.json",
    )
    ledger77_path = os.path.join(
        repo_dir,
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave77",
        "review",
        "m2",
        "cover-counts-and-digests.json",
    )
    if not os.path.isfile(ledger76_path):
        fail("missing wave76 ledger: " + ledger76_path)
    if not os.path.isfile(ledger77_path):
        fail("missing wave77 ledger: " + ledger77_path)

    with open(ledger76_path, "r", encoding="utf-8") as fh:
        d76 = json.load(fh)
    with open(ledger77_path, "r", encoding="utf-8") as fh:
        d77 = json.load(fh)

    ledger76_keys = {
        (tuple(item["shape"]), int(item["q"]), int(item["m"]))
        for item in d76["keys"]
    }
    ledger77_keys = {
        (tuple(item["shape"]), int(item["q"]), int(item["m"]))
        for item in d77["keys"]
    }

    shapes = [
        (a, 11, a + 9 - d, d)
        for a in range(3, 12)
        for d in range(2, (a + 9) // 2 + 1)
    ]
    if len(shapes) != 61:
        fail("expected 61 canonical shapes, got " + str(len(shapes)))

    generic_m_neg1_k0 = []
    generic_m_neg1_rank_drop = []
    nongeneric_m_neg1_k0_incidences = []
    generic_non_neg1_full_rank = 0
    generic_non_neg1_rank_drop = []
    total_irr_factors = 0
    proper_factor_prime_incidences = 0
    distinct_primes = set()
    exhaustive_keys = set()
    max_resultant_bits = 0

    for t in shapes:
        a, b, c, d = t
        mx = max(t)
        k0 = cf(a - 1, b - 1, c, d)
        m2_rows = []
        for u, v in ((a - 3, b - 1), (a - 2, b - 2), (a - 1, b - 3)):
            c0 = -cf(u + 2, v, c, d) if u + 2 >= a else poly_zz(0)
            c1 = -cf(u, v + 2, c, d) if v + 2 >= b else poly_zz(0)
            c2 = cf(u, v, c - 2, d)
            c3 = cf(u, v, c, d - 2)
            m2_rows.append([c0, c1, c2, c3])

        raw_minors = [
            det3_zz([[row[j] for j in cols] for row in m2_rows])
            for cols in combinations(range(4), 3)
        ]

        # Separate m = -1 analysis
        k0_neg1 = int(k0.eval(-1))
        minor_neg1 = [int(h.eval(-1)) for h in raw_minors]
        g_neg1 = gcd(*(abs(v) for v in minor_neg1))
        if k0_neg1 == 0:
            generic_m_neg1_k0.append(list(t))
            if g_neg1 == 0:
                generic_m_neg1_rank_drop.append(list(t))
            else:
                fs_neg1 = factor_int_exact(g_neg1)
                if any(p > mx for p in fs_neg1):
                    fail("unexpected proper prime rank drop at m=-1 for " + str(t))
        else:
            fs_k_neg1 = factor_int_exact(abs(k0_neg1))
            for q in sorted(p for p in fs_k_neg1 if p > mx):
                if g_neg1 % q == 0:
                    fail("unexpected nongeneric m=-1 rank drop at " + str((t, q)))
                nongeneric_m_neg1_k0_incidences.append([list(t), q])

        # Non-{0, 1, -1} analysis over QQ[m]/(f) for each irreducible f | K0_nt
        k0_nt = strip_01_neg1(k0)
        minors_nt = [strip_01_neg1(h) for h in raw_minors]

        g_all = k0_nt
        for h in minors_nt:
            g_all = sp.gcd(g_all, h)
        if g_all.degree() == 0:
            generic_non_neg1_full_rank += 1
        else:
            generic_non_neg1_rank_drop.append(list(t))
            continue

        # Factor K0_nt into primitive irreducible factors in ZZ[m]
        _content, flist = sp.factor_list(k0_nt)
        if k0_nt.degree() > 0 and len(flist) == 0:
            fail("missing factors of K0_nt for " + str(t))

        factor_keys = set()
        for f_fac, f_exp in flist:
            total_irr_factors += 1
            f_zz = poly_zz(f_fac.as_expr())
            if f_exp != 1:
                fail("repeated factor in K0_nt for " + str(t))
            g_f = f_zz
            for h in minors_nt:
                g_f = sp.gcd(g_f, h)
            if g_f.degree() != 0:
                fail("generic rank drop on factor for " + str(t))

            res_vals = [
                abs(int(sp.resultant(f_zz, h, X)))
                for h in minors_nt
                if not h.is_zero
            ]
            r_f = gcd(*res_vals)
            if r_f <= 0:
                fail("non-positive gcd of resultants for " + str(t))
            if r_f.bit_length() > max_resultant_bits:
                max_resultant_bits = r_f.bit_length()
            fs = factor_int_exact(r_f)
            for p in fs:
                distinct_primes.add(p)
            for q in sorted(p for p in fs if p > mx):
                proper_factor_prime_incidences += 1
                g_q = sp.Poly(f_zz.as_expr(), X, modulus=q)
                for h in minors_nt:
                    g_q = sp.gcd(g_q, sp.Poly(h.as_expr(), X, modulus=q))
                for mv in mod_roots_fq(g_q, q):
                    if mv in (0, 1, q - 1):
                        continue
                    if int(k0.eval(mv)) % q != 0:
                        fail("unstripped K0 != 0 at " + str((t, q, mv)))
                    if any(int(h.eval(mv)) % q != 0 for h in raw_minors):
                        fail("unstripped minor != 0 at " + str((t, q, mv)))
                    rk = matrix_rank_mod_q(m2_rows, mv, q)
                    if rk >= 3:
                        fail("matrix rank >= 3 at " + str((t, q, mv)))
                    factor_keys.add((t, q, mv))
        exhaustive_keys.update(factor_keys)

    expected_generic_neg1 = sorted([
        [11, 11, 17, 3],
        [11, 11, 15, 5],
        [11, 11, 13, 7],
        [11, 11, 11, 9],
    ])
    expected_q17_two = {
        ((9, 11, 15, 3), 17, 12),
        ((10, 11, 15, 4), 17, 4),
    }

    unseen_vs_w76 = sorted(exhaustive_keys - ledger76_keys)
    missing_vs_w76 = sorted(ledger76_keys - exhaustive_keys)
    unseen_vs_w77_22 = sorted(ledger77_keys - exhaustive_keys)
    q17_two_present = expected_q17_two.issubset(exhaustive_keys) and expected_q17_two.issubset(ledger77_keys)
    generic_neg1_match = (sorted(generic_m_neg1_rank_drop) == expected_generic_neg1)

    if len(unseen_vs_w76) != 0 or len(missing_vs_w76) != 0:
        fail("mismatch vs wave76 75-key ledger")
    if len(unseen_vs_w77_22) != 0:
        fail("missing wave77 22-key ledger entries")
    if not q17_two_present:
        fail("missing expected q=17 points")
    if not generic_neg1_match:
        fail("generic m=-1 rank-drop shapes mismatch")
    if len(generic_non_neg1_rank_drop) != 0:
        fail("unexpected generic non-neg1 rank drop")

    ast_res = check_ast_000(__file__)
    if not ast_res["ok"]:
        fail("AST 0/0/0 check failed: " + json.dumps(ast_res))

    elapsed_ms = int((time.monotonic() - t0) * 1000)

    result = {
        "track": "T02",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "elapsed_ms": elapsed_ms,
        "matrix_note": "M_2 is 3x4 (3 rows, 4 cols); full row rank is 3 (nullity 1), rank-drop means rank < 3 (all four 3x3 minors vanish).",
        "shapes_classified": len(shapes),
        "generic_m_neg1_k0_shapes": len(generic_m_neg1_k0),
        "generic_m_neg1_rank_drop_shapes": len(generic_m_neg1_rank_drop),
        "generic_m_neg1_rank_drop_list": sorted(generic_m_neg1_rank_drop),
        "nongeneric_m_neg1_k0_incidences_no_rank_drop": len(nongeneric_m_neg1_k0_incidences),
        "generic_non_neg1_full_rank_shapes": generic_non_neg1_full_rank,
        "generic_non_neg1_rank_drop_shapes": len(generic_non_neg1_rank_drop),
        "irreducible_nontrivial_factors_checked": total_irr_factors,
        "distinct_resultant_primes": len(distinct_primes),
        "proper_factor_prime_incidences": proper_factor_prime_incidences,
        "max_factor_resultant_bits": max_resultant_bits,
        "exhaustive_proper_prime_rank_drop_keys": len(exhaustive_keys),
        "w76_ledger_keys": len(ledger76_keys),
        "w77_cover_bearing_keys": len(ledger77_keys),
        "q17_two_special_points_present": q17_two_present,
        "unseen_proper_prime_rank_drop_keys": len(unseen_vs_w76),
        "missing_vs_w76_keys": len(missing_vs_w76),
        "checks": {
            "ast_0_0_0": ast_res["ok"],
            "all_61_m2_rank_classified": (len(shapes) == 61 and generic_non_neg1_full_rank == 61),
            "m2_proper_prime_loci_enumerated": (len(exhaustive_keys) == 75 and len(unseen_vs_w76) == 0 and len(missing_vs_w76) == 0),
            "generic_m_neg1_reconciled": generic_neg1_match,
            "w77_22_subset_verified": (len(unseen_vs_w77_22) == 0),
            "q17_two_points_verified": q17_two_present,
            "no_new_proper_prime_rank_drop": (len(unseen_vs_w76) == 0),
        },
        "ast_counts": ast_res,
    }
    sys.stdout.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
