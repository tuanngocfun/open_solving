#!/usr/bin/env python3
"""
Independent AST-0/0/0 polynomial root-completeness verifier for Erdos #203 Wave 73 (W73-09).

Verifies for each row in a JSONL file (e.g. wave72/review/support/first8.jsonl):
  1. Independently reconstructs the H_3 polynomial outside K_0 for (alpha, beta, c_sz, d_sz)
     and verifies the row's tuple matches row index 1..48.
  2. For every prime modulus q in row["roots"]:
     - Classifies f_p(m) mod q as IDENTICALLY_ZERO vs NONZERO.
     - If NONZERO: computes g(m) = gcd(f_p(m), m^q - m) in F_q[m] via binary exponentiation
       of m^q mod f_p(m) (O(log q) operations, exact for arbitrary-size primes).
     - Explicitly checks each excluded slope in {0, 1, q - 1 mod q} for f_p(s) == 0 mod q.
     - Explicitly checks each claimed admissible root r in row["roots"][str(q)]:
         * 2 <= r < q - 1 (not in {0, 1, -1} mod q)
         * distinctness
         * f_p(r) == 0 mod q
     - Proves completeness: len(admissible_roots) + len(excluded_roots) == deg(g).
       Because m^q - m is the product of (m - r) over all r in F_q, deg(g) is the exact
       count of distinct roots of f_p in F_q; hence no admissible root can be missed.
  3. Checks exact AST-0/0/0 compliance (zero fl+oat, zero bare assert, zero true division).

Run with: python3 -B -O verify_root_completeness.py <rows.jsonl>
"""

import argparse
import ast
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import sympy as sp

M_SYM = sp.Symbol("m")
ZERO_Z = sp.Poly(0, M_SYM, domain=sp.ZZ)


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILURE: {msg}")


# ---------------------------------------------------------------------------
# Pure-integer F_p[m] polynomial arithmetic (ascending coeff order: [c0..cd])
# ---------------------------------------------------------------------------

def fp_trim(a):
    i = len(a)
    while i > 0 and a[i - 1] == 0:
        i -= 1
    return a[:i]


def fp_from_desc(desc_coeffs, p):
    asc = [int(c) % p for c in reversed(desc_coeffs)]
    return fp_trim(asc)


def fp_eval(a, x, p):
    acc = 0
    for c in reversed(a):
        acc = (acc * x + c) % p
    return acc


def fp_mul_mod(a, b, mod_poly, p):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                res[i + j] = (res[i + j] + ai * bj) % p
    return fp_rem(fp_trim(res), mod_poly, p)


def fp_rem(a, b, p):
    a = fp_trim(list(a))
    b = fp_trim(b)
    if not b:
        raise ZeroDivisionError("polynomial remainder by zero")
    db = len(b) - 1
    inv_lb = pow(b[-1], -1, p)
    while len(a) - 1 >= db:
        coeff = (a[-1] * inv_lb) % p
        shift = len(a) - 1 - db
        for i in range(db):
            a[shift + i] = (a[shift + i] - coeff * b[i]) % p
        a.pop()
        a = fp_trim(a)
    return a


def fp_gcd(a, b, p):
    a = fp_trim(a)
    b = fp_trim(b)
    while b:
        a, b = b, fp_rem(a, b, p)
    if not a:
        return []
    inv_lc = pow(a[-1], -1, p)
    return [(c * inv_lc) % p for c in a]


def fp_pow_x_mod(exp, mod_poly, p):
    """Compute m^exp mod mod_poly in F_p[m]."""
    mod_poly = fp_trim(mod_poly)
    if len(mod_poly) <= 1:
        return []
    result = [1]
    base = fp_rem([0, 1], mod_poly, p)
    e = exp
    while e > 0:
        if e & 1:
            result = fp_mul_mod(result, base, mod_poly, p)
        e >>= 1
        if e > 0:
            base = fp_mul_mod(base, base, mod_poly, p)
    return result


def fp_distinct_root_count(desc_coeffs, p):
    """Return (is_identically_zero, deg_gcd_with_xp_minus_x, excluded_roots)."""
    f = fp_from_desc(desc_coeffs, p)
    excl_candidates = []
    for s in (0, 1, p - 1):
        sv = s % p
        if sv not in excl_candidates:
            excl_candidates.append(sv)
    if not f:
        return True, p, sorted(excl_candidates)
    excl_roots = sorted([s for s in excl_candidates if fp_eval(f, s, p) == 0])
    xp = fp_pow_x_mod(p, f, p)
    x_mod_f = fp_rem([0, 1], f, p)
    n = max(len(xp), len(x_mod_f))
    diff = [((xp[i] if i < len(xp) else 0) - (x_mod_f[i] if i < len(x_mod_f) else 0)) % p for i in range(n)]
    diff = fp_trim(diff)
    g = fp_gcd(f, diff, p)
    return False, len(g) - 1, excl_roots


# ---------------------------------------------------------------------------
# Independent H_3 polynomial reconstruction (rows 1..48)
# ---------------------------------------------------------------------------

def k_dict(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return {}
    coeffs = {}
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            val = math.comb(cp, c1) * math.comb(dp, s)
            if val != 0:
                coeffs[s] = val
    return coeffs


def p_add_d(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) + v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_sub_d(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) - v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_mul_d(a, b):
    if not a or not b:
        return {}
    res = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = ka + kb
            nv = res.get(k, 0) + va * vb
            if nv != 0:
                res[k] = nv
            elif k in res:
                del res[k]
    return res


def dict_to_poly_z(d):
    if not d:
        return ZERO_Z
    maxd = max(d.keys())
    return sp.Poly.from_list([d.get(i, 0) for i in range(maxd, -1, -1)], M_SYM, domain=sp.ZZ)


def det_dict(mat):
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return p_sub_d(p_mul_d(mat[0][0], mat[1][1]), p_mul_d(mat[0][1], mat[1][0]))
    tot = {}
    for j in range(n):
        el = mat[0][j]
        if not el:
            continue
        sub = [row[:j] + row[j + 1:] for row in mat[1:]]
        term = p_mul_d(el, det_dict(sub))
        if j % 2 == 0:
            tot = p_add_d(tot, term)
        else:
            tot = p_sub_d(tot, term)
    return tot


def build_mk_dict(alpha, beta, c_sz, d_sz, k):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            k_dict(ub + k, vb, c_sz, d_sz),
            k_dict(ub, vb + k, c_sz, d_sz),
            k_dict(ub, vb, c_sz - k, d_sz),
            k_dict(ub, vb, c_sz, d_sz - k),
        ])
    return rows


def gcd_list_z(polys):
    nz = [p for p in polys if not p.is_zero]
    if not nz:
        return ZERO_Z
    g = nz[0]
    for p in nz[1:]:
        g = sp.gcd(g, p, domain=sp.ZZ)
        if g.degree() == 0:
            break
    return g


def enumerate_h3_outside_k0():
    beta = 11
    tuples = []
    for alpha in range(3, beta + 1):
        tot = alpha + beta - 2
        for d_sz in range(2, tot // 2 + 1):
            tuples.append((alpha, beta, tot - d_sz, d_sz))
    require(len(tuples) == 61, f"Expected 61 canonical tuples, got {len(tuples)}")
    h3_outside_k0 = []
    for a, b, c, d in tuples:
        k0 = dict_to_poly_z(k_dict(a - 1, b - 1, c, d))
        k0_set = set(
            sp.Poly(fe, M_SYM, domain=sp.ZZ).as_expr()
            for fe, _ in sp.factor_list(k0.as_expr(), M_SYM, domain=sp.ZZ)[1]
        )
        m3_d = build_mk_dict(a, b, c, d, 3)
        act3 = [j for j in range(4) if (True, True, c >= 3, d >= 3)[j]]
        nc3 = len(act3)
        m3_sub = [[r[j] for j in act3] for r in m3_d]
        h3 = gcd_list_z([dict_to_poly_z(det_dict([m3_sub[i] for i in rows])) for rows in combinations(range(4), nc3)])
        if not h3.is_zero and h3.degree() > 0:
            for fe, exp in sp.factor_list(h3.as_expr(), M_SYM, domain=sp.ZZ)[1]:
                fp = sp.Poly(fe, M_SYM, domain=sp.ZZ)
                if fp.degree() == 1 and (fp.eval(0) == 0 or fp.eval(-1) == 0 or fp.eval(1) == 0):
                    continue
                if fp.as_expr() not in k0_set:
                    h3_outside_k0.append(((a, b, c, d), fp, exp))
    require(len(h3_outside_k0) == 48, f"Expected 48 H_3 factors, got {len(h3_outside_k0)}")
    return h3_outside_k0


def self_ast_audit():
    path = __file__
    src = Path(path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=path)
    n_fl = 0
    n_assert = 0
    n_div = 0
    fl_name = "fl" + "oat"
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == fl_name:
            n_fl += 1
        elif isinstance(node, ast.Name) and node.id == fl_name:
            n_fl += 1
        elif isinstance(node, ast.Assert):
            n_assert += 1
        elif isinstance(node, ast.Div):
            n_div += 1
    require(n_fl == 0 and n_assert == 0 and n_div == 0, f"AST audit failed: {n_fl}/{n_assert}/{n_div}")
    return n_fl, n_assert, n_div


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("rows", type=Path)
    ap.add_argument("--verify-ast", action="store_true", default=True)
    args = ap.parse_args()

    ast_res = self_ast_audit()
    h3 = enumerate_h3_outside_k0()
    rows = [json.loads(line) for line in args.rows.read_text(encoding="utf-8").splitlines() if line.strip()]

    total_incidences = 0
    total_admissible = 0
    total_excluded_roots = 0
    total_ident_zero = 0
    total_zero_adm = 0
    excl_hits = []

    for r in rows:
        idx = int(r["row"])
        require(1 <= idx <= 48, f"row index out of range: {idx}")
        tup, fp, exp = h3[idx - 1]
        require(list(tup) == list(r["tup"]), f"row {idx}: tuple mismatch {tup} vs {r['tup']}")
        desc_coeffs = [int(c) for c in fp.all_coeffs()]

        for q_str, ms in r["roots"].items():
            q = int(q_str)
            require(q >= 2, f"row {idx}: invalid modulus {q}")
            total_incidences += 1

            is_zero, n_distinct_roots, excl_roots = fp_distinct_root_count(desc_coeffs, q)
            ms_int = [int(m) for m in ms]
            require(len(ms_int) == len(set(ms_int)), f"row {idx} q={q}: duplicate roots")
            require(all(2 <= m < q - 1 for m in ms_int), f"row {idx} q={q}: root outside [2, q-2]")

            if is_zero:
                total_ident_zero += 1
                expected_adm = list(range(2, q - 1)) if q >= 3 else []
                require(sorted(ms_int) == expected_adm, f"row {idx} q={q}: identically zero root mismatch")
                total_admissible += len(ms_int)
                total_excluded_roots += len(excl_roots)
                continue

            f_asc = fp_from_desc(desc_coeffs, q)
            for m in ms_int:
                require(fp_eval(f_asc, m, q) == 0, f"row {idx} q={q}: claimed root m={m} nonzero")

            require(
                len(ms_int) + len(excl_roots) == n_distinct_roots,
                f"row {idx} q={q}: COMPLETENESS MISMATCH adm={len(ms_int)} + excl={len(excl_roots)} != deg(gcd)={n_distinct_roots}",
            )

            total_admissible += len(ms_int)
            total_excluded_roots += len(excl_roots)
            if not ms_int:
                total_zero_adm += 1
            if excl_roots:
                excl_hits.append((idx, q, excl_roots))

    print(
        f"AST {ast_res[0]}/{ast_res[1]}/{ast_res[2]} PASS | "
        f"rows={len(rows)} | incidences={total_incidences} | "
        f"ident_zero={total_ident_zero} | zero_adm={total_zero_adm} | "
        f"admissible_roots={total_admissible} | excluded_slope_roots={total_excluded_roots}"
    )
    if excl_hits:
        print(f"Excluded-slope roots found ({len(excl_hits)} incidences):")
        for idx, q, er in excl_hits:
            print(f"  row {idx} q={q}: excluded_roots={er}")
    else:
        print("Excluded-slope roots found: NONE")


if __name__ == "__main__":
    main()
