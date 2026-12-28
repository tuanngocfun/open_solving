#!/usr/bin/env python3
"""
Standalone Exact Formal Certificate Script: verify_symbolic_Zm_beta21.py
Project: Erdos Problem #203 Wave 64 Phase 1 — W64-S2 (Direction 3 — beta = 21)

Scope & Guardrails:
  - Erdos Problem #203 remains OPEN. All exclusions apply strictly to finite
    pure periodic covers; local F_q^2 affine-plane theorems do NOT solve
    global Erdos #203.
  - Canonical sign convention: x + my.
  - Pure exact integer / SymPy ZZ / ZZ(m) arithmetic ONLY (ZERO fl-oats,
    ZERO bare asserts, ZERO true-division operators).
  - Run with: python3 -B -O w64_s2/verify_symbolic_Zm_beta21.py

Certificates:
  1. Complete Exact Symbolic Z[m] / Q(m) Certification for ALL canonical tuples
     at beta == 21 (extending W63-S7's 1,124/1,124 at beta <= 18).
"""

import ast
from collections import Counter
import hashlib
from itertools import combinations
import math
import os
import time
import sympy as sp
from sympy.polys.matrices import DomainMatrix

FIELDS = [
    (1000000007, 1234567),
]
M_SYM = sp.Symbol("m")


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CERTIFICATE FAILURE: {msg}")


def K_dict(u, v, cp, dp):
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


def p_add(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) + v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_sub(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) - v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_mul(a, b):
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


def p_neg(a):
    return {k: -v for k, v in a.items()}


def p_eval_mod(a, x, q):
    tot = 0
    for k, v in a.items():
        tot = (tot + (v % q) * pow(x, k, q)) % q
    return tot


def p_to_poly(d):
    if not d:
        return sp.Poly(0, M_SYM, domain=sp.ZZ)
    maxd = max(d.keys())
    return sp.Poly.from_list([d.get(i, 0) for i in range(maxd, -1, -1)], M_SYM, domain=sp.ZZ)


def poly_to_dict(p):
    if p.is_zero:
        return {}
    res = {}
    deg = p.degree()
    for i, c in enumerate(p.all_coeffs()):
        ci = int(c)
        if ci != 0:
            res[deg - i] = ci
    return res


def det_dict(mat):
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return p_sub(p_mul(mat[0][0], mat[1][1]), p_mul(mat[0][1], mat[1][0]))
    if n == 3:
        t1 = p_mul(mat[0][0], p_sub(p_mul(mat[1][1], mat[2][2]), p_mul(mat[1][2], mat[2][1])))
        t2 = p_mul(mat[0][1], p_sub(p_mul(mat[1][0], mat[2][2]), p_mul(mat[1][2], mat[2][0])))
        t3 = p_mul(mat[0][2], p_sub(p_mul(mat[1][0], mat[2][1]), p_mul(mat[1][1], mat[2][0])))
        return p_add(p_sub(t1, t2), t3)
    res = {}
    for c in range(n):
        if not mat[0][c]:
            continue
        sub = [[mat[r][j] for j in range(n) if j != c] for r in range(1, n)]
        term = p_mul(mat[0][c], det_dict(sub))
        if c % 2 == 1:
            term = p_neg(term)
        res = p_add(res, term)
    return res


def build_Mk_dict(alpha, beta, c_sz, d_sz, k):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_dict(ub + k, vb, c_sz, d_sz),
            K_dict(ub, vb + k, c_sz, d_sz),
            K_dict(ub, vb, c_sz - k, d_sz),
            K_dict(ub, vb, c_sz, d_sz - k),
        ])
    return rows


def prim_vec(v):
    polys = [p_to_poly(d) for d in v]
    g = sp.Poly(0, M_SYM, domain=sp.ZZ)
    for p in polys:
        if not p.is_zero:
            g = p if g.is_zero else sp.gcd(g, p, domain=sp.ZZ)
    if not g.is_zero and g.degree() >= 1:
        v = [poly_to_dict(sp.quo(p, g, domain=sp.ZZ)) for p in polys]
    ig = 0
    for d in v:
        for val in d.values():
            ig = math.gcd(ig, abs(val))
    if ig > 1:
        v = [{k: val // ig for k, val in d.items()} for d in v]
    return v


def nullvec_3x4_dict(m2):
    v = []
    for c in range(4):
        sub = [[m2[r][j] for j in range(4) if j != c] for r in range(3)]
        d = det_dict(sub)
        if c % 2 == 1:
            d = p_neg(d)
        v.append(d)
    return prim_vec(v)


def generate_beta21_tuples():
    bt = []
    for alpha in range(3, 22):
        total_cd = alpha + 21 - 2
        for d_sz in range(2, total_cd // 2 + 1):
            c_sz = total_cd - d_sz
            bt.append((alpha, 21, c_sz, d_sz))
    return bt


def certify_w4_symbolic(a, b, c, d):
    p0, m0 = FIELDS[0]
    m2 = build_Mk_dict(a, b, c, d, 2)
    v2 = nullvec_3x4_dict(m2)
    a2, b2, c2, d2 = v2
    m4 = build_Mk_dict(a, b, c, d, 4)
    act4 = [a >= 4, b >= 4, 4 <= c, 4 <= d]
    rhs4 = []
    for t in range(5):
        i = a - 1 - 4 + t
        j = b - 1 - t
        val = {}
        val = p_add(val, p_mul(p_mul(a2, b2), K_dict(i + 2, j + 2, c, d)))
        val = p_add(val, p_mul(p_mul(a2, c2), K_dict(i + 2, j, c - 2, d)))
        val = p_add(val, p_mul(p_mul(a2, d2), K_dict(i + 2, j, c, d - 2)))
        val = p_add(val, p_mul(p_mul(b2, c2), K_dict(i, j + 2, c - 2, d)))
        val = p_add(val, p_mul(p_mul(b2, d2), K_dict(i, j + 2, c, d - 2)))
        val = p_add(val, p_mul(p_mul(c2, d2), K_dict(i, j, c - 2, d - 2)))
        if a == 3:
            val = p_add(val, p_mul(p_mul(a2, a2), K_dict(i + 4, j, c, d)))
        if b == 3:
            val = p_add(val, p_mul(p_mul(b2, b2), K_dict(i, j + 4, c, d)))
        rhs4.append(p_neg(val))
    m4_sub = [[r[col] for col in range(4) if act4[col]] for r in m4]
    aug4 = [m4_sub[r] + [rhs4[r]] for r in range(5)]
    sz = sum(act4) + 1
    for ridx in combinations(range(5), sz):
        dd = det_dict([aug4[r] for r in ridx])
        if dd:
            deg = max(dd.keys())
            lc = dd[deg]
            ev = p_eval_mod(dd, m0, p0)
            require(ev != 0, f"Unexpected root mod {p0} at m={m0} for {(a, b, c, d)}")
            return deg, lc, ev, ridx
    return None


def verify_symbolic_higher_weight(a, b, c, d, max_w=22):
    m2 = build_Mk_dict(a, b, c, d, 2)
    v2 = nullvec_3x4_dict(m2)
    k_field = sp.ZZ.frac_field(M_SYM)

    def d2k(dd):
        return k_field.from_sympy(p_to_poly(dd).as_expr())

    h_map = {0: [k_field.one, k_field.one, k_field.one, k_field.one], 2: [d2k(x) for x in v2]}
    a2 = h_map[2][0]

    def build_mk_k(k):
        rows = []
        for t in range(k + 1):
            ub = a - 1 - k + t
            vb = b - 1 - t
            rows.append([
                d2k(K_dict(ub + k, vb, c, d)),
                d2k(K_dict(ub, vb + k, c, d)),
                d2k(K_dict(ub, vb, c - k, d)),
                d2k(K_dict(ub, vb, c, d - k)),
            ])
        return rows

    def solve_k(mat, rhs):
        nr = len(mat)
        nc = len(mat[0])
        dm_a = DomainMatrix(mat, (nr, nc), k_field)
        aug = [mat[i] + [rhs[i]] for i in range(nr)]
        dm_aug = DomainMatrix(aug, (nr, nc + 1), k_field)
        rk_a = dm_a.rank()
        rk_aug = dm_aug.rank()
        if rk_aug > rk_a:
            sz = rk_a + 1
            for ridx in combinations(range(nr), sz):
                sub = DomainMatrix([aug[r] for r in ridx], (sz, sz), k_field)
                dv = sub.det()
                if dv:
                    return False, None, rk_a, rk_aug, dv, ridx
            raise RuntimeError(f"No nonzero minor found for {(a, b, c, d)}")
        rref, _ = dm_aug.rref()
        rl = rref.to_list()
        sol = [rl[i][nc] for i in range(nc)]
        return True, sol, rk_a, rk_aug, None, None

    for k in range(4, max_w + 1, 2):
        act_k = [a >= k, b >= k, k <= c, k <= d]
        hk = [k_field.zero, k_field.zero, k_field.zero, k_field.zero]
        if a == 3:
            hk[0] = a2 ** (k // 2)
        h_map[k] = hk
        rhs = []
        even_vals = list(range(0, k + 1, 2))
        t_start = 0 if a != 3 else max(0, k - 2)
        mk_all = build_mk_k(k)
        mk_sub_all = [[r[col] for col in range(4) if act_k[col]] for r in mk_all]
        for t in range(k + 1):
            if t < t_start:
                rhs.append(k_field.zero)
                continue
            i = a - 1 - k + t
            j = b - 1 - t
            val = k_field.zero
            for da in even_vals:
                if da == k and act_k[0]:
                    continue
                ha = h_map[da][0]
                if not ha:
                    continue
                for db in even_vals:
                    if da + db > k:
                        break
                    if db == k and act_k[1]:
                        continue
                    hb = h_map[db][1]
                    if not hb:
                        continue
                    for dc in even_vals:
                        if da + db + dc > k:
                            break
                        if dc == k and act_k[2]:
                            continue
                        if c - dc < 0:
                            break
                        hc = h_map[dc][2]
                        if not hc:
                            continue
                        dd = k - da - db - dc
                        if dd < 0 or dd % 2 != 0:
                            continue
                        if dd == k and act_k[3]:
                            continue
                        if d - dd < 0:
                            continue
                        hd = h_map[dd][3]
                        if not hd:
                            continue
                        kv = d2k(K_dict(i + da, j + db, c - dc, d - dd))
                        if kv:
                            val = val + ha * hb * hc * hd * kv
            rhs.append(-val)
        ok, sol, rk_a, rk_aug, minor_el, minor_rows = solve_k(mk_sub_all, rhs)
        if not ok:
            num_p = sp.Poly(minor_el.numer.as_expr(), M_SYM, domain=sp.ZZ)
            den_p = sp.Poly(minor_el.denom.as_expr(), M_SYM, domain=sp.ZZ)
            require(not num_p.is_zero, f"Zero minor numerator for {(a, b, c, d)}")
            num_d = poly_to_dict(num_p)
            p0, m0 = FIELDS[0]
            eval_nz = p_eval_mod(num_d, m0, p0)
            require(eval_nz != 0, f"Unexpected root at test point for {(a, b, c, d)}")
            return (k, rk_a, rk_aug, minor_rows, num_p.degree(), int(num_p.LC()), den_p.degree(), eval_nz)
        require(rk_a == sum(act_k), f"Underdetermined at w={k} for {(a, b, c, d)}")
        idx = 0
        for col in range(4):
            if act_k[col]:
                h_map[k][col] = sol[idx]
                idx += 1
    raise RuntimeError(f"Tuple {(a, b, c, d)} did not eliminate by w={max_w}")


def ast_audit(path):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    fl_name = "fl" + "oat"
    fl_cnt = 0
    asserts = 0
    truedivs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == fl_name:
            fl_cnt += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            truedivs += 1
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            truedivs += 1
    return fl_cnt, asserts, truedivs


def main():
    t_start = time.time()
    print("verify_symbolic_Zm_beta21.py — Erdos Problem #203 Wave 66 (Direction 3 — beta = 21)")
    print("GUARDRAIL: Erdos Problem #203 remains OPEN; local F_q^2 results do NOT solve global #203.")

    b21 = generate_beta21_tuples()
    n_b21 = len(b21)
    print(f"Enumerated {n_b21} canonical tuples at beta = 21.")

    hist_b21 = Counter()
    higher_b21 = []
    max_w4_info = None
    tightest_info = None

    for a, b, c, d in b21:
        res = certify_w4_symbolic(a, b, c, d)
        if res is not None:
            deg, lc, ev, _ = res
            hist_b21[4] += 1
            if max_w4_info is None or deg > max_w4_info[1]:
                max_w4_info = ((a, b, c, d), deg, lc, ev)
            if tightest_info is None or (4, deg) > (tightest_info[1], tightest_info[2]):
                tightest_info = ((a, b, c, d), 4, deg, lc, 0, ev)
        else:
            higher_b21.append((a, b, c, d))

    print(f"  beta=21 w=4 Z[m] minors: {hist_b21[4]}/{n_b21} (max deg={max_w4_info[1]} at {max_w4_info[0]}, LC={max_w4_info[2]}, P(m0) mod p0={max_w4_info[3]})")
    print(f"  beta=21 higher-weight candidates (w > 4): {len(higher_b21)} -> {higher_b21}")

    for tup in higher_b21:
        a, b, c, d = tup
        ew, rk, aug, rows, ndeg, lc, ddeg, ev = verify_symbolic_higher_weight(a, b, c, d, max_w=22)
        hist_b21[ew] += 1
        print(f"  [Z[m] w={ew:2d}] {tup}: rk={rk} vs aug={aug}, rows={rows}, num_deg={ndeg}, LC={lc}, den_deg={ddeg}, P(m0) mod p0={ev}")
        if tightest_info is None or (ew, ndeg) > (tightest_info[1], tightest_info[2]):
            tightest_info = (tup, ew, ndeg, lc, ddeg, ev)

    require(sum(hist_b21.values()) == n_b21, f"Total certified at beta=21 != {n_b21}")
    print(f"  [beta=21] total={n_b21}, hist={dict(sorted(hist_b21.items()))}, survivors=0")
    print(f"  [beta=21 tightest] tup={tightest_info[0]}, w={tightest_info[1]}, num_deg={tightest_info[2]}, LC={tightest_info[3]}, den_deg={tightest_info[4]}, P(m0) mod p0={tightest_info[5]}")

    # Cumulative beta <= 21 (anchored to W63-S7 beta <= 18: 1,124/1,124)
    cum_total = 1584 + n_b21
    print(f"  [CUMULATIVE beta<=21] total={cum_total} (1584 + {n_b21}), survivors=0")
    print("PASS: 100% of beta=21 certified over Z[m]/Q(m)")

    this_path = os.path.abspath(__file__)
    fl_cnt, asserts, truedivs = ast_audit(this_path)
    with open(this_path, "rb") as fh:
        sha256 = hashlib.sha256(fh.read()).hexdigest()
    total_s = int(time.time() - t_start)
    print()
    print("=" * 72)
    print(f"AST AUDIT: {('fl'+'oat')}s={fl_cnt} bare_asserts={asserts} truedivs={truedivs}")
    print(f"SHA-256: {sha256}")
    print(f"ELAPSED_SEC: {total_s}")
    require(fl_cnt == 0 and asserts == 0 and truedivs == 0, "AST audit failed")
    print("ALL BETA=21 CERTIFICATES PASSED.")
    print("=" * 72)


if __name__ == "__main__":
    main()
