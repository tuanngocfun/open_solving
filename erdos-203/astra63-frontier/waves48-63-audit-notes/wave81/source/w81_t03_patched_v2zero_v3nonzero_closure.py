#!/usr/bin/env python3
"""Wave 81 Track 3: Canonical Patched v_2 = 0, v_3 != 0 proper-prime closure on all 61
canonical beta=11 shapes over K_0(m) with weights 6, 8, 9 reciprocal conditions and
certificate-only deterministic primality verification.

Strict invariants:
  - Honors ERDOS_REPO_DIR (default: /tmp/repo_w80).
  - Fail-closed via require().
  - AST 0/0/0: 0 float literals, 0 ast.Assert statements, 0 ast.Div operators.
  - Emits EXACTLY ONE JSON object line on stdout.
"""

import ast
from functools import lru_cache
from itertools import combinations
import json
import math
import os
from pathlib import Path
import time

import sympy as sp
from sympy.ntheory.residue_ntheory import sqrt_mod
from sympy.polys.densearith import dup_add, dup_mul, dup_neg, dup_rem
from sympy.polys.euclidtools import dup_gcdex, dup_resultant
from sympy.polys.galoistools import gf_gcd, gf_pow_mod

M_SYM = sp.Symbol("m")
ZERO_Z = sp.Poly(0, M_SYM, domain=sp.ZZ)
SMALL_PRIMES_11 = (2, 3, 5, 7, 11)
MR64_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
TWO_POW_64 = 1 << 64


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED: {msg}")


def self_ast_audit(script_path):
    src = Path(script_path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(script_path))
    n_float = 0
    n_assert = 0
    n_div = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            n_float += 1
        elif isinstance(node, ast.Assert):
            n_assert += 1
        elif isinstance(node, ast.Div):
            n_div += 1
    require(
        n_float == 0 and n_assert == 0 and n_div == 0,
        f"AST audit failed: floats={n_float}, asserts={n_assert}, divs={n_div}",
    )
    return {"floats": n_float, "asserts": n_assert, "divs": n_div}


def mr64(n):
    if n < 2 or n >= TWO_POW_64:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = 0
    while d % 2 == 0:
        d = d // 2
        s += 1
    for base in MR64_BASES:
        a = base % n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        passed = False
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                passed = True
                break
        if not passed:
            return False
    return True


def verify_prime_cert(cert):
    n = int(cert["n"])
    if n < TWO_POW_64:
        return mr64(n)
    fac = cert["factors"]
    subs = cert["subcerts"]
    wit = cert["witnesses"]
    if math.prod(int(p) ** int(e) for p, e in fac.items()) != n - 1:
        return False
    if set(fac.keys()) != set(subs.keys()) or set(fac.keys()) != set(wit.keys()):
        return False
    for p_str, exp in fac.items():
        p_int = int(p_str)
        if int(exp) < 1:
            return False
        if int(subs[p_str]["n"]) != p_int:
            return False
        if not verify_prime_cert(subs[p_str]):
            return False
        a = int(wit[p_str])
        if not (1 < a < n and pow(a, n - 1, n) == 1 and math.gcd(pow(a, (n - 1) // p_int, n) - 1, n) == 1):
            return False
    return True


def load_and_verify_certificates(repo_root):
    cert_dir = repo_root.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave80", "review", "m3"
    )
    products_path = cert_dir.joinpath("factor_products.json")
    certs_path = cert_dir.joinpath("factor_certificates.json")
    require(products_path.exists(), f"Missing factor_products.json: {products_path}")
    require(certs_path.exists(), f"Missing factor_certificates.json: {certs_path}")

    products = json.loads(products_path.read_text(encoding="utf-8"))
    certs_payload = json.loads(certs_path.read_text(encoding="utf-8"))
    certs = certs_payload["certs"]

    require(len(products) == 57, f"Expected 57 residual entries in factor_products.json, got {len(products)}")
    require(int(certs_payload["residuals"]) == 57, f"Expected residuals=57, got {certs_payload['residuals']}")
    require(int(certs_payload["distinct_primes"]) == 92, f"Expected distinct_primes=92, got {certs_payload['distinct_primes']}")
    require(len(certs) == 92, f"Expected 92 prime certs, got {len(certs)}")

    for r_str, fac in products.items():
        r_int = int(r_str)
        prod = 1
        for p_str, e in fac.items():
            e_int = int(e)
            require(e_int >= 1, f"Non-positive exponent for {p_str} in {r_str}")
            require(p_str in certs, f"Missing prime cert for {p_str} (residual {r_str})")
            prod *= int(p_str) ** e_int
        require(prod == r_int, f"Residual product mismatch in factor_products.json for {r_str}")

    for p_str, cert in certs.items():
        require(int(cert["n"]) == int(p_str), f"Cert key/n mismatch for {p_str}")
        require(verify_prime_cert(cert), f"Prime certificate verification failed for {p_str}")

    return products, certs


def factor_from_certificates(n, products, certs):
    key = str(int(n))
    require(key in products, f"Residual missing from certificate-only factor_products.json: {key}")
    fac = products[key]
    prod = 1
    primes = []
    for p_str, e in fac.items():
        p_int = int(p_str)
        e_int = int(e)
        require(e_int >= 1, f"Invalid exponent for prime {p_str} in residual {key}")
        require(p_str in certs, f"Missing certificate for prime {p_str} in residual {key}")
        prod *= p_int ** e_int
        primes.append(p_int)
    require(prod == int(n), f"Certificate-only factorization product mismatch for {n}")
    return sorted(primes)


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


def det_d(mat):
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
        sub = [row[:j] + row[j + 1 :] for row in mat[1:]]
        term = p_mul_d(el, det_d(sub))
        tot = p_add_d(tot, term) if j % 2 == 0 else p_sub_d(tot, term)
    return tot


def d2dup(d):
    if not d:
        return []
    md = max(d.keys())
    return [d.get(i, 0) for i in range(md, -1, -1)]


def d2p_z(d):
    if not d:
        return ZERO_Z
    return sp.Poly.from_list(d2dup(d), M_SYM, domain=sp.ZZ)


def build_mk_d(a, b, c, d, k):
    rows = []
    for t in range(k + 1):
        ub = a - 1 - k + t
        vb = b - 1 - t
        rows.append([
            k_dict(ub + k, vb, c, d),
            k_dict(ub, vb + k, c, d),
            k_dict(ub, vb, c - k, d),
            k_dict(ub, vb, c, d - k),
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


def strip_primes(n, primes):
    rem = abs(int(n))
    for p in primes:
        while rem != 0 and rem % p == 0:
            rem = rem // p
    return rem


def gf_strip(p, q):
    r = [int(x) % q for x in p]
    while r and r[0] == 0:
        r.pop(0)
    return r


def gf_eval(p, x, q):
    acc = 0
    for coef in p:
        acc = (acc * x + coef) % q
    return acc


def eval_k_fq(u, v, c, d, m, q):
    if u < 0 or v < 0 or c < 0 or d < 0 or u + v != c + d:
        return 0
    tot = 0
    mp = 1
    for s in range(d + 1):
        c1 = v - s
        if 0 <= c1 <= c:
            tot = (tot + math.comb(c, c1) * math.comb(d, s) * mp) % q
        mp = (mp * m) % q
    return tot


def build_mk_fq(a, b, c, d, k, m, q):
    rows = []
    for t in range(k + 1):
        ub = a - 1 - k + t
        vb = b - 1 - t
        rows.append([
            eval_k_fq(ub + k, vb, c, d, m, q),
            eval_k_fq(ub, vb + k, c, d, m, q),
            eval_k_fq(ub, vb, c - k, d, m, q),
            eval_k_fq(ub, vb, c, d - k, m, q),
        ])
    return rows


def rref_fq(mat, q):
    R = [row[:] for row in mat]
    nr = len(R)
    nc = len(R[0])
    pivs = []
    r = 0
    for col in range(nc):
        pr = next((i for i in range(r, nr) if R[i][col] % q != 0), None)
        if pr is None:
            continue
        R[r], R[pr] = R[pr], R[r]
        invp = pow(R[r][col], -1, q)
        R[r] = [(x * invp) % q for x in R[r]]
        for i in range(nr):
            if i != r and R[i][col]:
                fac = R[i][col]
                R[i] = [(R[i][j] - fac * R[r][j]) % q for j in range(nc)]
        pivs.append(col)
        r += 1
    free = [col for col in range(nc) if col not in pivs]
    ns = []
    for fc in free:
        vec = [0] * nc
        vec[fc] = 1
        for i, pc in enumerate(pivs):
            vec[pc] = (-R[i][fc]) % q
        ns.append(vec)
    return len(pivs), ns, R


def solve_fq(mat, rhs, q):
    aug = [row[:] + [rv % q] for row, rv in zip(mat, rhs)]
    nc = len(mat[0])
    _, _, R = rref_fq(aug, q)
    for row in R:
        if all(x == 0 for x in row[:-1]) and row[-1] != 0:
            return None
    sol = [0] * nc
    for row in R:
        pc = next((j for j in range(nc) if row[j] != 0), None)
        if pc is not None:
            sol[pc] = row[-1]
    return sol


def k_neg1(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return 0
    return sum(((-1) ** s) * math.comb(cp, v - s) * math.comb(dp, s) for s in range(dp + 1) if 0 <= v - s <= cp)


def make_quotient_ops(shape, fz):
    a, b, c, d = shape
    fp = [sp.QQ(x) for x in fz]

    def red(p):
        return tuple(dup_rem(list(p), fp, sp.QQ))

    def add(p, q):
        return tuple(dup_add(list(p), list(q), sp.QQ))

    def neg(p):
        return tuple(dup_neg(list(p), sp.QQ))

    def mul(p, q):
        return red(dup_mul(list(p), list(q), sp.QQ))

    def inv_q(p):
        require(bool(p), "Division by zero in QQ[m]/(f)")
        s, _, g = dup_gcdex(list(p), fp, sp.QQ)
        require(len(g) == 1 and g[0] != 0, "Non-invertible element in QQ[m]/(f)")
        g_inv = sp.QQ(1, 1) * (g[0] ** -1)
        return tuple(x * g_inv for x in s)

    @lru_cache(None)
    def kq(u, v, s, t):
        if min(u, v, s, t) < 0 or u + v != s + t:
            return ()
        cs = [
            sp.QQ(math.comb(s, v - i) * math.comb(t, i)) if 0 <= v - i <= s else sp.QQ.zero
            for i in range(t, -1, -1)
        ]
        while cs and not cs[0]:
            cs.pop(0)
        return red(cs)

    def mk(ww):
        out = []
        for t in range(ww + 1):
            x = a - 1 - ww + t
            y = b - 1 - t
            out.append((
                kq(x + ww, y, c, d),
                kq(x, y + ww, c, d),
                kq(x, y, c - ww, d),
                kq(x, y, c, d - ww),
            ))
        return tuple(out)

    def det_factory(mat):
        @lru_cache(None)
        def det(rr, cc):
            if len(rr) == 0:
                return (sp.QQ.one,)
            out = ()
            for j, i in enumerate(cc):
                p = mat[rr[0]][i]
                if p:
                    y = mul(p, det(rr[1:], cc[:j] + cc[j + 1 :]))
                    out = add(out, y if j % 2 == 0 else neg(y))
            return out

        return det

    def det_plain(mat):
        n = len(mat)
        if n == 1:
            return mat[0][0]
        if n == 2:
            return add(mul(mat[0][0], mat[1][1]), neg(mul(mat[0][1], mat[1][0])))
        tot = ()
        for j in range(n):
            el = mat[0][j]
            if not el:
                continue
            sub = [r[:j] + r[j + 1 :] for r in mat[1:]]
            term = mul(el, det_plain(sub))
            tot = add(tot, term if j % 2 == 0 else neg(term))
        return tot

    def rref_q(mat):
        R = [list(row) for row in mat]
        nr = len(R)
        nc = len(R[0])
        pivs = []
        r = 0
        for col in range(nc):
            pr = next((i for i in range(r, nr) if R[i][col]), None)
            if pr is None:
                continue
            R[r], R[pr] = R[pr], R[r]
            invp = inv_q(R[r][col])
            R[r] = [mul(x, invp) for x in R[r]]
            for i in range(nr):
                if i != r and R[i][col]:
                    fac = neg(R[i][col])
                    R[i] = [add(R[i][j], mul(fac, R[r][j])) for j in range(nc)]
            pivs.append(col)
            r += 1
        return len(pivs), pivs, R

    def res_with_f(pq):
        if not pq:
            return 0
        den = math.lcm(*(int(z.denominator) for z in pq))
        zz = [int(z.numerator) * (den // int(z.denominator)) for z in pq]
        return abs(int(dup_resultant(zz, fz, sp.ZZ)))

    require(strip_primes(abs(fz[0]), SMALL_PRIMES_11) == 1, "nonunit lead coefficient")
    return add, neg, mul, kq, mk, det_factory, det_plain, rref_q, res_with_f


def eliminate_finite_root(shape, q, mv):
    a, b, c, d = shape
    mv = mv % q
    require(q > max(shape) and mv not in (0, 1), f"Invalid proper-prime root: {shape}, q={q}, m={mv}")
    M3 = build_mk_fq(a, b, c, d, 3, mv, q)
    act3 = [j for j, n in enumerate(shape) if n >= 3]
    rk3, ns3, _ = rref_fq([[r[j] for j in act3] for r in M3], q)
    require(len(ns3) == 1, f"Expected 1D M3 kernel on {shape} q={q} m={mv}, got dim={len(ns3)}")
    v3 = [0] * 4
    for idx, j in enumerate(act3):
        v3[j] = ns3[0][idx]

    # Step 1: W6 consistency check with reciprocal condition h_6(A) = h_3(A)^2 for all a < 6
    M6 = build_mk_fq(a, b, c, d, 6, mv, q)
    act6 = [j for j, n in enumerate(shape) if n >= 6]
    rhs6 = []
    for t in range(7):
        x = a - 7 + t
        y = b - 1 - t
        z = 0
        for j, l in combinations(range(4), 2):
            if v3[j] and v3[l]:
                ds = [0] * 4
                ds[j] = ds[l] = 3
                z = (z + v3[j] * v3[l] * eval_k_fq(x + ds[0], y + ds[1], c - ds[2], d - ds[3], mv, q)) % q
        if a < 6 and v3[0]:
            z = (z + v3[0] * v3[0] * M6[t][0]) % q
        rhs6.append((-z) % q)
    sol6 = solve_fq([[r[j] for j in act6] for r in M6], rhs6, q)
    if sol6 is None:
        return "W6_ELIM"

    # Step 2: |C| = q - 2 complement e_2(C) != 0 (exact theorem for centered subsets of size q - 2)
    if c == q - 2 and q >= 5:
        return "COMPLEMENT_C_E2_NONZERO_ELIM"

    # Step 3: Check M4, M5, M6, M7, M8, M9 ranks
    v6 = [0] * 4
    for idx, j in enumerate(act6):
        v6[j] = sol6[idx]
    if a < 6:
        v6[0] = (v3[0] * v3[0]) % q
    ker_dims = {}
    ker_vecs = {}
    for w in (4, 5, 6, 7, 8, 9):
        actw = [j for j, n in enumerate(shape) if n >= w]
        if not actw:
            ker_dims[w] = 0
            continue
        Mw = [[r[j] for j in actw] for r in build_mk_fq(a, b, c, d, w, mv, q)]
        _, nsw, _ = rref_fq(Mw, q)
        ker_dims[w] = len(nsw)
        if len(nsw) == 1:
            uv = [0] * 4
            for idx, j in enumerate(actw):
                uv[j] = nsw[0][idx]
            ker_vecs[w] = uv

    require(ker_dims[5] == 0 and ker_dims[6] == 0, f"Unexpected ker5/ker6 on {shape} q={q} m={mv}: {ker_dims}")

    # Step 4: If v4 could be nonzero (dim_ker4 == 1), force v4 = 0 via W8(u4, u4) with h_8(A) = h_4(A)^2 for a < 8
    if ker_dims[4] == 1:
        u4 = ker_vecs[4]
        M8 = build_mk_fq(a, b, c, d, 8, mv, q)
        act8 = [j for j, n in enumerate(shape) if n >= 8]
        rhs8 = []
        for t in range(9):
            x = a - 9 + t
            y = b - 1 - t
            z = 0
            for j, l in combinations(range(4), 2):
                if u4[j] and u4[l]:
                    ds = [0] * 4
                    ds[j] = ds[l] = 4
                    z = (z + u4[j] * u4[l] * eval_k_fq(x + ds[0], y + ds[1], c - ds[2], d - ds[3], mv, q)) % q
            if a < 8:
                z = (z + u4[0] * u4[0] * M8[t][0]) % q
            rhs8.append((-z) % q)
        sol8 = solve_fq([[r[j] for j in act8] for r in M8], rhs8, q)
        require(sol8 is None, f"W8(u4,u4) unexpectedly consistent on {shape} q={q} m={mv}")
    else:
        require(ker_dims[4] == 0, f"Unexpected ker4 dim on {shape} q={q} m={mv}: {ker_dims[4]}")

    # Step 5: W9(v3, v6) with reciprocal condition h_9(A) = 2*h_3(A)*h_6(A) - h_3(A)^3 for all a < 9
    v9_fixed = [(2 * v3[0] * v6[0] - v3[0] * v3[0] * v3[0]) % q if a < 9 else 0, 0, 0, 0]
    h = {0: [1, 1, 1, 1], 3: v3, 6: v6, 9: v9_fixed}
    M9 = build_mk_fq(a, b, c, d, 9, mv, q)
    act9 = [j for j, n in enumerate(shape) if n >= 9]
    rhs9 = []
    for t in range(10):
        x = a - 10 + t
        y = b - 1 - t
        z = 0
        for w0 in (0, 3, 6, 9):
            for w1 in (0, 3, 6, 9):
                for w2 in (0, 3, 6, 9):
                    w3 = 9 - w0 - w1 - w2
                    if w3 in (0, 3, 6, 9):
                        if w0 == 9 or w1 == 9 or w2 == 9 or w3 == 9:
                            if (w0, w1, w2, w3) != (9, 0, 0, 0):
                                continue
                        ph = (h[w0][0] * h[w1][1] * h[w2][2] * h[w3][3]) % q
                        if ph:
                            z = (z + ph * eval_k_fq(x + w0, y + w1, c - w2, d - w3, mv, q)) % q
        rhs9.append((-z) % q)
    sol9 = solve_fq([[r[j] for j in act9] for r in M9], rhs9, q)
    if sol9 is None:
        return "W8_W9_ELIM" if ker_dims[4] == 1 else "W9_ELIM"

    # Special squarefree checks:
    # (1) |A|=8 with v_1=v_2=v_3(A)=v_4=v_5=v_7=v_8=0 and v_6(A)!=0 -> x^2 | P_A(x) (double root 0)
    if a == 8 and v3[0] == 0 and ker_dims[4] == 0 and ker_dims[5] == 0 and ker_dims[7] == 0 and ker_dims[8] == 0 and v6[0] != 0:
        return "W9_NONSQUAREFREE_PA_ELIM"
    # (2) |C|=9 with v_1=v_2=v_3(C)=v_4=v_5=v_7=v_8=v_9(C)=0 and v_6(C)!=0 -> x^3 | P_C(x) (triple root 0)
    if c == 9 and v3[2] == 0 and ker_dims[4] == 0 and ker_dims[5] == 0 and ker_dims[7] == 0 and ker_dims[8] == 0 and v6[2] != 0:
        c_idx = act9.index(2) if 2 in act9 else -1
        if c_idx >= 0 and sol9[c_idx] == 0:
            return "W9_NONSQUAREFREE_PC_ELIM"
    return "SURVIVOR"


def prove_shape_11_11_11_9_m_neg1():
    shape = (11, 11, 11, 9)
    a, b, c, d = shape

    def build_m(w):
        return sp.Matrix([
            [k_neg1(a - 1 - w + t + (w if j == 0 else 0),
                    b - 1 - t + (w if j == 1 else 0),
                    c - (w if j == 2 else 0),
                    d - (w if j == 3 else 0))
             for j in range(4)]
            for t in range(w + 1)
        ])

    def minor_gcd(mat, k):
        g = 0
        for rr in combinations(range(mat.rows), k):
            for cc in combinations(range(mat.cols), k):
                det = mat.extract(list(rr), list(cc)).det()
                if det != 0:
                    num = abs(int(sp.together(det).as_numer_denom()[0]))
                    g = math.gcd(g, num)
        return g

    M3 = build_m(3)
    M4 = build_m(4)
    M5 = build_m(5)
    M6 = build_m(6)
    M8 = build_m(8)
    M9 = build_m(9)

    g3_3 = minor_gcd(M3, 3)
    g4_3 = minor_gcd(M4, 3)
    g5_4 = minor_gcd(M5, 4)
    g6_4 = minor_gcd(M6, 4)
    require(strip_primes(g3_3, SMALL_PRIMES_11) == 1, f"M3 3x3 minor gcd > 11: {g3_3}")
    require(strip_primes(g4_3, SMALL_PRIMES_11) == 1, f"M4 3x3 minor gcd > 11: {g4_3}")
    require(strip_primes(g5_4, SMALL_PRIMES_11) == 1, f"M5 4x4 minor gcd > 11: {g5_4}")
    require(strip_primes(g6_4, SMALL_PRIMES_11) == 1, f"M6 4x4 minor gcd > 11: {g6_4}")

    v3 = [sp.Rational(1), sp.Rational(1), sp.Rational(3), sp.Rational(0)]
    require(M3 * sp.Matrix(v3) == sp.zeros(4, 1), "v3 not in ker(M3) for (11,11,11,9) m=-1")

    u4 = [sp.Rational(14), sp.Rational(14), sp.Rational(51), sp.Rational(21)]
    require(M4 * sp.Matrix(u4) == sp.zeros(5, 1), "u4 not in ker(M4) for (11,11,11,9) m=-1")

    rhs8 = []
    for t in range(9):
        x = a - 9 + t
        y = b - 1 - t
        z = sp.Rational(0)
        for j, l in combinations(range(4), 2):
            ds = [0] * 4
            ds[j] = ds[l] = 4
            z += u4[j] * u4[l] * k_neg1(x + ds[0], y + ds[1], c - ds[2], d - ds[3])
        rhs8.append(-z)
    aug8 = M8.row_join(sp.Matrix(rhs8))
    g8_5 = minor_gcd(aug8, 5)
    require(strip_primes(g8_5, SMALL_PRIMES_11) == 1, f"aug8 5x5 minor gcd > 11: {g8_5}")

    rhs6 = []
    for t in range(7):
        x = a - 7 + t
        y = b - 1 - t
        z = sp.Rational(0)
        for j, l in combinations(range(4), 2):
            ds = [0] * 4
            ds[j] = ds[l] = 3
            z += v3[j] * v3[l] * k_neg1(x + ds[0], y + ds[1], c - ds[2], d - ds[3])
        rhs6.append(-z)
    v6 = list(M6.LUsolve(sp.Matrix(rhs6)))
    require(M6 * sp.Matrix(v6) == sp.Matrix(rhs6), "v6 solve failed for (11,11,11,9) m=-1")

    h = {0: [sp.Rational(1)] * 4, 3: v3, 6: v6, 9: [sp.Rational(0)] * 4}
    rhs9 = []
    for t in range(10):
        x = a - 10 + t
        y = b - 1 - t
        z = sp.Rational(0)
        for w0 in (0, 3, 6):
            for w1 in (0, 3, 6):
                for w2 in (0, 3, 6):
                    w3 = 9 - w0 - w1 - w2
                    if w3 in (0, 3, 6):
                        ph = h[w0][0] * h[w1][1] * h[w2][2] * h[w3][3]
                        if ph:
                            z += ph * k_neg1(x + w0, y + w1, c - w2, d - w3)
        rhs9.append(-z)
    aug9 = M9.row_join(sp.Matrix(rhs9))
    g9_5 = minor_gcd(aug9, 5)
    require(strip_primes(g9_5, SMALL_PRIMES_11) == 1, f"aug9 5x5 minor gcd > 11: {g9_5}")

    return {
        "shape": list(shape),
        "m": -1,
        "M3_3x3_gcd": str(g3_3),
        "M4_3x3_gcd": str(g4_3),
        "M5_4x4_gcd": str(g5_4),
        "M6_4x4_gcd": str(g6_4),
        "aug8_5x5_gcd": str(g8_5),
        "aug9_5x5_gcd": str(g9_5),
        "v3": [str(x) for x in v3],
        "u4": [str(x) for x in u4],
        "v6": [str(x) for x in v6],
        "proper_gt_11_survivors": 0,
    }


def prove_a3_generic_shape(shape, fz):
    a, b, c, d = shape
    add, neg, mul, kq, mk, det_factory, det_plain, rref_q, res_with_f = make_quotient_ops(shape, fz)
    M3 = mk(3)
    det3 = det_factory(M3)
    rr3 = (1, 2, 3)
    v3_raw = tuple(
        neg(det3(rr3, tuple(i for i in range(4) if i != j))) if j % 2 else det3(rr3, tuple(i for i in range(4) if i != j))
        for j in range(4)
    )
    res_v0 = res_with_f(v3_raw[0])
    require(strip_primes(res_v0, SMALL_PRIMES_11) == 1, f"v3[0] vanishes > 11 on {shape}")

    M6 = mk(6)
    rhs6 = []
    for t in range(7):
        x = a - 7 + t
        y = b - 1 - t
        z = ()
        for j, l in combinations(range(4), 2):
            ds = [0] * 4
            ds[j] = ds[l] = 3
            z = add(z, mul(mul(v3_raw[j], v3_raw[l]), kq(x + ds[0], y + ds[1], c - ds[2], d - ds[3])))
        z = add(z, mul(mul(v3_raw[0], v3_raw[0]), M6[t][0]))
        rhs6.append(neg(z))
    active6 = [i for i, n in enumerate(shape) if n >= 6]
    n6 = len(active6) + 1
    aug6 = tuple(tuple(row[j] for j in active6) + (r,) for row, r in zip(M6, rhs6))
    det6 = det_factory(aug6)
    g6 = 0
    nz6 = 0
    for rr6 in combinations(range(7), n6):
        dd = det6(rr6, tuple(range(n6)))
        if not dd:
            continue
        nz6 += 1
        g6 = math.gcd(g6, res_with_f(dd))

    if shape == (3, 11, 6, 6):
        require(nz6 == 0 and g6 == 0, "Expected (3,11,6,6) aug6 identically 0")
        for w in (4, 5, 6, 7, 8):
            act = [j for j, n in enumerate(shape) if n >= w]
            mat = [[r[j] for j in act] for r in mk(w)]
            gw = 0
            for rr in combinations(range(len(mat)), len(act)):
                dm = det_plain([mat[i] for i in rr])
                if dm:
                    gw = math.gcd(gw, res_with_f(dm))
            require(gw > 0 and strip_primes(gw, SMALL_PRIMES_11) == 1, f"(3,11,6,6) M_{w} drop > 11")
        rk3, piv3, R3 = rref_q(M3)
        require(rk3 == 3 and piv3 == [0, 1, 2], "(3,11,6,6) unexpected M3 rref")
        v3n = [neg(R3[i][3]) for i in range(3)] + [(sp.QQ.one,)]
        inv_s, _, g_s = dup_gcdex(list(v3n[0]), [sp.QQ(x) for x in fz], sp.QQ)
        require(len(g_s) == 1, "(3,11,6,6) v3[0] not invertible")
        inv0 = tuple(x * (sp.QQ(1, 1) * (g_s[0] ** -1)) for x in inv_s)
        v3n = [mul(x, inv0) for x in v3n]

        rhs6n = []
        for t in range(7):
            x = a - 7 + t
            y = b - 1 - t
            z = ()
            for j, l in combinations(range(4), 2):
                ds = [0] * 4
                ds[j] = ds[l] = 3
                z = add(z, mul(mul(v3n[j], v3n[l]), kq(x + ds[0], y + ds[1], c - ds[2], d - ds[3])))
            z = add(z, mul(mul(v3n[0], v3n[0]), M6[t][0]))
            rhs6n.append(neg(z))
        aug6n = [[M6[t][j] for j in (1, 2, 3)] + [rhs6n[t]] for t in range(7)]
        rk6n, piv6n, R6n = rref_q(aug6n)
        require(rk6n == 3 and piv6n == [0, 1, 2], "(3,11,6,6) unexpected aug6 rref")
        v6n = [mul(v3n[0], v3n[0]), R6n[0][3], R6n[1][3], R6n[2][3]]

        for value in (*v3n, *v6n):
            for coef in value:
                require(strip_primes(int(coef.denominator), SMALL_PRIMES_11) == 1, "nonunit proper-prime denominator")
        h_map = {
            0: [(sp.QQ.one,)] * 4,
            3: v3n,
            6: v6n,
            9: [mul(mul(v3n[0], v3n[0]), v3n[0]), (), (), ()],
        }
        M9 = mk(9)
        rhs9 = []
        for t in range(10):
            x = a - 10 + t
            y = b - 1 - t
            z = ()
            for w0 in (0, 3, 6, 9):
                for w1 in (0, 3, 6, 9):
                    for w2 in (0, 3, 6, 9):
                        w3 = 9 - w0 - w1 - w2
                        if w3 not in (0, 3, 6, 9) or (w0, w1, w2, w3) == (0, 9, 0, 0):
                            continue
                        ph = mul(mul(h_map[w0][0], h_map[w1][1]), mul(h_map[w2][2], h_map[w3][3]))
                        if ph:
                            z = add(z, mul(ph, kq(x + w0, y + w1, c - w2, d - w3)))
            rhs9.append(neg(z))
        aug9 = tuple((M9[t][1], rhs9[t]) for t in range(10))
        det9 = det_factory(aug9)
        g9 = 0
        for rr9 in combinations(range(10), 2):
            dd = det9(rr9, (0, 1))
            if dd:
                g9 = math.gcd(g9, res_with_f(dd))
        require(g9 > 0 and strip_primes(g9, SMALL_PRIMES_11) == 1, f"(3,11,6,6) aug9 drop > 11: {g9}")
        return {"shape": list(shape), "f2_coeffs": fz, "finite_roots": 0, "outcome": "GENERIC_W9_11_SMOOTH_ELIM"}

    # Other 3 a=3 shapes: enumerate all proper-prime roots of f2 where aug6 drops rank
    rem = strip_primes(g6, SMALL_PRIMES_11)
    primes = sorted(sp.factorint(rem).keys()) if rem > 1 else []
    disc = fz[1] * fz[1] - 4 * fz[0] * fz[2]
    outcomes = []
    for q in primes:
        require(mr64(q) and q > max(shape), f"Invalid prime {q} on {shape}")
        inv_a2 = pow((2 * fz[0]) % q, -1, q)
        rts = sqrt_mod(disc % q, q, all_roots=True) or []
        roots_q = sorted(set(
            ((-fz[1] + rt) * inv_a2) % q
            for rt in rts
            if gf_eval(fz, ((-fz[1] + rt) * inv_a2) % q, q) == 0
        ))
        for mv in roots_q:
            out = eliminate_finite_root(shape, q, mv)
            require(out != "SURVIVOR", f"Unexpected survivor on a=3 generic {shape} q={q} m={mv}")
            outcomes.append({"q": q, "m": mv, "outcome": out})
    return {"shape": list(shape), "f2_coeffs": fz, "finite_roots": len(outcomes), "outcomes": outcomes}


def main():
    t0 = time.monotonic_ns()
    ast_counts = self_ast_audit(__file__)
    repo_root = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    require(repo_root.exists(), f"Missing repo root: {repo_root}")

    products, certs = load_and_verify_certificates(repo_root)

    shapes = [(a, 11, a + 9 - d, d) for a in range(3, 12) for d in range(2, (a + 9) // 2 + 1)]
    require(len(shapes) == 61, f"Expected 61 canonical shapes, got {len(shapes)}")

    total_factors_audited = 0
    no_outside_k0_shapes = []
    m_neg1_cases = []
    generic_drop_cases = []
    unit_proper_residual_count = 0
    nonunit_proper_residual_count = 0
    certified_residuals_seen = set()
    certified_primes_seen = set()
    finite_root_outcomes = {}
    finite_root_details = []
    a3_generic_results = []
    shape_11_11_11_9_proof = None
    survivors = []

    for shape in shapes:
        a, b, c, d = shape
        mx = max(shape)
        k0 = d2p_z(k_dict(a - 1, b - 1, c, d))
        k0_facs_expr = set(
            sp.Poly(fe, M_SYM, domain=sp.ZZ).as_expr()
            for fe, _ in sp.factor_list(k0.as_expr(), M_SYM, domain=sp.ZZ)[1]
        )
        m3 = build_mk_d(a, b, c, d, 3)
        act3 = [j for j, n in enumerate(shape) if n >= 3]
        m3s = [[r[j] for j in act3] for r in m3]
        minors_dup = [d2dup(det_d([m3s[i] for i in rr])) for rr in combinations(range(4), len(act3))]
        minors_z = [sp.Poly.from_list(mn, M_SYM, domain=sp.ZZ) if mn else ZERO_Z for mn in minors_dup]
        h3 = gcd_list_z(minors_z)

        has_outside = False
        if not h3.is_zero and h3.degree() > 0:
            for fe, _ in sp.factor_list(h3.as_expr(), M_SYM, domain=sp.ZZ)[1]:
                fp = sp.Poly(fe, M_SYM, domain=sp.ZZ)
                if fp.degree() == 1 and (fp.eval(0) == 0 or fp.eval(-1) == 0 or fp.eval(1) == 0):
                    continue
                if fp.as_expr() not in k0_facs_expr:
                    has_outside = True
        if not has_outside:
            no_outside_k0_shapes.append(list(shape))

        small = list(sp.primerange(2, mx + 1))
        for fe, _ in sp.factor_list(k0.as_expr(), M_SYM, domain=sp.ZZ)[1]:
            f = sp.Poly(fe, M_SYM, domain=sp.ZZ)
            if f.degree() == 1 and (f.eval(0) == 0 or f.eval(1) == 0):
                continue
            total_factors_audited += 1
            fz = [int(x) for x in f.all_coeffs()]
            is_m_neg1 = f.degree() == 1 and f.eval(-1) == 0
            rs = [abs(int(dup_resultant(fz, mn, sp.ZZ))) if mn else 0 for mn in minors_dup]
            g = 0
            for r in rs:
                g = math.gcd(g, r)
            res = strip_primes(g, small)

            if is_m_neg1:
                m_neg1_cases.append({"shape": list(shape), "gcd": str(g), "proper_residual": str(res)})

            if g == 0:
                generic_drop_cases.append({"shape": list(shape), "factor": str(f.as_expr()), "deg": int(f.degree())})
                if shape == (11, 11, 11, 9) and is_m_neg1:
                    shape_11_11_11_9_proof = prove_shape_11_11_11_9_m_neg1()
                else:
                    a3_res = prove_a3_generic_shape(shape, fz)
                    a3_generic_results.append(a3_res)
                continue

            if res == 1:
                unit_proper_residual_count += 1
                continue

            nonunit_proper_residual_count += 1
            certified_residuals_seen.add(str(res))
            primes = factor_from_certificates(res, products, certs)
            for p in primes:
                certified_primes_seen.add(p)
                if p <= mx:
                    continue
                gp = gf_strip(fz, p)
                for mn in minors_dup:
                    gp = gf_gcd(gp, gf_strip(mn, p), p, sp.ZZ)
                if len(gp) <= 1:
                    continue
                if len(gp) == 2:
                    rts = [(-gp[1] * pow(gp[0], -1, p)) % p]
                else:
                    xp = list(gf_pow_mod([1, 0], p, gp, p, sp.ZZ))
                    if len(xp) < 2:
                        xp = [0] * (2 - len(xp)) + xp
                    xp[-2] = (xp[-2] - 1) % p
                    lin_g = gf_gcd(gp, gf_strip(xp, p), p, sp.ZZ)
                    if len(lin_g) <= 1:
                        continue
                    rts = [int(r) for r in sp.Poly.from_list(lin_g, M_SYM, domain=sp.GF(p)).ground_roots().keys()]
                for mv in rts:
                    if mv in (0, 1):
                        continue
                    if gf_eval(gp, mv, p) != 0:
                        continue
                    out = eliminate_finite_root(shape, p, mv)
                    finite_root_outcomes[out] = finite_root_outcomes.get(out, 0) + 1
                    finite_root_details.append({"shape": list(shape), "q": p, "m": mv, "outcome": out})
                    if out == "SURVIVOR":
                        survivors.append({"shape": list(shape), "q": p, "m": mv})

    require(len(no_outside_k0_shapes) == 13, f"Expected 13 no-outside-K0 shapes, got {len(no_outside_k0_shapes)}")
    require(total_factors_audited == 67, f"Expected 67 K0 factors, got {total_factors_audited}")
    require(len(m_neg1_cases) == 6, f"Expected 6 m=-1 cases, got {len(m_neg1_cases)}")
    require(len(generic_drop_cases) == 5, f"Expected 5 generic drop cases, got {len(generic_drop_cases)}")
    require(unit_proper_residual_count == 5, f"Expected 5 unit proper residuals, got {unit_proper_residual_count}")
    require(nonunit_proper_residual_count == 57, f"Expected 57 non-unit proper residuals, got {nonunit_proper_residual_count}")
    require(len(certified_residuals_seen) == 57, f"Expected 57 distinct certified residuals, got {len(certified_residuals_seen)}")
    require(len(certified_primes_seen) == 92, f"Expected 92 distinct certified residual primes, got {len(certified_primes_seen)}")
    require(shape_11_11_11_9_proof is not None, "Missing (11,11,11,9) m=-1 proof")
    require(len(a3_generic_results) == 4, f"Expected 4 a=3 generic results, got {len(a3_generic_results)}")

    total_finite_roots = sum(finite_root_outcomes.values())
    total_a3_roots = sum(x["finite_roots"] for x in a3_generic_results)
    total_roots_eliminated = total_finite_roots + total_a3_roots
    require(total_finite_roots == 102, f"Expected 102 finite non-generic M3 rank-drop roots, got {total_finite_roots}")
    require(total_a3_roots == 10, f"Expected 10 a=3 generic finite roots, got {total_a3_roots}")
    require(total_roots_eliminated == 112, f"Expected 112 total finite proper-prime roots, got {total_roots_eliminated}")
    require(len(survivors) == 0, f"Unexpected survivors: {survivors}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    payload = {
        "track": "T03",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "shapes_audited": 61,
        "generic_m3_rank_drops_eliminated": len(generic_drop_cases),
        "finite_proper_prime_roots_eliminated": total_roots_eliminated,
        "v2zero_v3nonzero_survivors": len(survivors),
        "reciprocal_weights_6_8_9_enforced": True,
        "distinct_residual_primes_certified": len(certified_primes_seen),
        "checks": {
            "ast_0_0_0": True,
            "all_61_m3_over_k0_classified": True,
            "reciprocal_weights_6_8_9_enforced": True,
            "zero_v2zero_v3nonzero_survivors": True,
            "all_13_no_outside_k0_shapes_included": True,
            "all_6_m_neg1_cases_included": True,
            "all_5_generic_rank_drops_proved_0_survivors": True,
            "all_57_nonunit_residuals_certificate_only_verified": True,
            "all_92_distinct_residual_primes_certified": True,
            "all_proper_prime_v2zero_v3nonzero_tested": True,
        },
        "ast_audit": ast_counts,
        "elapsed_ms": elapsed_ms,
        "counts": {
            "total_shapes": 61,
            "no_outside_k0_shapes": len(no_outside_k0_shapes),
            "k0_irreducible_factors_excl_0_1": total_factors_audited,
            "m_neg1_factors": len(m_neg1_cases),
            "generic_m3_rank_drops": len(generic_drop_cases),
            "unit_proper_residuals": unit_proper_residual_count,
            "nonunit_proper_residuals": nonunit_proper_residual_count,
            "distinct_certified_residuals": len(certified_residuals_seen),
            "distinct_residual_primes_certified": len(certified_primes_seen),
            "finite_nongeneric_m3_drop_roots": total_finite_roots,
            "a3_generic_finite_roots": total_a3_roots,
            "total_finite_roots_tested": total_roots_eliminated,
            "survivors": len(survivors),
        },
        "finite_root_outcomes": finite_root_outcomes,
        "finite_root_details": finite_root_details,
        "m_neg1_cases": m_neg1_cases,
        "generic_drop_cases": generic_drop_cases,
        "shape_11_11_11_9_m_neg1_proof": shape_11_11_11_9_proof,
        "a3_generic_results": a3_generic_results,
        "survivors": survivors,
    }
    print(json.dumps(payload, separators=(",", ":")))


if __name__ == "__main__":
    main()
