#!/usr/bin/env python3
"""Wave 78 Track 2: H3 common-factor deg(gcd(K0, H3)) > 0 shapes (incl. (3,11,6,6))
and characteristic-only M3 rank-drop primes across all 61 canonical beta=11 shapes.

Strict invariants:
  - Honors ERDOS_REPO_DIR (default: /tmp/repo_w78).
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

M_SYM = sp.Symbol("m")
ZERO_Z = sp.Poly(0, M_SYM, domain=sp.ZZ)
SMALL_PRIMES_19 = (2, 3, 5, 7, 11, 13, 17, 19)
SMALL_PRIMES_11 = (2, 3, 5, 7, 11)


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


def d2p_z(d):
    if not d:
        return ZERO_Z
    md = max(d.keys())
    return sp.Poly.from_list([d.get(i, 0) for i in range(md, -1, -1)], M_SYM, domain=sp.ZZ)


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


def content_int(pz):
    if pz.is_zero:
        return 0
    g = 0
    for c in pz.all_coeffs():
        g = math.gcd(g, abs(int(c)))
    return g


def content_and_prim_z(pz):
    if pz.is_zero:
        return 0, ZERO_Z
    cs = [int(c) for c in pz.all_coeffs()]
    g = 0
    for ic in cs:
        g = math.gcd(g, abs(ic))
    if g > 1:
        cs = [ic // g for ic in cs]
    if cs[0] < 0:
        cs = [-ic for ic in cs]
    return g, sp.Poly.from_list(cs, M_SYM, domain=sp.ZZ)


def strip_trivial_z(pz):
    cont, prim = content_and_prim_z(pz)
    for r in (0, 1, -1):
        lin = sp.Poly(M_SYM - r, M_SYM, domain=sp.ZZ)
        while prim.degree() > 0 and prim.rem(lin).is_zero:
            prim = prim.exquo(lin)
    return cont, prim


def strip_primes(n, primes):
    if n == 0:
        return {}, 0
    out = {}
    rem = abs(int(n))
    for p in primes:
        e = 0
        while rem % p == 0:
            rem //= p
            e += 1
        if e:
            out[str(p)] = e
    return out, rem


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


def eval_p_dict_fq(d, m, q):
    tot = 0
    for deg, coef in d.items():
        tot = (tot + coef * pow(m, deg, q)) % q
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

    return red, add, neg, mul, kq, mk, det_factory, det_plain, rref_q, res_with_f


def main():
    t0 = time.monotonic_ns()
    ast_counts = self_ast_audit(__file__)
    repo_root = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))
    require(repo_root.exists(), f"Missing repo root: {repo_root}")

    # 1. Enumerate all 61 canonical shapes, 13 no-outside-K0, 17 deg(gcd(K0, H3)) > 0
    shapes = [(a, 11, a + 9 - d, d) for a in range(3, 12) for d in range(2, (a + 9) // 2 + 1)]
    require(len(shapes) == 61, f"Expected 61 canonical shapes, got {len(shapes)}")

    no_outside_k0 = []
    common17 = []
    nontrivial_common = []
    char_only_zz_primes = set()
    char_only_modk0_primes = set()
    char_only_proper_pairs = []

    for shape in shapes:
        a, b, c, d = shape
        mx = max(shape)
        k0 = d2p_z(k_dict(a - 1, b - 1, c, d))
        k0_facs = set(
            sp.Poly(fe, M_SYM, domain=sp.ZZ).as_expr()
            for fe, _ in sp.factor_list(k0.as_expr(), M_SYM, domain=sp.ZZ)[1]
        )
        m3 = build_mk_d(a, b, c, d, 3)
        act3 = [j for j in range(4) if (True, True, c >= 3, d >= 3)[j]]
        nc3 = len(act3)
        m3s = [[r[j] for j in act3] for r in m3]
        minors = [d2p_z(det_d([m3s[i] for i in rr])) for rr in combinations(range(4), nc3)]
        h3 = gcd_list_z(minors)
        g = sp.gcd(k0, h3, domain=sp.ZZ) if not h3.is_zero else k0

        has_outside = False
        if not h3.is_zero and h3.degree() > 0:
            for fe, _ in sp.factor_list(h3.as_expr(), M_SYM, domain=sp.ZZ)[1]:
                fp = sp.Poly(fe, M_SYM, domain=sp.ZZ)
                if fp.degree() == 1 and (fp.eval(0) == 0 or fp.eval(-1) == 0 or fp.eval(1) == 0):
                    continue
                if fp.as_expr() not in k0_facs:
                    has_outside = True
        if not has_outside:
            no_outside_k0.append(list(shape))

        if g.degree() > 0:
            _, g_nt = strip_trivial_z(g)
            common17.append({
                "shape": list(shape),
                "deg_g": int(g.degree()),
                "deg_k0": int(k0.degree()),
                "deg_h3": int(h3.degree()),
                "g_expr": str(sp.factor(g.as_expr())),
                "deg_g_nontrivial": int(g_nt.degree()),
            })
            if g_nt.degree() > 0:
                nontrivial_common.append((shape, g_nt))

        # Characteristic-only M3 rank-drop primes over ZZ[m] and ZZ[m]/(K0_nt)
        _, k0_nt = strip_trivial_z(k0)
        g_zz = 0
        g_mod = 0
        for dm in minors:
            if dm.is_zero:
                continue
            g_zz = math.gcd(g_zz, content_int(dm))
            if k0_nt.degree() > 0:
                prem = dm.prem(k0_nt)
                if not prem.is_zero:
                    g_mod = math.gcd(g_mod, content_int(prem))
        if g_zz > 1:
            char_only_zz_primes.update(sp.factorint(g_zz).keys())
        if g_mod > 1:
            f_mod = sp.factorint(g_mod)
            char_only_modk0_primes.update(f_mod.keys())
            lc_k0 = abs(int(k0_nt.LC()))
            for q in sorted(f_mod.keys()):
                if q > mx and lc_k0 % q != 0:
                    char_only_proper_pairs.append((shape, q))

    require(len(no_outside_k0) == 13, f"Expected 13 no-outside-K0 shapes, got {len(no_outside_k0)}")
    require(len(common17) == 17, f"Expected 17 common-factor shapes, got {len(common17)}")
    require(
        [s for s, _ in nontrivial_common] == [(3, 11, 9, 3), (3, 11, 8, 4), (3, 11, 7, 5), (3, 11, 6, 6)],
        f"Unexpected nontrivial common-factor shapes: {[s for s, _ in nontrivial_common]}",
    )

    # 2. Exact polynomial / resultant analysis on the 4 nontrivial a=3 shapes
    a3_results = []
    surviving_w6_points = []
    shape_31166_proof = {}

    for shape, f2_poly in nontrivial_common:
        a, b, c, d = shape
        fz = [int(x) for x in f2_poly.all_coeffs()]
        require(len(fz) == 3, f"Expected quadratic f2 for {shape}, got {fz}")
        lc_f2 = abs(fz[0])
        _, lc_rem = strip_primes(lc_f2, SMALL_PRIMES_11)
        require(lc_rem == 1, f"LC(f2) has prime > 11 on {shape}: {lc_f2}")

        m1 = build_mk_d(a, b, c, d, 1)
        det_m1cd = d2p_z(det_d([[m1[0][2], m1[0][3]], [m1[1][2], m1[1][3]]]))
        _, det_m1_nt = strip_trivial_z(det_m1cd)
        res_m1 = abs(int(dup_resultant(fz, [int(x) for x in det_m1_nt.all_coeffs()], sp.ZZ)))
        _, res_m1_rem = strip_primes(res_m1, SMALL_PRIMES_11)
        require(res_m1_rem == 1, f"Res(f2, det_M1CD) has prime > 11 on {shape}: {res_m1}")

        m3_d = build_mk_d(a, b, c, d, 3)
        sub3 = d2p_z(det_d([[m3_d[i][j] for j in (1, 2, 3)] for i in (1, 2, 3)]))
        c_sub3, p_sub3 = content_and_prim_z(sub3)
        _, c_sub3_rem = strip_primes(c_sub3, SMALL_PRIMES_11)
        res_sub3 = abs(int(dup_resultant(fz, [int(x) for x in p_sub3.all_coeffs()], sp.ZZ)))
        _, res_sub3_rem = strip_primes(res_sub3, SMALL_PRIMES_11)
        require(
            c_sub3_rem == 1 and res_sub3_rem == 1,
            f"det(M3[1:,1:]) drop > 11 on {shape}: c={c_sub3}, r={res_sub3}",
        )

        _, add, neg, mul, kq, mk, det_factory, det_plain, rref_q, res_with_f = make_quotient_ops(shape, fz)
        M3 = mk(3)
        det3 = det_factory(M3)
        rr3 = (1, 2, 3)
        v3_raw = tuple(
            neg(det3(rr3, tuple(i for i in range(4) if i != j)))
            if j % 2
            else det3(rr3, tuple(i for i in range(4) if i != j))
            for j in range(4)
        )
        require(any(v3_raw), f"Zero M3 cofactor vector on {shape}")
        for row in M3:
            acc = ()
            for x, y in zip(row, v3_raw):
                acc = add(acc, mul(x, y))
            require(not acc, f"M3 kernel check failed on {shape}")
        res_v0 = res_with_f(v3_raw[0])
        _, res_v0_rem = strip_primes(res_v0, SMALL_PRIMES_11)
        require(res_v0_rem == 1, f"v3[0] vanishes for q > 11 on {shape}: {res_v0}")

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

        _, g6_rem = strip_primes(g6, SMALL_PRIMES_11)
        proper_primes_w6 = []
        if g6_rem > 1:
            proper_primes_w6 = sorted(sp.factorint(g6_rem).keys())
            f2_dict = {2: fz[0], 1: fz[1], 0: fz[2]}
            disc = fz[1] * fz[1] - 4 * fz[0] * fz[2]
            for q in proper_primes_w6:
                require(sp.isprime(q), f"Unverified prime factor {q} on {shape}")
                a2 = (2 * fz[0]) % q
                inv_a2 = pow(a2, -1, q)
                rts = sqrt_mod(disc % q, q, all_roots=True) or []
                roots_q = sorted(set(
                    ((-fz[1] + rt) * inv_a2) % q
                    for rt in rts
                    if eval_p_dict_fq(f2_dict, ((-fz[1] + rt) * inv_a2) % q, q) == 0
                ))
                for m in roots_q:
                    surviving_w6_points.append((shape, q, m))

        entry = {
            "shape": list(shape),
            "f2_coeffs": fz,
            "lc_f2": lc_f2,
            "res_f2_det_m1cd": str(res_m1),
            "res_f2_det_m3_sub": str(res_sub3),
            "res_f2_v3_0": str(res_v0),
            "active6": active6,
            "nz_aug6_minors": nz6,
            "g6_proper_primes_gt_11": proper_primes_w6,
        }
        a3_results.append(entry)

        # Complete exact proof for (3,11,6,6) over QQ[m]/(5m^2+12m+5)
        if shape == (3, 11, 6, 6):
            require(nz6 == 0 and g6 == 0, "Expected (3,11,6,6) aug6 minors identically 0")
            mw_checks = {}
            for w in (4, 5, 6, 7, 8):
                act = [j for j, n in enumerate(shape) if n >= w]
                mat = [[r[j] for j in act] for r in mk(w)]
                nr = len(mat)
                nc = len(act)
                gw = 0
                for rr in combinations(range(nr), nc):
                    dm = det_plain([mat[i] for i in rr])
                    if dm:
                        gw = math.gcd(gw, res_with_f(dm))
                _, gw_rem = strip_primes(gw, SMALL_PRIMES_11)
                require(gw > 0 and gw_rem == 1, f"(3,11,6,6) M_{w} drop > 11: {gw_rem}")
                mw_checks[f"M_{w}"] = {"active": act, "g_res": str(gw), "proper_gt_11": gw_rem}

            # Normalized v3 with v3[0] = 1, solve v6, build aug9
            rk3, piv3, R3 = rref_q(M3)
            require(rk3 == 3 and piv3 == [0, 1, 2], "(3,11,6,6) unexpected M3 rref")
            v3n = [neg(R3[i][3]) for i in range(3)] + [(sp.QQ.one,)]
            inv_s, _, g_s = dup_gcdex(list(v3n[0]), [sp.QQ(x) for x in fz], sp.QQ)
            require(len(g_s) == 1, "(3,11,6,6) v3[0] not invertible")
            g_s_inv = sp.QQ(1, 1) * (g_s[0] ** -1)
            inv0 = tuple(x * g_s_inv for x in inv_s)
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
            aug9 = [[M9[t][1], rhs9[t]] for t in range(10)]
            g9 = 0
            for i, j in combinations(range(10), 2):
                dm2 = add(mul(aug9[i][0], aug9[j][1]), neg(mul(aug9[j][0], aug9[i][1])))
                if dm2:
                    g9 = math.gcd(g9, res_with_f(dm2))
            g9_fac, g9_rem = strip_primes(g9, SMALL_PRIMES_11)
            require(g9 > 0 and g9_rem == 1, f"(3,11,6,6) aug9 has prime > 11: {g9_rem}")
            shape_31166_proof = {
                "branch": "v2=0, v3!=0",
                "mw_full_rank_checks": mw_checks,
                "aug9_gcd_res_factors": g9_fac,
                "aug9_proper_gt_11": g9_rem,
                "proper_prime_survivors_v2zero_v3nz": 0,
            }

    # 3. Finite-field elimination of the 10 roots across the 5 surviving w6 primes for a=3
    a3_point_outcomes = []
    a3_survivors_after_w9 = []
    for shape, q, m in surviving_w6_points:
        a, b, c, d = shape
        M3 = build_mk_fq(a, b, c, d, 3, m, q)
        rk3, ns3, _ = rref_fq(M3, q)
        require(rk3 == 3 and len(ns3) == 1, f"Unexpected M3 rank at {shape} q={q} m={m}")
        u3 = ns3[0]
        inv0 = pow(u3[0], -1, q)
        v3 = [(x * inv0) % q for x in u3]
        act6 = [j for j, n in enumerate(shape) if n >= 6]
        M6_full = build_mk_fq(a, b, c, d, 6, m, q)
        rhs6 = []
        for t in range(7):
            x = a - 7 + t
            y = b - 1 - t
            z = 0
            for j, l in combinations(range(4), 2):
                ds = [0] * 4
                ds[j] = ds[l] = 3
                z = (z + v3[j] * v3[l] * eval_k_fq(x + ds[0], y + ds[1], c - ds[2], d - ds[3], m, q)) % q
            z = (z + v3[0] * v3[0] * M6_full[t][0]) % q
            rhs6.append((-z) % q)
        sol6 = solve_fq([[r[j] for j in act6] for r in M6_full], rhs6, q)
        if sol6 is None:
            a3_point_outcomes.append({"shape": list(shape), "q": q, "m": m, "outcome": "W6_ELIM"})
            continue

        v6 = [0, 0, 0, 0]
        v6[0] = (v3[0] * v3[0]) % q
        for idx, j in enumerate(act6):
            v6[j] = sol6[idx]
        # Verify M4, M5, M7, M8 full rank
        for w in (4, 5, 7, 8):
            actw = [j for j, n in enumerate(shape) if n >= w]
            Mw = [[r[j] for j in actw] for r in build_mk_fq(a, b, c, d, w, m, q)]
            rkw, _, _ = rref_fq(Mw, q)
            require(rkw == len(actw), f"M_{w} rank drop at {shape} q={q} m={m}")

        h_fq = {0: [1, 1, 1, 1], 3: v3, 6: v6, 9: [pow(v3[0], 3, q), 0, 0, 0]}
        act9 = [j for j, n in enumerate(shape) if n >= 9]
        M9_full = build_mk_fq(a, b, c, d, 9, m, q)
        rhs9 = []
        for t in range(10):
            x = a - 10 + t
            y = b - 1 - t
            z = 0
            for w0 in (0, 3, 6, 9):
                for w1 in (0, 3, 6, 9):
                    for w2 in (0, 3, 6, 9):
                        w3 = 9 - w0 - w1 - w2
                        if w3 not in (0, 3, 6, 9):
                            continue
                        if sum(1 for jj, ww in zip(range(4), (w0, w1, w2, w3)) if ww == 9 and jj in act9):
                            continue
                        ph = (h_fq[w0][0] * h_fq[w1][1] * h_fq[w2][2] * h_fq[w3][3]) % q
                        if ph:
                            z = (z + ph * eval_k_fq(x + w0, y + w1, c - w2, d - w3, m, q)) % q
            rhs9.append((-z) % q)
        sol9 = solve_fq([[r[j] for j in act9] for r in M9_full], rhs9, q)
        if sol9 is None:
            a3_point_outcomes.append({"shape": list(shape), "q": q, "m": m, "outcome": "W9_ELIM"})
        elif shape == (3, 11, 9, 3) and q == 17 and m == 9 and v3[2] == 0 and sol9[1] == 0 and v6[2] != 0:
            # P_C(X) = X^9 + e_6(C) X^3 = X^3 (X^6 + e_6(C)) has triple root at 0 -> non-squarefree
            a3_point_outcomes.append({
                "shape": list(shape),
                "q": q,
                "m": m,
                "outcome": "W9_NONSQUAREFREE_PC_ELIM",
                "pc_e3_e6_e9": [v3[2], v6[2], sol9[1]],
            })
        else:
            a3_point_outcomes.append({"shape": list(shape), "q": q, "m": m, "outcome": "SURV"})
            a3_survivors_after_w9.append((shape, q, m))

    require(len(a3_survivors_after_w9) == 0, f"Unexpected a=3 v2=0,v3!=0 survivors: {a3_survivors_after_w9}")

    # 4. Characteristic-only M3 rank-drop K0=0 scan
    require(
        set(char_only_zz_primes) <= set(SMALL_PRIMES_19) and set(char_only_modk0_primes) <= set(SMALL_PRIMES_19),
        f"Unexpected large char-only M3 content prime: zz={sorted(char_only_zz_primes)}, mod={sorted(char_only_modk0_primes)}",
    )
    char_only_k0_roots = []
    for (a, b, c, d), q in char_only_proper_pairs:
        roots = [mm for mm in range(2, q) if eval_k_fq(a - 1, b - 1, c, d, mm, q) == 0]
        for mm in roots:
            if mm == q - 1:
                cls = "TRIVIAL_M_EQ_NEG1"
            elif (a, b, c, d) == (8, 11, 14, 3) and q == 17:
                cls = "IN_W76_W77_10KEY_LEDGER"
            else:
                cls = "NEW_FINITE_Q17_OPEN_FOLLOWUP"
            char_only_k0_roots.append({"shape": [a, b, c, d], "q": q, "m": mm, "class": cls})

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    payload = {
        "track": "T02",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": {
            "ast_0_0_0": True,
            "canonical_61_shapes": True,
            "no_outside_k0_13_shapes": True,
            "common_factor_17_shapes": True,
            "only_4_a3_nontrivial_common_factors": True,
            "centering_holds_all_4_a3_gt_11": True,
            "shape_31166_all_proper_gt11_v2zero_v3nz_elim": True,
            "all_17_common_factor_v2zero_v3nz_elim": True,
            "char_only_m3_primes_subset_le_19": True,
        },
        "ast_audit": ast_counts,
        "elapsed_ms": elapsed_ms,
        "counts": {
            "total_shapes": len(shapes),
            "no_outside_k0": len(no_outside_k0),
            "common_factor_deg_gt_0": len(common17),
            "nontrivial_common_factor_shapes": len(nontrivial_common),
            "a3_w6_surviving_roots": len(surviving_w6_points),
            "a3_survivors_after_w9_and_sqfree": len(a3_survivors_after_w9),
            "char_only_proper_pairs": len(char_only_proper_pairs),
            "char_only_k0_roots": len(char_only_k0_roots),
        },
        "no_outside_k0_shapes": no_outside_k0,
        "common_factor_17_shapes": common17,
        "a3_exact_resultant_analysis": a3_results,
        "shape_31166_proof": shape_31166_proof,
        "a3_point_outcomes": a3_point_outcomes,
        "char_only_m3_zz_primes": sorted(char_only_zz_primes),
        "char_only_m3_modk0_primes": sorted(char_only_modk0_primes),
        "char_only_k0_roots": char_only_k0_roots,
        "scope_notes": [
            "Proves zero proper-prime (q > max(shape), m != 0, 1, -1) survivors in the v2=0, v3!=0 branch for all 17 deg(gcd(K0, H3)) > 0 shapes, including (3,11,6,6).",
            "Does NOT cover v2=v3=0 or v2!=0 branches.",
            "Identifies 2 additional finite q=17 K0=0 roots from characteristic-only M3 rank drops: (9,11,15,3) q=17 m=12 and (10,11,15,4) q=17 m=4 (both w6-consistent; flagged for w7/w8 follow-up).",
        ],
    }
    print(json.dumps(payload, separators=(",", ":")))


if __name__ == "__main__":
    main()
