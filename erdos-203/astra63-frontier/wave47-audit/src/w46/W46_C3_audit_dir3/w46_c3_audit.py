#!/usr/bin/env python3
"""
WAVE 46 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W46-C3
Auditing Direction 3: W46-S8 (14x14 F_14), W46-S9 (15x15 H_15), W46-S10 (q=29, N=56).

Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w46_c3_audit.py
  - Exact integers / fractions.Fraction / SymPy ZZ only.
  - Zero bare assert statements.
  - RELEASE baselines untouched.
"""
import itertools
import json
import math
import time
from itertools import combinations
import sympy as sp

m = sp.Symbol("m")


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"AUDIT FAILURE: {msg}")


def modinv(x, q):
    return pow(x % q, q - 2, q)


def K_sym(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot += sp.binomial(cp, c1) * sp.binomial(dp, s) * (m ** s)
    return sp.expand(tot)


def K_mod(u, v, cp, dp, mv, q):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return 0
    tot = 0
    mpow = 1
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot = (tot + math.comb(cp, c1) * math.comb(dp, s) * mpow) % q
        mpow = (mpow * mv) % q
    return tot


def rref_mod(M, q):
    if not M or not M[0]:
        return [], [], 0
    nr, nc = len(M), len(M[0])
    A = [[x % q for x in row] for row in M]
    pivs = []
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = modinv(A[r][c], q)
        A[r] = [(x * inv) % q for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % q for j in range(nc)]
        pivs.append(c)
        r += 1
        if r == nr:
            break
    return A, pivs, r


def nullspace_mod(M, q):
    if not M or not M[0]:
        return []
    nc = len(M[0])
    A, pivs, _ = rref_mod(M, q)
    pset = set(pivs)
    out = []
    for fc in range(nc):
        if fc not in pset:
            vec = [0] * nc
            vec[fc] = 1
            for ri, pc in enumerate(pivs):
                vec[pc] = (-A[ri][fc]) % q
            out.append(vec)
    return out


def solve_linear_mod(M, rhs, q):
    if not M:
        return all(v % q == 0 for v in rhs), [], []
    nr, nc = len(M), len(M[0])
    if nc == 0:
        return all(v % q == 0 for v in rhs), [], []
    aug = [list(M[i]) + [rhs[i] % q] for i in range(nr)]
    A, pivs, _ = rref_mod(aug, q)
    if nc in pivs:
        return False, None, None
    pset = set(pivs)
    part = [0] * nc
    for ri, pc in enumerate(pivs):
        part[pc] = A[ri][nc]
    ns = []
    for fc in range(nc):
        if fc not in pset:
            vec = [0] * nc
            vec[fc] = 1
            for ri, pc in enumerate(pivs):
                vec[pc] = (-A[ri][fc]) % q
            ns.append(vec)
    return True, part, ns


def solve_unique(M, rhs, q):
    ok, sol, ns = solve_linear_mod(M, rhs, q)
    if not ok:
        return False, None
    require(len(ns) == 0, "Expected unique solution (full column rank)")
    return True, sol


def poly_trim_low(a, q):
    a = [x % q for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_mod_low(a, mod_p, q):
    a = poly_trim_low(a, q)
    dm = len(mod_p) - 1
    inv_lc = modinv(mod_p[-1], q)
    while len(a) - 1 >= dm:
        coef = (a[-1] * inv_lc) % q
        shift = len(a) - 1 - dm
        for i in range(dm + 1):
            a[shift + i] = (a[shift + i] - coef * mod_p[i]) % q
        while a and a[-1] == 0:
            a.pop()
    return a


def poly_mul_mod_low(a, b, mod_p, q):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % q
    return poly_mod_low(res, mod_p, q)


def poly_pow_mod_low(base, exp, mod_p, q):
    res = [1]
    b = poly_mod_low(base, mod_p, q)
    while exp > 0:
        if exp & 1:
            res = poly_mul_mod_low(res, b, mod_p, q)
        b = poly_mul_mod_low(b, b, mod_p, q)
        exp >>= 1
    return res


def poly_gcd_low(a, b, q):
    a = poly_trim_low(a, q)
    b = poly_trim_low(b, q)
    while b:
        r = poly_mod_low(a, b, q)
        a, b = b, r
    if a:
        inv_lc = modinv(a[-1], q)
        a = [(x * inv_lc) % q for x in a]
    return a


def frobenius_root_count(coeffs_high, q):
    mod_p = poly_trim_low(list(reversed(coeffs_high)), q)
    mq = poly_pow_mod_low([0, 1], q, mod_p, q)
    if len(mq) < 2:
        mq = mq + [0] * (2 - len(mq))
    mq[1] = (mq[1] - 1) % q
    g = poly_gcd_low(mq, mod_p, q)
    return max(0, len(g) - 1)


def build_Mk_mod(alpha, beta, c_sz, d_sz, k, mv, q):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = BETA_ub = beta - 1 - t
        rows.append([
            K_mod(ub + k, vb, c_sz, d_sz, mv, q),
            K_mod(ub, vb + k, c_sz, d_sz, mv, q),
            K_mod(ub, vb, c_sz - k, d_sz, mv, q),
            K_mod(ub, vb, c_sz, d_sz - k, mv, q),
        ])
    return rows


def build_hform_lin_M(alpha, beta, c_sz, d_sz, w, mv, q):
    sAB = (q - 1) if (w % 2 == 0) else 1
    sCD = 1 if (w % 2 == 0) else (q - 1)
    rows = []
    for t in range(w + 1):
        i = alpha - 1 - w + t
        j = beta - 1 - t
        rows.append([
            (sAB * K_mod(i + w, j, c_sz, d_sz, mv, q)) % q,
            (sAB * K_mod(i, j + w, c_sz, d_sz, mv, q)) % q,
            (sCD * K_mod(i, j, c_sz - w, d_sz, mv, q)) % q,
            (sCD * K_mod(i, j, c_sz, d_sz - w, mv, q)) % q,
        ])
    return rows


def quad_rhs_h_and_e(alpha, beta, c_sz, d_sz, w, p, v, mv, q):
    a1, b1, c1, d1 = v
    rhs_e, rhs_h = [], []
    for t in range(w + 1):
        i = alpha - 1 - w + t
        j = beta - 1 - t
        val_e = 0
        val_h = 0
        if i + p >= alpha:
            t_aa = a1 * a1 * K_mod(i + 2 * p, j, c_sz, d_sz, mv, q)
            t_ac = a1 * c1 * K_mod(i + p, j, c_sz - p, d_sz, mv, q)
            t_ad = a1 * d1 * K_mod(i + p, j, c_sz, d_sz - p, mv, q)
            val_e = (val_e + t_aa + t_ac + t_ad) % q
            val_h = (val_h + t_aa - t_ac - t_ad) % q
        if j + p >= beta:
            t_bb = b1 * b1 * K_mod(i, j + 2 * p, c_sz, d_sz, mv, q)
            t_bc = b1 * c1 * K_mod(i, j + p, c_sz - p, d_sz, mv, q)
            t_bd = b1 * d1 * K_mod(i, j + p, c_sz, d_sz - p, mv, q)
            val_e = (val_e + t_bb + t_bc + t_bd) % q
            val_h = (val_h + t_bb - t_bc - t_bd) % q
        if i + p >= alpha and j + p >= beta:
            t_ab = a1 * b1 * K_mod(i + p, j + p, c_sz, d_sz, mv, q)
            val_e = (val_e + t_ab) % q
            val_h = (val_h + t_ab) % q
        t_cd = c1 * d1 * K_mod(i, j, c_sz - p, d_sz - p, mv, q)
        val_e = (val_e + t_cd) % q
        val_h = (val_h + t_cd) % q
        rhs_h.append((-val_h) % q)
        rhs_e.append((-val_e) % q)
    return rhs_h, rhs_e


def m2_m4_to_m6_rhs_hform(alpha, beta, c_sz, d_sz, u2, u4, mv, q):
    """Standalone exact h-form nonlinear RHS for M_6^(h) * v_6 = RHS (variables = +eA, +eB, +eC, +eD)."""
    def cA(r):
        if r == 0: return 1
        if r == 2: return (-u2[0]) % q
        if r == 4: return (u2[0] * u2[0] - u4[0]) % q
        if r == 6: return (2 * u2[0] * u4[0] - pow(u2[0], 3, q)) % q
        return 0
    def cB(s):
        if s == 0: return 1
        if s == 2: return (-u2[1]) % q
        if s == 4: return (u2[1] * u2[1] - u4[1]) % q
        if s == 6: return (2 * u2[1] * u4[1] - pow(u2[1], 3, q)) % q
        return 0
    def cC(tc):
        if tc == 0: return 1
        if tc == 2: return u2[2] % q
        if tc == 4: return u4[2] % q
        return 0
    def cD(td):
        if td == 0: return 1
        if td == 2: return u2[3] % q
        if td == 4: return u4[3] % q
        return 0

    rhs = []
    ev = (0, 2, 4, 6)
    for t in range(7):
        i = alpha - 1 - 6 + t
        j = beta - 1 - t
        if i < 0 or j < 0:
            rhs.append(0)
            continue
        tot = 0
        for r in ev:
            ca = cA(r)
            if not ca:
                continue
            for s in ev:
                if r + s > 6:
                    continue
                cb = cB(s)
                if not cb:
                    continue
                for tc in ev:
                    if r + s + tc > 6:
                        continue
                    td = 6 - r - s - tc
                    if td not in ev or tc == 6 or td == 6:
                        continue
                    cc, cd = cC(tc), cD(td)
                    if not cc or not cd:
                        continue
                    tot = (tot + ca * cb * cc * cd * K_mod(i + r, j + s, c_sz - tc, d_sz - td, mv, q)) % q
        rhs.append((-tot) % q)
    return rhs


def m2_m4_to_m6_rhs_eform(alpha, beta, c_sz, d_sz, u2, u4, mv, q):
    """Exact e-form nonlinear RHS for M_6^(e) * v_6 = RHS (variables = -eA, -eB, +eC, +eD)."""
    def cA(r):
        if r == 0: return 1
        if r == 2: return u2[0] % q
        if r == 4: return (u2[0] * u2[0] + u4[0]) % q
        if r == 6: return (2 * u2[0] * u4[0] + pow(u2[0], 3, q)) % q
        return 0
    def cB(s):
        if s == 0: return 1
        if s == 2: return u2[1] % q
        if s == 4: return (u2[1] * u2[1] + u4[1]) % q
        if s == 6: return (2 * u2[1] * u4[1] + pow(u2[1], 3, q)) % q
        return 0
    def cC(tc):
        if tc == 0: return 1
        if tc == 2: return u2[2] % q
        if tc == 4: return u4[2] % q
        return 0
    def cD(td):
        if td == 0: return 1
        if td == 2: return u2[3] % q
        if td == 4: return u4[3] % q
        return 0

    rhs = []
    ev = (0, 2, 4, 6)
    for t in range(7):
        i = alpha - 1 - 6 + t
        j = beta - 1 - t
        if i < 0 or j < 0:
            rhs.append(0)
            continue
        tot = 0
        for r in ev:
            ca = cA(r)
            if not ca:
                continue
            for s in ev:
                if r + s > 6:
                    continue
                cb = cB(s)
                if not cb:
                    continue
                for tc in ev:
                    if r + s + tc > 6:
                        continue
                    td = 6 - r - s - tc
                    if td not in ev or tc == 6 or td == 6:
                        continue
                    cc, cd = cC(tc), cD(td)
                    if not cc or not cd:
                        continue
                    tot = (tot + ca * cb * cc * cd * K_mod(i + r, j + s, c_sz - tc, d_sz - td, mv, q)) % q
        rhs.append((-tot) % q)
    return rhs


def cross_ratio_exact(s0, s1, s2, s3, q):
    def det(u, v):
        if u is None and v is None: return 0
        if u is None: return -1
        if v is None: return 1
        return (v - u) % q
    num = (det(s0, s3) * det(s1, s2)) % q
    den = (det(s1, s3) * det(s0, s2)) % q
    return (num * modinv(den, q)) % q


def s4_orbit_exact(a, b, c, d, mv, q):
    vals = [a, b, c, d]
    slopes = [0, None, 1, mv % q]
    out = set()
    for p in itertools.permutations(range(4)):
        t = (vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]])
        mp = cross_ratio_exact(slopes[p[0]], slopes[p[1]], slopes[p[2]], slopes[p[3]], q)
        out.add((t[0], t[1], t[2], t[3], mp))
    return out


def s4_canon(orb):
    return min(orb, key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]))


def audit_s8():
    print("\n=== AUDIT 1: W46-S8 (14x14 F_14 Infinite Theorem) ===")
    d = json.load(open("/working_dir/c_6a39ed10f81dc67f/w46_s8_14x14_results.json"))
    H14 = K_sym(13, 13, 13, 13)
    F14, rem = sp.div(H14, m + 1, m, domain="ZZ")
    F14 = sp.expand(F14)
    require(rem == 0, "H14 not divisible by (m+1)")
    F14_poly = sp.Poly(F14, m, domain="ZZ")
    coeffs = [int(c) for c in F14_poly.all_coeffs()]
    require(F14_poly.degree() == 12, f"deg(F14)={F14_poly.degree()} != 12")
    require(bool(F14_poly.is_irreducible), "F14 not irreducible over Q")
    require(coeffs == list(reversed(coeffs)), "F14 not palindromic")
    f1 = int(F14.subs(m, 1))
    fac1 = sp.factorint(f1)
    require(f1 == 5200300 and fac1 == {2: 2, 5: 2, 7: 1, 17: 1, 19: 1, 23: 1}, f"Bad F14(1)={f1}")

    cands = [int(x) for x in d["candidate_primes_ge_15"]]
    expected_cands = [
        17, 19, 23, 131, 313, 1087, 14135863187, 49595920151,
        1603737700345969813, 20171712952259841782077,
        8481843366936542380803884117798843,
    ]
    require(cands == expected_cands, "Candidate prime list mismatch")
    for p in cands:
        require(bool(sp.isprime(p)), f"Non-prime candidate {p}")

    # Confirm q = 29 has 0 roots of F_14(m) mod 29
    f14_mod29_roots = [mv for mv in range(29) if int(F14_poly.eval(mv)) % 29 == 0]
    require(f14_mod29_roots == [] and frobenius_root_count(coeffs, 29) == 0, "F14 has root mod 29!")
    print(f"  [OK] F14 deg=12, irred=True, palindromic=True, F14(1)=5200300={fac1}")
    print(f"  [OK] All {len(cands)} candidate primes >= 15 verified sp.isprime == True")
    print(f"  [OK] F14 mod 29 has 0 roots (exhaustive + Frobenius)")

    # Verify nullity-2 M_2 pencil kills on q=313 and q=49595920151 in standalone h-form
    pencil_targets = [
        (313, 77),
        (313, 187),
        (49595920151, 22465640419),
        (49595920151, 27130279370),
    ]
    pencil_results = []
    for q, mv in pencil_targets:
        require(int(F14_poly.eval(mv)) % q == 0, f"m={mv} not root of F14 mod {q}")
        M2_h = build_hform_lin_M(14, 14, 13, 13, 2, mv, q)
        M4_h = build_hform_lin_M(14, 14, 13, 13, 4, mv, q)
        M6_h = build_hform_lin_M(14, 14, 13, 13, 6, mv, q)
        ns2 = nullspace_mod(M2_h, q)
        require(len(ns2) == 2, f"Expected nullity 2 for M2 at q={q}, m={mv}, got {len(ns2)}")
        v0, v1 = ns2[0], ns2[1]
        # Build quadratic form of det([M4_h | rhs4_h(s*v0 + t*v1)]) = A*s^2 + B*s*t + C*t^2
        # Evaluate at (s,t) = (1,0), (0,1), (1,1) to get A, C, A+B+C!
        def det5_at(st):
            s_v, t_v = st
            u = [(s_v * v0[i] + t_v * v1[i]) % q for i in range(4)]
            rhs4_h, _ = quad_rhs_h_and_e(14, 14, 13, 13, 4, 2, u, mv, q)
            aug = [M4_h[r] + [rhs4_h[r]] for r in range(5)]
            # 5x5 determinant mod q
            det = 1
            A = [[x % q for x in row] for row in aug]
            for col in range(5):
                piv = None
                for r in range(col, 5):
                    if A[r][col] != 0:
                        piv = r
                        break
                if piv is None:
                    return 0
                if piv != col:
                    A[col], A[piv] = A[piv], A[col]
                    det = (-det) % q
                pv = A[col][col]
                det = (det * pv) % q
                inv = modinv(pv, q)
                for r in range(col + 1, 5):
                    if A[r][col] != 0:
                        f = (A[r][col] * inv) % q
                        for c in range(col, 5):
                            A[r][c] = (A[r][c] - f * A[col][c]) % q
            return det

        cA = det5_at((1, 0))
        cC = det5_at((0, 1))
        cS = det5_at((1, 1))
        cB = (cS - cA - cC) % q
        disc = (cB * cB - 4 * cA * cC) % q
        # Find ALL roots in P^1(F_q)
        st_roots = []
        if cA == 0 and cB == 0 and cC == 0:
            raise RuntimeError(f"Identically zero quadratic pencil at q={q}, m={mv}")
        if cA == 0:
            st_roots.append((1, 0))
            if cB != 0:
                st_roots.append(((-cC * modinv(cB, q)) % q, 1))
        else:
            sq_list = [int(x) for x in sp.sqrt_mod(disc, q, all_roots=True)] if (disc == 0 or pow(disc, (q - 1) // 2, q) == 1) else []
            inv2A = modinv((2 * cA) % q, q)
            for sd in sq_list:
                s_val = ((-cB + sd) * inv2A) % q
                st_roots.append((s_val, 1))
        require(len(st_roots) == 2, f"Expected 2 projective roots at q={q}, m={mv}, got {len(st_roots)}")
        branches = []
        for s_v, t_v in st_roots:
            u2 = [(s_v * v0[i] + t_v * v1[i]) % q for i in range(4)]
            rhs4_h, _ = quad_rhs_h_and_e(14, 14, 13, 13, 4, 2, u2, mv, q)
            ok4, u4 = solve_unique(M4_h, rhs4_h, q)
            require(ok4, f"Expected ok4=True at q={q}, m={mv}, st={(s_v, t_v)}")
            rhs6_h = m2_m4_to_m6_rhs_hform(14, 14, 13, 13, u2, u4, mv, q)
            ok6, _ = solve_unique(M6_h, rhs6_h, q)
            require(not ok6, f"SURVIVOR FOUND at q={q}, m={mv}, st={(s_v, t_v)}")
            branches.append({"st": [str(s_v), str(t_v)], "ok4": ok4, "ok6": ok6})
        pencil_results.append({"q": str(q), "m": str(mv), "branches": branches})
        print(f"  [OK] Pencil kill q={q}, m={mv}: 2/2 roots have ok4=True, ok6=False (standalone h-form)")

    # Verify M_2 * M_4 -> M_6 on 14135863187 and 1603737700345969813 (from closure_records)
    m246_targets = []
    for rec in d["closure_records"]:
        if rec["q"] in ("14135863187", "1603737700345969813") and "m" in rec:
            q, mv = int(rec["q"]), int(rec["m"])
            require(int(F14_poly.eval(mv)) % q == 0, f"m={mv} not root of F14 mod {q}")
            M2_h = build_hform_lin_M(14, 14, 13, 13, 2, mv, q)
            M4_h = build_hform_lin_M(14, 14, 13, 13, 4, mv, q)
            M6_h = build_hform_lin_M(14, 14, 13, 13, 6, mv, q)
            ns2 = nullspace_mod(M2_h, q)
            require(len(ns2) == 1, f"Expected nullity 1 for M2 at q={q}, m={mv}")
            u2 = ns2[0]
            rhs4_h, _ = quad_rhs_h_and_e(14, 14, 13, 13, 4, 2, u2, mv, q)
            ok4, u4 = solve_unique(M4_h, rhs4_h, q)
            if not ok4:
                m246_targets.append({"q": str(q), "m": str(mv), "ok4": False, "ok6": None, "method": "M2->M4"})
                print(f"  [OK] M2->M4 kill q={q}, m={mv}: ok4=False (standalone h-form)")
            else:
                rhs6_h = m2_m4_to_m6_rhs_hform(14, 14, 13, 13, u2, u4, mv, q)
                ok6, _ = solve_unique(M6_h, rhs6_h, q)
                require(not ok6, f"Expected ok6=False at q={q}, m={mv}")
                m246_targets.append({"q": str(q), "m": str(mv), "ok4": True, "ok6": False, "method": "M2*M4->M6"})
                print(f"  [OK] M2*M4->M6 kill q={q}, m={mv}: ok4=True, ok6=False (standalone h-form)")
    require(len(m246_targets) == 6, f"Expected 6 roots across the two large primes, got {len(m246_targets)}")

    return {
        "verdict": "PASS",
        "deg_F14": 12,
        "irreducible": True,
        "palindromic": True,
        "F14_at_1": f1,
        "candidates_verified_prime": len(cands),
        "q29_root_count": 0,
        "pencil_kills_verified": pencil_results,
        "m2m4_m6_kills_verified": m246_targets,
    }


def audit_s9():
    print("\n=== AUDIT 2: W46-S9 (15x15 H_15 = 0 Infinite Theorem) ===")
    d = json.load(open("/working_dir/c_5014736f6187036d/w46_s9_15x15_results.json"))
    H15 = K_sym(14, 14, 14, 14)
    H15_binom = sp.expand(sum((sp.binomial(14, j) ** 2) * (m ** j) for j in range(15)))
    require(sp.expand(H15 - H15_binom) == 0, "K(14,14,14,14) != sum C(14,j)^2 m^j")
    H15_poly = sp.Poly(H15, m, domain="ZZ")
    coeffs = [int(c) for c in H15_poly.all_coeffs()]
    require(H15_poly.degree() == 14, "deg(H15) != 14")
    require(bool(H15_poly.is_irreducible), "H15 not irreducible over Q")
    require(coeffs == list(reversed(coeffs)), "H15 not palindromic")
    h1 = int(H15.subs(m, 1))
    fac1 = sp.factorint(h1)
    require(h1 == 40116600 and fac1 == {2: 3, 3: 3, 5: 2, 17: 1, 19: 1, 23: 1}, f"Bad H15(1)={h1}")

    expected_primes = [17, 19, 23, 29, 59, 3373, 1624854422124096317140616552479]
    json_primes = [int(x) for x in d["odd_minor_resultants"]["all_candidate_primes_ge15"]]
    require(json_primes == expected_primes, f"S9 prime list mismatch: {json_primes}")
    for p in expected_primes:
        require(bool(sp.isprime(p)), f"Non-prime {p}")

    # Verify zero-root primes via Frobenius
    for q in [29, 3373, 1624854422124096317140616552479]:
        cnt = frobenius_root_count(coeffs, q)
        require(cnt == 0, f"Expected 0 roots mod {q}, got {cnt}")
    print(f"  [OK] H15 deg=14, irred=True, palindromic=True, H15(1)=40116600={fac1}")
    print(f"  [OK] All 7 minor-resultant primes >= 15 verified sp.isprime == True")
    print(f"  [OK] Zero-root primes [29, 3373, 1624854422124096317140616552479] verified Frob=0")

    # Verify M_1[:,C,D] and M_3 resultant primes >= 15 directly in ZZ[m]/(H15)
    H15_sym = sp.Poly(coeffs, m, domain=sp.ZZ)
    def res_H(expr):
        p = sp.rem(sp.Poly(expr, m, domain=sp.ZZ), H15_sym, m)
        return abs(int(sp.resultant(p, H15_sym)))

    M1 = [[K_sym(13 + t, 14 - t, 14, 14 - 1) if c == 3 else K_sym(13 + t, 14 - t, 14 - 1, 14) for c in (2, 3)] for t in range(2)]
    d1 = sp.expand(M1[0][0] * M1[1][1] - M1[0][1] * M1[1][0])
    r1_primes = sorted(p for p in sp.factorint(res_H(d1)) if p >= 15)
    require(r1_primes == [17, 19, 23], f"M1 primes mismatch: {r1_primes}")

    M3 = sp.Matrix([[
        K_sym(11 + t + 3, 14 - t, 14, 14),
        K_sym(11 + t, 14 - t + 3, 14, 14),
        K_sym(11 + t, 14 - t, 11, 14),
        K_sym(11 + t, 14 - t, 14, 11),
    ] for t in range(4)])
    r3 = res_H(M3.det())
    r3_primes = sorted(p for p in sp.factorint(r3) if p >= 15)
    require(r3_primes == expected_primes, f"M3 primes mismatch: {r3_primes}")
    print(f"  [OK] M1_CD res primes >=15 = {r1_primes}; M3 res primes >=15 = {r3_primes}")

    # Verify M_2->M_4 and M_3->M_6 kills on q=19 (m=7,11) and q=59 (m=36,41) in BOTH e-form and h-form
    killed_roots = []
    for q, mv in [(19, 7), (19, 11), (59, 36), (59, 41)]:
        require(int(H15_poly.eval(mv)) % q == 0, f"m={mv} not root of H15 mod {q}")
        M2_e = build_Mk_mod(15, 15, 14, 14, 2, mv, q)
        M3_e = build_Mk_mod(15, 15, 14, 14, 3, mv, q)
        M4_e = build_Mk_mod(15, 15, 14, 14, 4, mv, q)
        M6_e = build_Mk_mod(15, 15, 14, 14, 6, mv, q)
        M2_h = build_hform_lin_M(15, 15, 14, 14, 2, mv, q)
        M3_h = build_hform_lin_M(15, 15, 14, 14, 3, mv, q)
        M4_h = build_hform_lin_M(15, 15, 14, 14, 4, mv, q)
        M6_h = build_hform_lin_M(15, 15, 14, 14, 6, mv, q)

        ns2_e, ns2_h = nullspace_mod(M2_e, q), nullspace_mod(M2_h, q)
        ns3_e, ns3_h = nullspace_mod(M3_e, q), nullspace_mod(M3_h, q)
        require(len(ns2_e) == 1 and len(ns2_h) == 1, f"Bad M2 nullity at q={q}, m={mv}")
        require(len(ns3_e) == 1 and len(ns3_h) == 1, f"Bad M3 nullity at q={q}, m={mv}")

        _, rhs4_e = quad_rhs_h_and_e(15, 15, 14, 14, 4, 2, ns2_e[0], mv, q)
        rhs4_h, _ = quad_rhs_h_and_e(15, 15, 14, 14, 4, 2, ns2_h[0], mv, q)
        ok4_e, _ = solve_unique(M4_e, rhs4_e, q)
        ok4_h, _ = solve_unique(M4_h, rhs4_h, q)
        require((not ok4_e) and (not ok4_h), f"M2->M4 failed to kill q={q}, m={mv}")

        _, rhs6_e = quad_rhs_h_and_e(15, 15, 14, 14, 6, 3, ns3_e[0], mv, q)
        rhs6_h, _ = quad_rhs_h_and_e(15, 15, 14, 14, 6, 3, ns3_h[0], mv, q)
        ok6_e, _ = solve_unique(M6_e, rhs6_e, q)
        ok6_h, _ = solve_unique(M6_h, rhs6_h, q)
        require((not ok6_e) and (not ok6_h), f"M3->M6 failed to kill q={q}, m={mv}")

        killed_roots.append({"q": q, "m": mv, "ok4_e": ok4_e, "ok4_h": ok4_h, "ok6_e": ok6_e, "ok6_h": ok6_h})
        print(f"  [OK] q={q}, m={mv}: killed by M2->M4 and M3->M6 in both e-form and h-form")

    require(d["Q0_excluding_degenerate_m1"] == 17 and d["Q0_including_degenerate_m1"] == 29, "Q0 mismatch")
    print("  [OK] Locked thresholds confirmed: Q_0 = 17 (m != 1), Q_0 = 29 (including m = 1)")

    return {
        "verdict": "PASS",
        "deg_H15": 14,
        "irreducible": True,
        "H15_at_1": h1,
        "M1_primes_ge15": r1_primes,
        "M3_primes_ge15": r3_primes,
        "zero_root_primes_verified": [29, 3373, "1624854422124096317140616552479"],
        "killed_roots_verified": killed_roots,
        "Q0_excluding_degenerate_m1": 17,
        "Q0_including_degenerate_m1": 29,
    }


def check_m2m4_to_m6_independent(can, q):
    a, b, c, d, mv = can
    alpha, beta = q - a, q - b
    sizes = [alpha, beta, c, d]
    def active_cols(w):
        return [2, 3] if w == 1 else [ci for ci, sz in enumerate(sizes) if sz >= w]

    M2_e, M4_e, M6_e = (build_Mk_mod(alpha, beta, c, d, w, mv, q) for w in (2, 4, 6))
    M2_h, M4_h, M6_h = (build_hform_lin_M(alpha, beta, c, d, w, mv, q) for w in (2, 4, 6))

    cols2, cols4, cols6 = active_cols(2), active_cols(4), active_cols(6)
    sub2_e = [[r[ci] for ci in cols2] for r in M2_e]
    sub2_h = [[r[ci] for ci in cols2] for r in M2_h]
    sub4_e = [[r[ci] for ci in cols4] for r in M4_e]
    sub4_h = [[r[ci] for ci in cols4] for r in M4_h]
    sub6_e = [[r[ci] for ci in cols6] for r in M6_e]
    sub6_h = [[r[ci] for ci in cols6] for r in M6_h]

    ns2_e = []
    for v in nullspace_mod(sub2_e, q):
        fv = [0, 0, 0, 0]
        for idx, ci in enumerate(cols2): fv[ci] = v[idx]
        ns2_e.append(fv)
    ns2_h = []
    for v in nullspace_mod(sub2_h, q):
        fv = [0, 0, 0, 0]
        for idx, ci in enumerate(cols2): fv[ci] = v[idx]
        ns2_h.append(fv)

    dim = len(ns2_e)
    require(dim == len(ns2_h), "e/h M2 nullity mismatch")
    if dim == 0:
        return 0, 0, 0, 0

    def proj_pts(k):
        if k == 1: return [(1,)]
        if k == 2: return [(0, 1)] + [(1, t) for t in range(q)]
        pts = []
        for lead in range(k):
            pref = (0,) * lead + (1,)
            for tail in itertools.product(range(q), repeat=k - 1 - lead):
                pts.append(pref + tail)
        return pts

    tot_ok4 = 0
    surv_e = 0
    surv_h = 0
    mm = 0
    for coeffs in proj_pts(dim):
        # e-form
        u_e = [0, 0, 0, 0]
        for co, vec in zip(coeffs, ns2_e):
            if co:
                for k in range(4): u_e[k] = (u_e[k] + co * vec[k]) % q
        _, rhs4_e = quad_rhs_h_and_e(alpha, beta, c, d, 4, 2, u_e, mv, q)
        ok4_e, p4_e, ns4_sub_e = solve_linear_mod(sub4_e, rhs4_e, q)
        # h-form
        u_h = [0, 0, 0, 0]
        for co, vec in zip(coeffs, ns2_h):
            if co:
                for k in range(4): u_h[k] = (u_h[k] + co * vec[k]) % q
        rhs4_h, _ = quad_rhs_h_and_e(alpha, beta, c, d, 4, 2, u_h, mv, q)
        ok4_h, p4_h, ns4_sub_h = solve_linear_mod(sub4_h, rhs4_h, q)
        require(ok4_e == ok4_h, f"e/h M2->M4 mismatch on {can}")
        if not ok4_e:
            continue
        tot_ok4 += 1

        e4_0 = [0, 0, 0, 0]
        for idx, ci in enumerate(cols4): e4_0[ci] = p4_e[idx]
        ns4_e = []
        for v in ns4_sub_e:
            fv = [0, 0, 0, 0]
            for idx, ci in enumerate(cols4): fv[ci] = v[idx]
            ns4_e.append(fv)
        c0_e = m2_m4_to_m6_rhs_eform(alpha, beta, c, d, u_e, e4_0, mv, q)
        wcols_e = []
        for fv in ns4_e:
            ep = [(e4_0[k] + fv[k]) % q for k in range(4)]
            cp = m2_m4_to_m6_rhs_eform(alpha, beta, c, d, u_e, ep, mv, q)
            wcols_e.append([(c0_e[ri] - cp[ri]) % q for ri in range(7)])
        aug_e = [list(sub6_e[ri]) + [wc[ri] for wc in wcols_e] for ri in range(7)]
        ok6_e = solve_linear_mod(aug_e, c0_e, q)[0] if (aug_e and aug_e[0]) else all(v == 0 for v in c0_e)

        h4_0 = [0, 0, 0, 0]
        for idx, ci in enumerate(cols4): h4_0[ci] = p4_h[idx]
        ns4_h = []
        for v in ns4_sub_h:
            fv = [0, 0, 0, 0]
            for idx, ci in enumerate(cols4): fv[ci] = v[idx]
            ns4_h.append(fv)
        c0_h = m2_m4_to_m6_rhs_hform(alpha, beta, c, d, u_h, h4_0, mv, q)
        wcols_h = []
        for fv in ns4_h:
            hp = [(h4_0[k] + fv[k]) % q for k in range(4)]
            cp = m2_m4_to_m6_rhs_hform(alpha, beta, c, d, u_h, hp, mv, q)
            wcols_h.append([(c0_h[ri] - cp[ri]) % q for ri in range(7)])
        aug_h = [list(sub6_h[ri]) + [wc[ri] for wc in wcols_h] for ri in range(7)]
        ok6_h = solve_linear_mod(aug_h, c0_h, q)[0] if (aug_h and aug_h[0]) else all(v == 0 for v in c0_h)

        if ok6_e != ok6_h:
            mm += 1
        if ok6_e:
            surv_e += 1
        if ok6_h:
            surv_h += 1
    return tot_ok4, surv_e, surv_h, mm


def audit_s10():
    print("\n=== AUDIT 3: W46-S10 (q=29, N=56, 142 Open Orbits) ===")
    q = 29
    w45 = json.load(open("/working_dir/c_e5b12b56e3f731c2/w45_s10_q29_results.json"))
    d = json.load(open("/working_dir/c_b248e70898a423d1/w46_s10_q29_results.json"))

    # 1. Re-verify all 29 eliminated orbits under pure filter-free M2*M4->M6 (both e and h)
    elim_recs = d["m2m4_m6_check"]["eliminated"]
    require(len(elim_recs) == 29, f"Expected 29 eliminated, got {len(elim_recs)}")
    mm_tot = 0
    for rec in elim_recs:
        can = tuple(rec["canon"])
        tok, se, sh, mm = check_m2m4_to_m6_independent(can, q)
        mm_tot += mm
        require(se == 0 and sh == 0 and mm == 0, f"Eliminated orbit {can} survived: ok4={tok} se={se} sh={sh} mm={mm}")
    print(f"  [OK] 29/29 eliminated orbits confirmed dead (0 surviving lines in BOTH e-form and h-form)")

    # 2. Verify 0 false kills on all 44 W45 2xk witnesses (with all_odd_full)
    w45_wit_canons = set(
        tuple(x["canon"]) for x in w45["new_2x_odd_d1_family_witnesses"] if x["in_198_w44_survivors"]
    )
    w45_wit_canons |= set(tuple(x["canon"]) for x in w45["extra_2xk_single_cycle_witnesses_in_198"])
    require(len(w45_wit_canons) == 44, f"Expected 44 W45 witnesses, got {len(w45_wit_canons)}")
    fk_w45 = 0
    for can in sorted(w45_wit_canons):
        tok, se, sh, mm = check_m2m4_to_m6_independent(can, q)
        mm_tot += mm
        if tok > 0 and se == 0:
            rec = next(x for x in w45["orbit_records"] if tuple(x["canon"]) == can)
            if rec["all_odd_full"]:
                fk_w45 += 1
    require(fk_w45 == 0, f"False kills on W45 witnesses: {fk_w45}")
    print(f"  [OK] 0 false kills on all 44 W45 2xk witnesses (e-vs-h mismatches={mm_tot})")

    # 3. Independently verify EVERY ONE of the 56 new witnesses covers 841/841 points with N=56 lines
    new_wits = d["new_witnesses"]
    require(len(new_wits) == 56, f"Expected 56 new witnesses, got {len(new_wits)}")
    fam_counts = {}
    new_wit_canons = set()
    for w in new_wits:
        fam = w["family"]
        fam_counts[fam] = fam_counts.get(fam, 0) + 1
        can = tuple(w["canon"])
        new_wit_canons.add(can)
        A_c, B_c, C, D = set(w["A_c"]), set(w["B_c"]), set(w["C"]), set(w["D"])
        mv = int(w["alpha_beta_c_d_m"][4]) if "alpha_beta_c_d_m" in w else int(w["rep_c_d_m"][2])
        N_lines = len(A_c) + len(B_c) + len(C) + len(D)
        require(N_lines == 56, f"Witness {can} has N={N_lines} != 56")
        covered = 0
        for x in range(q):
            inA = (x in A_c)
            for y in range(q):
                if inA or (y in B_c) or ((x + y) % q in C) or ((x + mv * y) % q in D):
                    covered += 1
        require(covered == 841, f"Witness {can} covers {covered}/841")
        # Confirm witness really belongs to its claimed S4 canonical orbit
        orb = s4_orbit_exact(len(A_c), len(B_c), len(C), len(D), mv, q)
        require(s4_canon(orb) == can, f"Witness {can} does not match its S4 orbit canon")
    print(f"  [OK] 56/56 new witnesses cover 841/841 with N=56 lines and match S4 orbit canon: {fam_counts}")

    # 4. Verify exact 0 false kills on W46 new witnesses
    fk_w46 = 0
    for w in new_wits:
        can = tuple(w["canon"])
        tok, se, sh, mm = check_m2m4_to_m6_independent(can, q)
        mm_tot += mm
        if tok > 0 and se == 0:
            rec = next(x for x in w45["orbit_records"] if tuple(x["canon"]) == can)
            if rec["all_odd_full"]:
                fk_w46 += 1
    require(fk_w46 == 0 and mm_tot == 0, f"False kills on W46={fk_w46}, mm={mm_tot}")
    print(f"  [OK] 0 false kills on all 56 W46 new witnesses (total e-vs-h mismatches={mm_tot})")

    # 5. Disjoint accounting across W44, W45, W46
    w45_elim_canons = set(tuple(r["canon"]) for r in w45["orbit_records"] if not r["status"].startswith("OPEN"))
    open_142_canons = set(
        tuple(r["canon"]) for r in w45["orbit_records"]
        if r["status"].startswith("OPEN") and tuple(r["canon"]) not in w45_wit_canons
    )
    elim_canons = set(tuple(r["canon"]) for r in elim_recs)
    still_open_canons = set(tuple(r["canon"]) for r in d["still_open_orbits"])

    require(len(open_142_canons) == 142, f"Expected 142 open from W45, got {len(open_142_canons)}")
    require(len(elim_canons) == 29 and len(new_wit_canons) == 56 and len(still_open_canons) == 57, "Counts mismatch")
    require(elim_canons | new_wit_canons | still_open_canons == open_142_canons, "Union != 142 open")
    require(len(elim_canons & new_wit_canons) == 0, "Overlap elim & new_wit")
    require(len(elim_canons & still_open_canons) == 0, "Overlap elim & still_open")
    require(len(new_wit_canons & still_open_canons) == 0, "Overlap new_wit & still_open")
    require(len((elim_canons | new_wit_canons) & (w45_wit_canons | w45_elim_canons)) == 0, "Overlap with W45")
    print("  [OK] Exact disjoint accounting verified: 142 = 29 + 56 + 57 (0 overlaps across W44/W45/W46)")

    return {
        "verdict": "PASS",
        "eliminated_verified": 29,
        "new_witnesses_verified": 56,
        "family_counts": fam_counts,
        "false_kills_w45": fk_w45,
        "false_kills_w46": fk_w46,
        "e_vs_h_mismatches": mm_tot,
        "disjoint_accounting": "142 = 29 + 56 + 57 (0 overlaps)",
    }


def main():
    t0 = time.perf_counter()
    r_s8 = audit_s8()
    r_s9 = audit_s9()
    r_s10 = audit_s10()
    dt = round(time.perf_counter() - t0, 2)
    out = {
        "council": "W46-C3",
        "role": "Independent Cross-Domain Adversarial Audit of Direction 3 (W46-S8, W46-S9, W46-S10)",
        "erdos_problem_203_status": "OPEN",
        "overall_verdict": "PASS",
        "elapsed_seconds": dt,
        "W46_S8": r_s8,
        "W46_S9": r_s9,
        "W46_S10": r_s10,
    }
    out_path = "/working_dir/c_26255987acde55c6/w46_c3_audit.json"
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\n=== OVERALL VERDICT: PASS ({dt}s) -> saved {out_path} ===")


if __name__ == "__main__":
    main()
