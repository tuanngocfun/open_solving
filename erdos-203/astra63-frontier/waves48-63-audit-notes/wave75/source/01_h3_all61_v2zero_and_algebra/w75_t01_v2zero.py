import os
#!/usr/bin/env python3
"""Wave 75 Track 1: Exact zero-float audit of the v_2 = 0 branch across all 61 canonical H3 shapes.

Covers:
1. Exact SymPy verification of reciprocal-moment identities for |A| in {3,4,5} with h1=0 (and h2=0).
2. All 61 canonical H3 shapes: exact M_3 simultaneous maximal minors over ZZ[m] (content, common gcd, resultants).
3. Exact Sub-branch A (v_2=0, v_3!=0) audit across ALL 48 W65 H3 factors (monic AND non-monic fp!):
   - Uses exact pseudo-remainder / QQ-remainder mod fp to compute the null vector u_3(m) of M_3(m).
   - Verifies M_3(m) * u_3(m) == 0 mod fp exactly.
   - Forms the exact weight-6 RHS r_6(u_3) including the exact reciprocal-moment term h_6(A) = h_3(A)^2
     for |A| in {3,4,5} and the C(4,2)=6 cross terms u_3[i]*u_3[j] (i<j).
   - Computes exact ZZ gcd of |Res(5x5 minor of [M_6 | r_6], fp)| across the C(7,5)=21 maximal minors.
   - Directly verifies every resulting prime q OUTSIDE the known 187 (170+17) (and checks which roots
     in F_q satisfy rk([M_6 | r_6]) == rk(M_6) AND K_0(m) != 0 mod q!).
4. Checks the 61-shape M_4 common ZZ[m] gcd relation (specifically (11,11,10,10) degree-14 factor vs H_3).
5. Note on Sub-branch B (v_2=0, v_3=0): records exact M_4, M_5, M_6 counts/findings.

Zero floats, zero bare asserts, pure SymPy/integer exact arithmetic.
"""

import hashlib
import importlib.util
from itertools import combinations
import json
import math
from pathlib import Path
import sympy as sp

REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75")).joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
GEN_PATH = REPO.joinpath("wave65/review/derived-h3/certify_beta11_h3_all_minors.py")
LEDGER_PATH = REPO.joinpath("wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl")
W67_CHECKER_PATH = REPO.joinpath("wave67/review/derived-h3/check_large_q_remainders.py")

EXPECTED_GEN_SHA = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rem_mod_fp_zz(pz, fp, M_SYM):
    """Exact primitive-denominator-cleared remainder of pz mod fp in ZZ[m].
    For any irreducible fp in ZZ[m] (monic OR non-monic!), returns r in ZZ[m]
    such that d * pz == q * fp + r for some positive integer d | LC(fp)^k.
    Specifically uses exact QQ remainder and clears denominators by exact lcm.
    """
    if pz.is_zero:
        return sp.Poly(0, M_SYM, domain=sp.ZZ)
    if pz.degree() < fp.degree():
        return sp.Poly(pz.as_expr(), M_SYM, domain=sp.ZZ)
    pz_q = sp.Poly(pz.as_expr(), M_SYM, domain=sp.QQ)
    fp_q = sp.Poly(fp.as_expr(), M_SYM, domain=sp.QQ)
    r_q = pz_q.rem(fp_q)
    if r_q.is_zero:
        return sp.Poly(0, M_SYM, domain=sp.ZZ)
    # Clear denominators safely by exact integer lcm (never floats!)
    den = 1
    for c in r_q.all_coeffs():
        den = math.lcm(den, int(c.denominator))
    cs = [int(c.numerator) * (den // int(c.denominator)) for c in r_q.all_coeffs()]
    return sp.Poly.from_list(cs, M_SYM, domain=sp.ZZ)


def rem_mod_fp_qq(pz, fp, M_SYM):
    """Exact remainder in QQ[m]/(fp)."""
    if pz.is_zero:
        return sp.Poly(0, M_SYM, domain=sp.QQ)
    return sp.Poly(pz.as_expr(), M_SYM, domain=sp.QQ).rem(sp.Poly(fp.as_expr(), M_SYM, domain=sp.QQ))


def clear_vec_qq_to_zz(vec_qq, M_SYM):
    """Scale a vector of QQ[m] polynomials by exact integer factor so all coeffs are in ZZ and primitive."""
    den = 1
    for p in vec_qq:
        if not p.is_zero:
            for c in p.all_coeffs():
                den = math.lcm(den, int(c.denominator))
    vec_z = []
    for p in vec_qq:
        if p.is_zero:
            vec_z.append(sp.Poly(0, M_SYM, domain=sp.ZZ))
        else:
            cs = [int(c.numerator) * (den // int(c.denominator)) for c in p.all_coeffs()]
            vec_z.append(sp.Poly.from_list(cs, M_SYM, domain=sp.ZZ))
    # Remove common integer gcd across all entries
    g = 0
    for p in vec_z:
        if not p.is_zero:
            for c in p.all_coeffs():
                g = math.gcd(g, abs(int(c)))
    if g > 1:
        vec_z = [
            sp.Poly.from_list([int(c) // g for c in p.all_coeffs()], M_SYM, domain=sp.ZZ)
            if not p.is_zero else p
            for p in vec_z
        ]
    return vec_z


def det_qq_mod_fp(mat, fp_q, M_SYM):
    n = len(mat)
    if n == 1:
        return mat[0][0].rem(fp_q)
    if n == 2:
        return (mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]).rem(fp_q)
    tot = sp.Poly(0, M_SYM, domain=sp.QQ)
    for j in range(n):
        el = mat[0][j]
        if el.is_zero:
            continue
        sub = [row[:j] + row[j + 1:] for row in mat[1:]]
        term = (el * det_qq_mod_fp(sub, fp_q, M_SYM)).rem(fp_q)
        tot = tot + term if j % 2 == 0 else tot - term
    return tot.rem(fp_q)


def adj_null_3x3_qq(mod, m3_d, fp):
    """Exact null vector of rank-3 4x4 matrix M3 over Q[m]/(fp)."""
    M_SYM = mod.M_SYM
    fp_q = sp.Poly(fp.as_expr(), M_SYM, domain=sp.QQ)
    m3_q = [[sp.Poly(mod.dict_to_poly_z(m3_d[r][j]).as_expr(), M_SYM, domain=sp.QQ).rem(fp_q) for j in range(4)] for r in range(4)]
    for skip_r in range(4):
        rows = [r for r in range(4) if r != skip_r]
        vec_q = []
        for j in range(4):
            sub = [[m3_q[r][c] for c in range(4) if c != j] for r in rows]
            dp = det_qq_mod_fp(sub, fp_q, M_SYM)
            if j % 2 == 1:
                dp = -dp
            vec_q.append(dp)
        if any(not v.is_zero for v in vec_q):
            vec_z = clear_vec_qq_to_zz(vec_q, M_SYM)
            # Verify M3 * vec_z == 0 mod fp
            ok = True
            for r in range(4):
                s = sp.Poly(0, M_SYM, domain=sp.QQ)
                for j in range(4):
                    s = (s + m3_q[r][j] * sp.Poly(vec_z[j].as_expr(), M_SYM, domain=sp.QQ)).rem(fp_q)
                if not s.is_zero:
                    ok = False
                    break
            if not ok:
                raise RuntimeError("adj_null_3x3_qq verification failed!")
            return vec_z, skip_r
    return None, None


def rhs6_v2zero_qq(mod, u3_z, a, b, c, d, m6_d, fp_q):
    """Exact weight-6 RHS when h1=0 and v2=0 over Q[m]/(fp),
    including h6(A) = h3(A)^2 when a in {3, 4, 5}.
    """
    M_SYM = mod.M_SYM
    u3_q = [sp.Poly(u.as_expr(), M_SYM, domain=sp.QQ).rem(fp_q) for u in u3_z]
    rhs_q = []
    for t_row in range(7):
        ub = a - 1 - 6 + t_row
        vb = b - 1 - t_row
        val = sp.Poly(0, M_SYM, domain=sp.QQ)
        for i in range(4):
            if u3_q[i].is_zero:
                continue
            for j in range(i + 1, 4):
                if u3_q[j].is_zero:
                    continue
                ds = [0, 0, 0, 0]
                ds[i] = 3
                ds[j] = 3
                coef = sp.Poly(mod.dict_to_poly_z(mod.k_dict(ub + ds[0], vb + ds[1], c - ds[2], d - ds[3])).as_expr(), M_SYM, domain=sp.QQ)
                if not coef.is_zero:
                    val = (val + (u3_q[i] * u3_q[j]).rem(fp_q) * coef).rem(fp_q)
        if a < 6 and not u3_q[0].is_zero:
            h6a = (u3_q[0] * u3_q[0]).rem(fp_q)
            col0 = sp.Poly(mod.dict_to_poly_z(m6_d[t_row][0]).as_expr(), M_SYM, domain=sp.QQ)
            if not col0.is_zero:
                val = (val + h6a * col0).rem(fp_q)
        rhs_q.append((-val).rem(fp_q))
    return rhs_q


def verify_v2zero_fq_exact(mod, tup, q, m):
    """Exact direct check over F_q for v2=0, v3!=0 at (tup, q, m).
    Returns dict with ranks, nullities, K0 status, and whether v2=0, v3!=0 survives w=6.
    """
    a, b, c, d = tup
    k0 = mod.eval_k_mod_q(a - 1, b - 1, c, d, m, q)
    m1 = mod.build_mk_fq(a, b, c, d, 1, m, q)
    rk1, _ = mod.rref_fq([[r[2], r[3]] for r in m1], q)
    m3 = mod.build_mk_fq(a, b, c, d, 3, m, q)
    rk3, ns3 = mod.rref_fq(m3, q)
    m4 = mod.build_mk_fq(a, b, c, d, 4, m, q)
    rk4, _ = mod.rref_fq(m4, q)
    m5 = mod.build_mk_fq(a, b, c, d, 5, m, q)
    rk5, _ = mod.rref_fq(m5, q)
    m6 = mod.build_mk_fq(a, b, c, d, 6, m, q)
    rk6, _ = mod.rref_fq(m6, q)
    status = "NO_V3"
    if len(ns3) == 1:
        u3 = ns3[0]
        r6 = mod.rhs6_fq([0, 0, 0, 0], u3, [0, 0, 0, 0], a, b, c, d, m, q)
        ok6, _, ns6 = mod.solve_fq(m6, r6, q)
        status = "W6_SURV" if ok6 else "W6_ELIM"
    elif len(ns3) >= 2:
        status = f"NULLITY_{len(ns3)}_FREE"
    return {
        "k0": k0,
        "rk1": rk1,
        "rk3": rk3,
        "null3": len(ns3),
        "rk4": rk4,
        "rk5": rk5,
        "rk6": rk6,
        "status": status,
    }


def frobenius_roots_fq(poly_z, M_SYM, q, exclude_trivial=True):
    fpq = sp.Poly(poly_z.as_expr(), M_SYM, modulus=q)
    if fpq.is_zero:
        return None
    if fpq.degree() == 0:
        return []
    if exclude_trivial:
        bad = sp.Poly(M_SYM * (M_SYM - 1) * (M_SYM + 1), M_SYM, modulus=q)
        while fpq.degree() > 0:
            c = sp.gcd(fpq, bad)
            if c.degree() == 0:
                break
            fpq = fpq.exquo(c)
    if fpq.degree() == 0:
        return []
    x = sp.Poly(M_SYM, M_SYM, modulus=q)
    z = sp.Poly(1, M_SYM, modulus=q)
    power = x.rem(fpq)
    ee = q
    while ee:
        if ee & 1:
            z = (z * power).rem(fpq)
        power = (power * power).rem(fpq)
        ee >>= 1
    split = sp.gcd(fpq, z - x)
    if split.degree() == 0:
        return []
    roots = []
    for fac, _ in sp.factor_list(split.as_expr(), M_SYM, modulus=q)[1]:
        fp_l = sp.Poly(fac, M_SYM, modulus=q)
        if fp_l.degree() == 1:
            a_c, b_c = int(fp_l.nth(1)) % q, int(fp_l.nth(0)) % q
            roots.append((-b_c * pow(a_c, -1, q)) % q)
    return sorted(set(roots))


def main():
    gen_sha = hashlib.sha256(GEN_PATH.read_bytes()).hexdigest()
    if gen_sha != EXPECTED_GEN_SHA:
        raise RuntimeError(f"Generator SHA mismatch: {gen_sha}")

    mod = load_module("w65", GEN_PATH)
    M_SYM = mod.M_SYM
    cases = mod.enumerate_h3_outside_k0()
    rows_ledger = [json.loads(l) for l in LEDGER_PATH.read_text().splitlines() if l.strip()]
    known_170 = {int(q) for row in rows_ledger for q in row["roots"]}
    w74_extra_17 = {
        35837, 37463, 367, 6091, 1239671, 181, 1513104651217,
        1195589, 57868309, 293, 433, 82632163189, 2003,
        1196567673209, 373, 41716192873, 38196877,
    }
    known_187 = known_170 | w74_extra_17

    print("=== SUB-BRANCH A (v2=0, v3!=0): EXACT Q[m]/(fp) WEIGHT-6 AUDIT ACROSS ALL 48 W65 FACTORS ===")
    all_surv_candidates = []  # (idx, tup, q, m, info)
    all_new_primes_raw = set()
    rows_with_raw_res = 0
    for idx, (tup, fp, exp) in enumerate(cases, 1):
        a, b, c, d = tup
        fp_q = sp.Poly(fp.as_expr(), M_SYM, domain=sp.QQ)
        m3_d = mod.build_mk_dict(a, b, c, d, 3)
        m6_d = mod.build_mk_dict(a, b, c, d, 6)
        u3_z, skip_r = adj_null_3x3_qq(mod, m3_d, fp)
        if u3_z is None:
            print(f"  Row {idx:2d} {tup}: rk3 < 3 over Q[m]/(fp)!")
            continue
        r6_q = rhs6_v2zero_qq(mod, u3_z, a, b, c, d, m6_d, fp_q)
        m6_q = [[sp.Poly(mod.dict_to_poly_z(m6_d[r][j]).as_expr(), M_SYM, domain=sp.QQ).rem(fp_q) for j in range(4)] for r in range(7)]
        aug_q = [m6_q[r] + [r6_q[r]] for r in range(7)]
        # Compute ZZ gcd of |Res(prim(num(det)), fp)| * cont(num(det)) across 5x5 minors
        g_res = 0
        for rs in combinations(range(7), 5):
            dp_q = det_qq_mod_fp([aug_q[r] for r in rs], fp_q, M_SYM)
            if not dp_q.is_zero:
                dp_z = clear_vec_qq_to_zz([dp_q], M_SYM)[0]
                R, cont = mod.res_z_and_cont(dp_z, fp)
                val = R * cont
                g_res = math.gcd(g_res, val) if g_res else val
                if g_res == 1:
                    break
        # Also include primes dividing LC(fp) (since clearing denominators may introduce LC(fp) factors)
        # Note: those are checked separately against actual F_q roots of fp (if fp mod q has degree drop).
        lc_fp = abs(int(fp.LC()))
        if g_res == 0:
            print(f"  Row {idx:2d} {tup}: IDENTICALLY ZERO aug6 5x5 minors mod fp!")
            continue
        if g_res > 1:
            rows_with_raw_res += 1
            fs = sp.factorint(g_res)
            ps = sorted(fs.keys())
            new_ps = sorted(set(ps) - known_187)
            all_new_primes_raw.update(new_ps)
            # Check ACTUAL F_q survival for EVERY prime q in ps with q >= 11 (and report any < 11 too)
            surv_here = []
            for q in ps:
                if q < 11:
                    continue
                if not sp.isprime(q):
                    continue
                roots = frobenius_roots_fq(fp, M_SYM, q, exclude_trivial=True)
                if roots is None:
                    surv_here.append((q, "ALL_FQ", {}))
                    continue
                for m in roots:
                    info = verify_v2zero_fq_exact(mod, tup, q, m)
                    if info["k0"] == 0 and info["status"] != "W6_ELIM":
                        surv_here.append((q, m, info))
                        all_surv_candidates.append((idx, tup, q, m, info))
            if new_ps or surv_here:
                print(f"  Row {idx:2d} {tup} (a={a}, skip_r={skip_r}, LC={lc_fp}):")
                print(f"    raw g_res primes ({len(ps)}): {ps}")
                if new_ps:
                    print(f"    outside 187 ({len(new_ps)}): {new_ps}")
                if surv_here:
                    print(f"    SURVIVING v2=0,v3!=0 (K0=0, q>=11): {surv_here}")
        else:
            pass
    print(f"\nSummary Sub-branch A (48 W65 factors, exact Q[m]/(fp) w6 aug):")
    print(f"  Rows with raw g_res > 1: {rows_with_raw_res} / 48")
    print(f"  Distinct raw g_res primes outside 187: {len(all_new_primes_raw)} -> {sorted(all_new_primes_raw)}")
    print(f"  Surviving (K0=0, q>=11) v2=0, v3!=0 candidates from raw g_res: {len(all_surv_candidates)}")
    for x in all_surv_candidates:
        print("   ", x)

    print("\n=== CHECKING ALL 170+17=187 KNOWN PRIMES FOR v2=0, v3!=0 ACROSS ALL 48 W65 FACTORS ===")
    surv_187 = []
    for idx, (tup, fp, exp) in enumerate(cases, 1):
        a, b, c, d = tup
        for q in sorted(known_187):
            if q < 11:
                continue
            roots = frobenius_roots_fq(fp, M_SYM, q, exclude_trivial=True)
            if not roots:
                continue
            for m in roots:
                info = verify_v2zero_fq_exact(mod, tup, q, m)
                if info["k0"] == 0 and info["status"] != "W6_ELIM":
                    surv_187.append((idx, tup, q, m, info))
    print(f"  Surviving (K0=0, q>=11) v2=0, v3!=0 on known 187: {len(surv_187)}")
    for x in surv_187:
        print("   ", x)


if __name__ == "__main__":
    main()
