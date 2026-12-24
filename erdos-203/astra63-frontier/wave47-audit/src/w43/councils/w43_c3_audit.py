#!/usr/bin/env python3
"""
Wave 43 Phase-2 Independent Cross-Domain Adversarial Council W43-C3:
From-scratch audit of W43-S8 (8x8 F_8), W43-S9 (11x11 H_11), and W43-S10 (q=23 witnesses + 10x10 F_10).
Zero imports from specialist directories, zero bare asserts, exact integers / SymPy ZZ[m].
"""
import math
import sympy as sp
from itertools import combinations

m_sym = sp.Symbol("m")


def need(cond, msg):
    if not cond:
        raise RuntimeError(f"AUDIT FAILURE: {msg}")


def K_sym(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot += sp.binomial(cp, c1) * sp.binomial(dp, s) * (m_sym ** s)
    return sp.expand(tot)


def build_Mk(alpha, beta, c, d, k):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_sym(ub + k, vb, c, d),
            K_sym(ub, vb + k, c, d),
            K_sym(ub, vb, c - k, d),
            K_sym(ub, vb, c, d - k),
        ])
    return sp.Matrix(rows)


def poly_eval_mod(expr, val, q):
    coeffs = sp.Poly(expr, m_sym, domain=sp.ZZ).all_coeffs()
    res = 0
    for c in coeffs:
        res = (res * val + int(c)) % q
    return res


def roots_mod_q(expr, q):
    if q <= 500:
        coeffs = [int(c) % q for c in sp.Poly(expr, m_sym, domain=sp.ZZ).all_coeffs()]
        out = []
        for r in range(q):
            val = 0
            for c in coeffs:
                val = (val * r + c) % q
            if val == 0:
                out.append(r)
        return out
    fm = sp.Poly(expr, m_sym, modulus=q)
    out = []
    for fac, _ in sp.factor_list(fm)[1]:
        if fac.degree() == 1:
            a, b = [int(c) % q for c in fac.all_coeffs()]
            out.append((-b * pow(a, q - 2, q)) % q)
    return sorted(out)


def rref_mod(mat, q):
    rows = [[v % q for v in r] for r in mat]
    nr, nc = len(rows), len(rows[0])
    piv_cols = []
    rk = 0
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if rows[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], q - 2, q)
        rows[rk] = [(v * inv) % q for v in rows[rk]]
        for i in range(nr):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [(rows[i][j] - f * rows[rk][j]) % q for j in range(nc)]
        piv_cols.append(col)
        rk += 1
    free_cols = [c for c in range(nc) if c not in piv_cols]
    ns = []
    for fc in free_cols:
        v = [0] * nc
        v[fc] = 1
        for r_idx, pc in enumerate(piv_cols):
            v[pc] = (-rows[r_idx][fc]) % q
        ns.append(v)
    return rk, ns


def solve_mod(mat, rhs, q):
    aug = [list(r) + [b % q] for r, b in zip(mat, rhs)]
    rk_a, _ = rref_mod(mat, q)
    rk_aug, _ = rref_mod(aug, q)
    if rk_aug > rk_a:
        return False, None, rk_a, rk_aug
    rows = [[v % q for v in r] for r in aug]
    nr, nc = len(rows), len(mat[0])
    piv_cols = []
    rk = 0
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if rows[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], q - 2, q)
        rows[rk] = [(v * inv) % q for v in rows[rk]]
        for i in range(nr):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [(rows[i][j] - f * rows[rk][j]) % q for j in range(nc + 1)]
        piv_cols.append(col)
        rk += 1
    sol = [0] * nc
    for r_idx, pc in enumerate(piv_cols):
        sol[pc] = rows[r_idx][nc]
    return True, sol, rk_a, rk_aug


def pair_rhs_mod(alpha, beta, c, d, w, p1, p2, v1, v2, mv, q):
    rhs = []
    pairs = [(a, b) for a in range(4) for b in range(4) if (a < b if p1 == p2 else a != b)]
    for row_idx in range(w + 1):
        ub = alpha - 1 - w + row_idx
        vb = beta - 1 - row_idx
        val = 0
        for a, b in pairs:
            args = [ub, vb, c, d]
            if a == 0: args[0] += p1
            elif a == 1: args[1] += p1
            elif a == 2: args[2] -= p1
            elif a == 3: args[3] -= p1
            if b == 0: args[0] += p2
            elif b == 1: args[1] += p2
            elif b == 2: args[2] -= p2
            elif b == 3: args[3] -= p2
            val = (val + v1[a] * v2[b] * poly_eval_mod(K_sym(*args), mv, q)) % q
        rhs.append((-val) % q)
    return rhs


def triple_rhs_mod(alpha, beta, c, d, w, p1, p2, p3, v1, v2, v3, mv, q):
    """Exact contribution of e_{p1}*e_{p2}*e_{p3} when p1=p2=p3 (unordered triples a<b<c)."""
    rhs = []
    triples = [(a, b, e) for a in range(4) for b in range(a + 1, 4) for e in range(b + 1, 4)]
    for row_idx in range(w + 1):
        ub = alpha - 1 - w + row_idx
        vb = beta - 1 - row_idx
        val = 0
        for a, b, e in triples:
            args = [ub, vb, c, d]
            for idx, pp in ((a, p1), (b, p2), (e, p3)):
                if idx == 0: args[0] += pp
                elif idx == 1: args[1] += pp
                elif idx == 2: args[2] -= pp
                elif idx == 3: args[3] -= pp
            val = (val + v1[a] * v2[b] * v3[e] * poly_eval_mod(K_sym(*args), mv, q)) % q
        rhs.append((-val) % q)
    return rhs


def mat_mod(M, cols, mv, q):
    return [[poly_eval_mod(M[r, c], mv, q) for c in cols] for r in range(M.rows)]


def audit_s8():
    print("=== AUDIT 1: W43-S8 (8x8 F_8(m) Infinite Theorem) ===")
    H8 = K_sym(7, 7, 7, 7)
    F8, rem8 = sp.div(H8, m_sym + 1, m_sym, domain="ZZ")
    need(rem8 == 0 and sp.expand(F8 * (m_sym + 1) - H8) == 0, "F8 does not divide H8")
    fl = sp.factor_list(F8)
    need(len(fl[1]) == 1 and fl[1][0][1] == 1, "F8 not irreducible over Q")
    print(f"  [OK] F8(m) = {F8} (irreducible over Q)")

    Ms = {k: build_Mk(8, 8, 7, 7, k) for k in range(1, 9)}
    # Check subtle closure q=29, m in {4, 22}: M_4 -> M_8 (note e_4^2 contributes with e_4*e_4 pairwise!)
    for mv in (4, 22):
        m4 = mat_mod(Ms[4], (0, 1, 2, 3), mv, 29)
        rk4, ns4 = rref_mod(m4, 29)
        need(rk4 == 3 and len(ns4) == 1, f"q=29 m={mv} M4 rank={rk4}")
        v4 = ns4[0]
        rhs8 = pair_rhs_mod(8, 8, 7, 7, 8, 4, 4, v4, v4, mv, 29)
        m8ab = mat_mod(Ms[8], (0, 1), mv, 29)
        ok, _, ra, raug = solve_mod(m8ab, rhs8, 29)
        need(not ok and ra == 2 and raug == 3, f"q=29 m={mv} M4->M8 unexpectedly consistent!")
        print(f"  [OK] q=29, m={mv}: M4 rk=3/4, v4={v4}, M8[:,Ac,Bc] rk={ra}/2, aug rk={raug} -> INCONSISTENT (CLOSED)")

    # Check subtle closure q=181, m in {55, 79}: (M_2, M_4) -> M_6 INCLUDING triple e_2^3 term!
    for mv in (55, 79):
        m2 = mat_mod(Ms[2], (0, 1, 2, 3), mv, 181)
        rk2, ns2 = rref_mod(m2, 181)
        need(rk2 == 3 and len(ns2) == 1, f"q=181 m={mv} M2 rank={rk2}")
        v2 = ns2[0]
        rhs4 = pair_rhs_mod(8, 8, 7, 7, 4, 2, 2, v2, v2, mv, 181)
        m4 = mat_mod(Ms[4], (0, 1, 2, 3), mv, 181)
        ok4, v4, ra4, _ = solve_mod(m4, rhs4, 181)
        need(ok4 and ra4 == 4, f"q=181 m={mv} M4 solve failed")
        rhs6_pair = pair_rhs_mod(8, 8, 7, 7, 6, 2, 4, v2, v4, mv, 181)
        rhs6_trip = triple_rhs_mod(8, 8, 7, 7, 6, 2, 2, 2, v2, v2, v2, mv, 181)
        rhs6_tot = [(a + b) % 181 for a, b in zip(rhs6_pair, rhs6_trip)]
        m6 = mat_mod(Ms[6], (0, 1, 2, 3), mv, 181)
        ok6, _, ra6, raug6 = solve_mod(m6, rhs6_tot, 181)
        need(not ok6 and ra6 == 4 and raug6 == 5, f"q=181 m={mv} (M2,M4)->M6 unexpectedly consistent!")
        print(f"  [OK] q=181, m={mv}: M2 rk=3/4, M4 rk=4/4 cons=True, M6 rk={ra6}/4, aug rk={raug6} (pair+triple e2^3!) -> INCONSISTENT (CLOSED)")

    # Check 0-root primes for F8
    for q in (17, 19, 198091, 922309, 15728249):
        rs = roots_mod_q(F8, q)
        need(len(rs) == 0, f"F8 unexpectedly has roots mod {q}: {rs}")
    print("  [OK] F8 has 0 roots in GF(q) for q in {17, 19, 198091, 922309, 15728249}")

    # Check M2->M4 inconsistency for q in {11, 23, 31, 1693, 14519}
    cases = [(11, 5), (11, 9), (23, 7), (23, 9), (23, 10), (23, 18), (31, 2), (31, 16), (31, 23), (31, 27), (1693, 208), (1693, 350), (14519, 7570), (14519, 12181)]
    for q, mv in cases:
        m2 = mat_mod(Ms[2], (0, 1, 2, 3), mv, q)
        rk2, ns2 = rref_mod(m2, q)
        need(rk2 == 3 and len(ns2) == 1, f"q={q} m={mv} M2 rank={rk2}")
        v2 = ns2[0]
        rhs4 = pair_rhs_mod(8, 8, 7, 7, 4, 2, 2, v2, v2, mv, q)
        m4 = mat_mod(Ms[4], (0, 1, 2, 3), mv, q)
        ok4, _, ra4, raug4 = solve_mod(m4, rhs4, q)
        need(not ok4 and raug4 == ra4 + 1, f"q={q} m={mv} M2->M4 not blocked")
    print(f"  [OK] M2->M4 blocked on all {len(cases)} remaining (q, m) roots in {{11, 23, 31, 1693, 14519}}")


def audit_s9():
    print("\n=== AUDIT 2: W43-S9 (11x11 H_11(m) = 0 Infinite Theorem) ===")
    H11 = K_sym(10, 10, 10, 10)
    leg = sp.expand((1 - m_sym) ** 10 * sp.legendre(10, (1 + m_sym) / (1 - m_sym)))
    need(sp.simplify(leg - H11) == 0, "Legendre identity failed for H11")
    fl = sp.factor_list(H11)
    need(len(fl[1]) == 1 and fl[1][0][1] == 1, "H11 not irreducible over Q")
    h1 = int(H11.subs(m_sym, 1))
    need(h1 == 184756 and sp.factorint(h1) == {2: 2, 11: 1, 13: 1, 17: 1, 19: 1}, f"H11(1) mismatch: {h1}")
    print(f"  [OK] Legendre identity exact, irreducible over Q, H11(1) = {h1} = 2^2*11*13*17*19")

    # Verify M11[1:11, Ac, Bc] exact GCD prime set is ONLY {11}
    M11 = build_Mk(11, 11, 10, 10, 11)
    H11p = sp.Poly(H11, m_sym, domain=sp.ZZ)
    g = 0
    for r1, r2 in [(1, 2), (2, 5), (3, 7), (4, 8), (1, 10), (5, 6)]:
        det_r = sp.div(sp.expand(M11[r1, 0] * M11[r2, 1] - M11[r1, 1] * M11[r2, 0]), H11p, domain=sp.ZZ)[1]
        if det_r != 0:
            g = math.gcd(g, abs(int(sp.resultant(det_r, H11p))))
    surv = set(sp.factorint(g).keys())
    for r1, r2 in combinations(range(1, 11), 2):
        if not surv:
            break
        det_r = sp.div(sp.expand(M11[r1, 0] * M11[r2, 1] - M11[r1, 1] * M11[r2, 0]), H11p, domain=sp.ZZ)[1]
        if det_r == 0:
            continue
        drop = []
        for p in surv:
            dp = sp.Poly(det_r, m_sym, modulus=p)
            if not dp.is_zero:
                hp = sp.Poly(H11, m_sym, modulus=p)
                if sp.gcd(dp, hp).degree() == 0:
                    drop.append(p)
        for p in drop:
            surv.remove(p)
    need(surv == {11}, f"M11[1:11,Ac,Bc] surviving primes mismatch: {surv}")
    print("  [OK] M11[1:11, Ac, Bc] exact GCD prime set == {11} (NO missed prime >= 13)")

    # Verify 0 roots in GF(69358033) and GF(2443936207561)
    for q in (69358033, 2443936207561):
        rs = roots_mod_q(H11, q)
        need(len(rs) == 0, f"H11 unexpectedly has roots mod {q}: {rs}")
    print("  [OK] H11 has 0 roots in GF(69358033) and GF(2443936207561)")

    # Full-rank spot checks at q in {13, 19, 29}, m != 1
    Ms11 = {k: build_Mk(11, 11, 10, 10, k) for k in (1, 3, 5, 7, 9, 11)}
    for q, mv in [(13, 2), (13, 7), (19, 6), (19, 16), (29, 16), (29, 20)]:
        rks = []
        for k, cols in [(1, (2, 3)), (3, (0, 1, 2, 3)), (5, (0, 1, 2, 3)), (7, (0, 1, 2, 3)), (9, (0, 1, 2, 3)), (11, (0, 1))]:
            mat = mat_mod(Ms11[k], cols, mv, q)
            rk, _ = rref_mod(mat, q)
            need(rk == len(cols), f"H11 q={q} m={mv} k={k} rk={rk}/{len(cols)}")
            rks.append(rk)
        print(f"  [OK] q={q}, m={mv}: FULL ranks {tuple(rks)}")


def verify_cover(label, A_c, B_c, C, D, m_val, q, expected_lines):
    sA, sB, sC, sD = set(A_c), set(B_c), set(C), set(D)
    need(len(sA) == len(A_c) and len(sB) == len(B_c) and len(sC) == len(C) and len(sD) == len(D), f"{label}: duplicate line residue")
    need(all(0 <= v < q for v in sA | sB | sC | sD), f"{label}: residue out of range")
    tot = len(sA) + len(sB) + len(sC) + len(sD)
    need(tot == expected_lines, f"{label}: total lines {tot} != {expected_lines}")
    uncov = 0
    for x in range(q):
        for y in range(q):
            if (x in sA) or (y in sB) or ((x + y) % q in sC) or ((x + m_val * y) % q in sD):
                continue
            uncov += 1
    need(uncov == 0, f"{label}: {uncov} uncovered points!")
    print(f"  [OK] {label}: sizes=({len(sA)},{len(sB)},{len(sC)},{len(sD)}), total={tot}, covered={q*q}/{q*q}")


def audit_s10():
    print("\n=== AUDIT 3: W43-S10 (q=23 N=44 Witnesses & 10x10 F_10) ===")
    # 3 explicit 44-line witnesses at q=23, m=2
    verify_cover(
        "q=23 (11,11,11,11,2)",
        [1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21],
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
        [12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22],
        [0, 2, 4, 6, 8, 10, 13, 15, 17, 19, 21],
        2, 23, 44,
    )
    verify_cover(
        "q=23 (17,9,9,9,2)",
        [1, 3, 5, 7, 9, 11, 13, 15, 17],
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17],
        [14, 15, 16, 17, 18, 19, 20, 21, 22],
        [0, 2, 4, 6, 8, 10, 12, 19, 21],
        2, 23, 44,
    )
    verify_cover(
        "q=23 (13,13,13,5,2)",
        [0, 1, 2, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21],
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13],
        [18, 19, 20, 21, 22],
        [0, 2, 4, 6, 8, 10, 12, 14, 15, 16, 17, 19, 21],
        2, 23, 44,
    )

    # 10x10 F_10 explicit 36-line witness at q=19, m=2 and m=10 (=2^-1 mod 19)
    r10 = 5
    A10, B10 = set(range(2 * r10)), set(range(2 * r10))
    C10 = [(2 * j + 1) % 19 for j in range(2 * r10 - 1)]
    D10 = [(2 * j) % 19 for j in range(-(r10 - 1), r10)]
    Ac19 = sorted(set(c % 19 for c in C10))
    Bc19 = sorted(set((-a) % 19 for a in set(range(19)) - A10))
    C19 = sorted(set(b % 19 for b in set(range(19)) - B10))
    D19 = sorted(set((-d) % 19 for d in D10))
    verify_cover("10x10 q=19 m=2", Ac19, Bc19, C19, D19, 2, 19, 36)
    # m = 10 = 2^-1 mod 19: swap x <-> y! x in Bc19, y in Ac19, x+y in C19, y+2x in D19 <=> x+10y in 10*D19
    D19_inv = sorted((10 * d) % 19 for d in D19)
    verify_cover("10x10 q=19 m=10", Bc19, Ac19, C19, D19_inv, 10, 19, 36)

    # 10x10 F_10(m) checks: q=313 M2->M4 closure & 0 roots at 3847, 68227, 6935538662183
    H10 = K_sym(9, 9, 9, 9)
    F10, rem10 = sp.div(H10, m_sym + 1, m_sym, domain="ZZ")
    need(rem10 == 0 and sp.expand(F10 * (m_sym + 1) - H10) == 0, "F10 does not divide H10")
    M2 = build_Mk(10, 10, 9, 9, 2)
    M4 = build_Mk(10, 10, 9, 9, 4)
    for mv in (111, 141):
        need(poly_eval_mod(F10, mv, 313) == 0, f"F10({mv}) != 0 mod 313")
        m2 = mat_mod(M2, (0, 1, 2, 3), mv, 313)
        rk2, ns2 = rref_mod(m2, 313)
        need(rk2 == 3 and len(ns2) == 1, f"q=313 m={mv} M2 rk={rk2}")
        rhs4 = pair_rhs_mod(10, 10, 9, 9, 4, 2, 2, ns2[0], ns2[0], mv, 313)
        m4 = mat_mod(M4, (0, 1, 2, 3), mv, 313)
        ok4, _, ra4, raug4 = solve_mod(m4, rhs4, 313)
        need(not ok4 and ra4 == 3 and raug4 == 4, f"q=313 m={mv} M2->M4 unexpectedly consistent")
        print(f"  [OK] 10x10 q=313, m={mv}: M2 rk=3/4, M4 rk={ra4}/4, aug rk={raug4} -> INCONSISTENT (CLOSED)")
    for q in (3847, 68227, 6935538662183):
        rs = roots_mod_q(F10, q)
        need(len(rs) == 0, f"F10 unexpectedly has roots mod {q}: {rs}")
    print("  [OK] 10x10 F10 has 0 roots in GF(3847), GF(68227), GF(6935538662183)")


def main():
    audit_s8()
    audit_s9()
    audit_s10()
    print("\nALL W43-C3 INDEPENDENT AUDITS PASSED (0 ERRORS, 0 BARE ASSERTS).")


if __name__ == "__main__":
    main()
