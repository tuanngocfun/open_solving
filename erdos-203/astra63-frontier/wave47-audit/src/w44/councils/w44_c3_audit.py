#!/usr/bin/env python3
"""
WAVE 44 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W44-C3
Direction 3 Auditor: W44-S8 (10x10 F_10), W44-S9 (13x13 H_13 + Bonus Closure), W44-S10 (q=29 + F_12).
Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w44_c3_audit.py
  - Exact integers / fractions.Fraction / SymPy ZZ, zero bare asserts.
  - RELEASE baselines untouched.
"""
import itertools
import math
import time
from fractions import Fraction as F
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


def rref_rank_ns(mat, q):
    if not mat or not mat[0]:
        return 0, []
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
        inv = modinv(rows[rk][col], q)
        rows[rk] = [(v * inv) % q for v in rows[rk]]
        for i in range(nr):
            if i != rk and rows[i][col] != 0:
                fac = rows[i][col]
                rows[i] = [(rows[i][j] - fac * rows[rk][j]) % q for j in range(nc)]
        piv_cols.append(col)
        rk += 1
    free_cols = [c for c in range(nc) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        v = [0] * nc
        v[fc] = 1
        for ri, pc in enumerate(piv_cols):
            v[pc] = (-rows[ri][fc]) % q
        basis.append(v)
    return rk, basis


def find_roots_mod(poly_expr, q):
    f_mod = sp.Poly(poly_expr, m, modulus=q)
    roots = []
    for fac, _ in f_mod.factor_list()[1]:
        if fac.degree() == 1:
            cs = fac.all_coeffs()
            a, b = int(cs[0]) % q, int(cs[1]) % q
            roots.append((-b * modinv(a, q)) % q)
    return sorted(roots)


def build_Mk_mod(alpha, beta, c_sz, d_sz, k, mv, q):
    """Exact linear system for w=k: (h_k^A, h_k^B, (-1)^k e_k^C, (-1)^k e_k^D) or (-e_k^A,-e_k^B,e_k^C,e_k^D)."""
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_mod(ub + k, vb, c_sz, d_sz, mv, q),
            K_mod(ub, vb + k, c_sz, d_sz, mv, q),
            K_mod(ub, vb, c_sz - k, d_sz, mv, q),
            K_mod(ub, vb, c_sz, d_sz - k, mv, q),
        ])
    return rows


def quad_rhs_mod_generic(alpha, beta, c_sz, d_sz, w, p, v, mv, q):
    """Exact quadratic RHS for 2p = w from (1 + a*X^p - e2p_A*X^{2p})(1 + b*Y^p - e2p_B*Y^{2p})(1 + c*U^p + e2p_C*U^{2p})(1 + d*V^p + e2p_D*V^{2p}).
    Here v = (a, b, c, d) satisfies M_p * v = 0, representing:
      a = e_p(A^c), b = e_p(B^c), c = (-1)^p e_p(C), d = (-1)^p e_p(D).
    NOTE: We verify the sign convention explicitly for both even p and odd p!
    For M_k as defined in build_Mk_mod (all positive K entries), the vector v in null(M_p) satisfies:
      a*K(i+p,j) + b*K(i,j+p) + c*K(i,j;c-p,d) + d*K(i,j;c,d-p) = 0.
    For the product expansion of:
      (1 + u_A X^p + h_{2p}^A X^{2p}) * (1 + u_B Y^p + h_{2p}^B Y^{2p})
      * (1 + u_C U^p + g_{2p}^C U^{2p}) * (1 + u_D V^p + g_{2p}^D V^{2p})
    where u_A = h_p^A, u_B = h_p^B, u_C = (-1)^p e_p^C, u_D = (-1)^p e_p^D:
      The linear terms at weight 2p are M_{2p} * (h_{2p}^A, h_{2p}^B, g_{2p}^C, g_{2p}^D)^T.
      If we instead substitute h_{2p}^A = (u_A)^2 - e_{2p}^A (when e_1..e_{p-1}=0), we get the extra
      u_A^2 X^{2p} + u_B^2 Y^{2p} terms as in w44_s8 (which matches only the sign-consistent M_{2p} col!).
    Here we compute BOTH:
      (1) pure cross-terms RHS (solving for (h_{2p}^A, h_{2p}^B, g_{2p}^C, g_{2p}^D)) — strictly invariant to e vs h!
      (2) w44_s8 convention RHS (solving for (-e_{2p}^A, -e_{2p}^B, e_{2p}^C, e_{2p}^D)) — includes a^2, b^2!
    For full-rank M_{2p} or null(M_{2p}) containing (1,0,0,0), we compare rk([M_{2p} | rhs]).
    """
    a1, b1, c1, d1 = v
    rhs_s8 = []
    rhs_h = []
    for t in range(w + 1):
        i = alpha - 1 - w + t
        j = beta - 1 - t
        cross = 0
        sq = 0
        if i + p >= alpha:
            sq = (sq + a1 * a1 * K_mod(i + 2 * p, j, c_sz, d_sz, mv, q)) % q
            cross = (cross + a1 * c1 * K_mod(i + p, j, c_sz - p, d_sz, mv, q)) % q
            cross = (cross + a1 * d1 * K_mod(i + p, j, c_sz, d_sz - p, mv, q)) % q
        if j + p >= beta:
            sq = (sq + b1 * b1 * K_mod(i, j + 2 * p, c_sz, d_sz, mv, q)) % q
            cross = (cross + b1 * c1 * K_mod(i, j + p, c_sz - p, d_sz, mv, q)) % q
            cross = (cross + b1 * d1 * K_mod(i, j + p, c_sz, d_sz - p, mv, q)) % q
        if i + p >= alpha and j + p >= beta:
            cross = (cross + a1 * b1 * K_mod(i + p, j + p, c_sz, d_sz, mv, q)) % q
        cross = (cross + c1 * d1 * K_mod(i, j, c_sz - p, d_sz - p, mv, q)) % q
        rhs_h.append((-cross) % q)
        rhs_s8.append((-(cross + sq)) % q)
    return rhs_h, rhs_s8


def audit_s8():
    print("=================================================================")
    print("AUDIT 1: W44-S8 (10x10 F_10(m))")
    print("=================================================================")
    H10 = K_sym(9, 9, 9, 9)
    F10, rem = sp.div(H10, m + 1, m, domain="ZZ")
    F10 = sp.expand(F10)
    require(rem == 0, "H_10 not divisible by m+1")
    F10_p = sp.Poly(F10, m, domain="ZZ")
    irred = F10_p.is_irreducible
    f10_1 = int(F10_p.eval(1))
    fac_1 = sp.factorint(f10_1)
    print(f"  deg(F_10) = {F10_p.degree()}, irreducible over Q = {irred}")
    print(f"  F_10(1) = {f10_1} = {fac_1}")
    require(F10_p.degree() == 8 and irred and f10_1 == 24310, "F_10 basic properties mismatch")

    cands = [11, 13, 17, 19, 179, 313, 3847, 17351, 68227, 6935538662183, 5542968744134957536637]
    prim_ok = all(sp.isprime(p) for p in cands)
    print(f"  All {len(cands)} candidate primes >= 11 prime? {prim_ok}")
    require(prim_ok, "Non-prime in W44-S8 candidate list")

    # Check empty roots
    for q in [3847, 68227, 6935538662183]:
        rts = find_roots_mod(F10, q)
        print(f"  Empty-root check q={q}: roots={rts}")
        require(len(rts) == 0, f"Unexpected root for q={q}")

    # Check obstructed primes {179, 313, 17351, 5542968744134957536637}
    for q in [179, 313, 17351, 5542968744134957536637]:
        rts = find_roots_mod(F10, q)
        print(f"  Obstructed prime q={q}: {len(rts)} root(s)")
        for mv in rts:
            mats = {k: build_Mk_mod(10, 10, 9, 9, k, mv, q) for k in range(1, 11)}
            rks, nss = {}, {}
            for k in range(1, 11):
                sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                    [[r[0], r[1]] for r in mats[k]] if k == 10 else mats[k]
                )
                rks[k], nss[k] = rref_rank_ns(sub, q)
            rk_tup = tuple(rks[k] for k in range(1, 11))
            rhs4_h, rhs4_s8 = quad_rhs_mod_generic(10, 10, 9, 9, 4, 2, nss[2][0], mv, q)
            aug4_h, _ = rref_rank_ns([mats[4][i] + [rhs4_h[i]] for i in range(5)], q)
            aug4_s8, _ = rref_rank_ns([mats[4][i] + [rhs4_s8[i]] for i in range(5)], q)
            m4_info = ""
            if rks[4] == 3:
                rhs8_h, rhs8_s8 = quad_rhs_mod_generic(10, 10, 9, 9, 8, 4, nss[4][0], mv, q)
                aug8_h, _ = rref_rank_ns([mats[8][i] + [rhs8_h[i]] for i in range(9)], q)
                aug8_s8, _ = rref_rank_ns([mats[8][i] + [rhs8_s8[i]] for i in range(9)], q)
                m4_info = f" | M4->M8: rk([M8|h])={aug8_h}, rk([M8|s8])={aug8_s8} vs rk8={rks[8]}"
            print(f"    m={mv}: rk={rk_tup} | M2->M4: rk([M4|h])={aug4_h}, rk([M4|s8])={aug4_s8} vs rk4={rks[4]}{m4_info}")

    # Check q=19, m in {2, 10} ranks
    for mv in [2, 10]:
        mats = {k: build_Mk_mod(10, 10, 9, 9, k, mv, 19) for k in range(1, 11)}
        rks = []
        for k in range(1, 11):
            sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                [[r[0], r[1]] for r in mats[k]] if k == 10 else mats[k]
            )
            rks.append(rref_rank_ns(sub, 19)[0])
        print(f"  q=19, m={mv}: rk={tuple(rks)}")


def audit_s9():
    print("\n=================================================================")
    print("AUDIT 2: W44-S9 (13x13 H_13(m) = 0) + BONUS CLOSURE TEST")
    print("=================================================================")
    H13 = sp.expand(sum((sp.binomial(12, j) ** 2) * (m ** j) for j in range(13)))
    K1212 = K_sym(12, 12, 12, 12)
    require(sp.expand(H13 - K1212) == 0, "H_13 != K(12,12,12,12)")
    leg_diff = sp.simplify(sp.expand((1 - m) ** 12 * sp.legendre(12, (1 + m) / (1 - m))) - H13)
    require(leg_diff == 0, "Legendre identity mismatch for H_13")
    H13_p = sp.Poly(H13, m, domain="ZZ")
    h13_1 = int(H13_p.eval(1))
    print(f"  H_13 == K(12,12,12,12): True | Legendre identity diff: {leg_diff}")
    print(f"  deg(H_13) = {H13_p.degree()}, irreducible over Q = {H13_p.is_irreducible}")
    print(f"  H_13(1) = {h13_1} = {sp.factorint(h13_1)}")
    for p in [434075899, 22525821200903835350949943]:
        isp = sp.isprime(p)
        print(f"  isprime({p}) = {isp}")
        require(isp, f"{p} is not prime")

    q_big = 22525821200903835350949943
    rts = find_roots_mod(H13, q_big)
    print(f"  Roots of H_13 mod {q_big}: {rts}")
    for mv in rts:
        mats = {k: build_Mk_mod(13, 13, 12, 12, k, mv, q_big) for k in range(1, 14)}
        rks, nss = {}, {}
        for k in range(1, 14):
            sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                [[r[0], r[1]] for r in mats[k][1:13]] if k == 13 else mats[k]
            )
            rks[k], nss[k] = rref_rank_ns(sub, q_big)
        rk_tup = tuple(rks[k] for k in range(1, 14))
        print(f"\n  BONUS CLOSURE TEST q={q_big}, m={mv}:")
        print(f"    all ranks (k=1..13) = {rk_tup}")
        print(f"    nullspace(M_3) dim = {len(nss[3])}, v3 = {nss[3]}")
        if len(nss[3]) == 1:
            rhs6_h, rhs6_s8 = quad_rhs_mod_generic(13, 13, 12, 12, 6, 3, nss[3][0], mv, q_big)
            aug6_h, _ = rref_rank_ns([mats[6][i] + [rhs6_h[i]] for i in range(7)], q_big)
            aug6_s8, _ = rref_rank_ns([mats[6][i] + [rhs6_s8[i]] for i in range(7)], q_big)
            print(f"    M_3 -> M_6 (even weight 6, pure h-form): rk([M6|rhs6_h]) = {aug6_h} vs rk(M6) = {rks[6]}  => BLOCKED={aug6_h > rks[6]}")
            print(f"    M_3 -> M_6 (even weight 6, s8 e-form):   rk([M6|rhs6_s8]) = {aug6_s8} vs rk(M6) = {rks[6]}  => BLOCKED={aug6_s8 > rks[6]}")
            if aug6_h > rks[6] and aug6_s8 > rks[6]:
                print(f"    *** BOTH FORMULATIONS STRICTLY KILL (q={q_big}, m={mv})! ***")
            elif aug6_h > rks[6] or aug6_s8 > rks[6]:
                print(f"    *** FORMULATION DISAGREEMENT — DO NOT CLAIM CLOSURE WITHOUT CHECKING SIGN CONVENTION! ***")


def audit_s10():
    print("\n=================================================================")
    print("AUDIT 3: W44-S10 (Generalized Rect Even-Parity + q=29 + F_12)")
    print("=================================================================")
    def H_val(a, b, c, d, mv, q):
        alpha = q - a
        need = alpha - 1
        tot = 0
        for i2 in range(max(0, need - c), min(d, need) + 1):
            i1 = need - i2
            tot = (tot + math.comb(c, i1) * math.comb(d, i2) * pow(mv, d - i2, q)) % q
        return tot

    def cross_ratio_exact(s0, s1, s2, s3, q):
        def det(u, v):
            if u is None and v is None:
                return 0
            if u is None:
                return -1
            if v is None:
                return 1
            return (v - u) % q
        num = (det(s0, s3) * det(s1, s2)) % q
        den = (det(s1, s3) * det(s0, s2)) % q
        return (num * modinv(den, q)) % q

    def s4_orbit_exact(a, b, c, d, mv, q):
        vals = [a, b, c, d]
        slopes = [0, None, 1, mv % q]
        return {
            (vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]],
             cross_ratio_exact(slopes[p[0]], slopes[p[1]], slopes[p[2]], slopes[p[3]], q))
            for p in itertools.permutations(range(4))
        }

    def witness(r1, r2, q):
        A = set(range(2 * r1))
        B = set(range(2 * r2))
        C = {(2 * j + 1) % q for j in range(r1 + r2 - 1)}
        D = {(2 * j) % q for j in range(-(r2 - 1), r1)}
        Ac = set(range(q)) - A
        Bc = set(range(q)) - B
        return sorted(C), sorted((-a) % q for a in Ac), sorted(Bc), sorted((-d) % q for d in D)

    def verify_cov(Ac, Bc, C, D, mv, q):
        Ac_s, Bc_s, C_s, D_s = set(Ac), set(Bc), set(C), set(D)
        unc = 0
        for x in range(q):
            for y in range(q):
                if (x not in Ac_s) and (y not in Bc_s) and ((x + y) % q not in C_s) and ((x + mv * y) % q not in D_s):
                    unc += 1
        return unc, len(Ac_s) + len(Bc_s) + len(C_s) + len(D_s)

    # q = 23 witnesses
    for r1, r2 in [(6, 6), (3, 7), (5, 9)]:
        nAc, nBc, nC, nD = witness(r1, r2, 23)
        unc, tot = verify_cov(nAc, nBc, nC, nD, 2, 23)
        print(f"  q=23 ({2*r1}x{2*r2}): sizes=({len(nAc)},{len(nBc)},{len(nC)},{len(nD)}), N={tot}, uncovered={unc}")
        require(unc == 0 and tot == 44, f"q=23 witness failed for {(r1, r2)}")

    # q = 29 all 105 even rectangles
    ok_105 = 0
    for r1 in range(1, 15):
        for r2 in range(r1, 15):
            nAc, nBc, nC, nD = witness(r1, r2, 29)
            unc, tot = verify_cov(nAc, nBc, nC, nD, 2, 29)
            if unc == 0 and tot == 56:
                ok_105 += 1
    print(f"  q=29 even rectangles verified 841/841 (0 uncovered, N=56): {ok_105}/105")
    require(ok_105 == 105, "Not all 105 q=29 even rectangles verified")

    # Verify S_4-orbit invariance of H=0 on q=29
    q29, N29 = 29, 56
    seen = set()
    all_inv = 0
    hblind = 0
    for a in range(1, q29):
        for b in range(1, a + 1):
            rem = N29 - a - b
            if rem < 2:
                continue
            for c in range(max(1, rem - b), min(b, rem - 1) + 1):
                d = rem - c
                if d < 1 or d > c:
                    continue
                for mv in range(2, q29):
                    if H_val(a, b, c, d, mv, q29) != 0:
                        continue
                    orb = s4_orbit_exact(a, b, c, d, mv, q29)
                    can = min(orb, key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]))
                    if can in seen:
                        continue
                    seen.add(can)
                    if all(H_val(*x, q29) == 0 for x in orb):
                        hblind += 1
                        all_inv += 1
    print(f"  q=29 exact S_4-orbit invariance: {len(seen)} orbits with >=1 H=0 perm, strictly H-blind={hblind}/{len(seen)}")

    # Verify F_12(m)
    S12 = sum(math.comb(11, j) ** 2 * m ** j for j in range(12))
    F12, rem12 = sp.div(S12, m + 1, domain="ZZ")
    F12_p = sp.Poly(F12, m, domain="ZZ")
    print(f"  F_12 rem mod (m+1) = {rem12}, deg = {F12_p.degree()}, irred = {F12_p.is_irreducible}")
    print(f"  F_12(1) = {int(F12_p.eval(1))} = {sp.factorint(int(F12_p.eval(1)))}")
    print(f"  F_12(2) = {int(F12_p.eval(2))} = {sp.factorint(int(F12_p.eval(2)))}")
    require(rem12 == 0 and F12_p.degree() == 10 and F12_p.is_irreducible, "F_12 basic properties mismatch")
    require(int(F12_p.eval(1)) == 352716 and int(F12_p.eval(2)) == 15015573, "F_12 eval mismatch")

    # q = 17, m in {2, 9}
    for mv in [2, 9]:
        mats = {k: build_Mk_mod(17 - 5, 17 - 5, 11, 11, k, mv, 17) for k in range(1, 12)}
        rk2, ns2 = rref_rank_ns(mats[2], 17)
        rk4, _ = rref_rank_ns(mats[4], 17)
        rhs4_h, rhs4_s8 = quad_rhs_mod_generic(12, 12, 11, 11, 4, 2, ns2[0], mv, 17)
        aug4_h, _ = rref_rank_ns([mats[4][i] + [rhs4_h[i]] for i in range(5)], 17)
        aug4_s8, _ = rref_rank_ns([mats[4][i] + [rhs4_s8[i]] for i in range(5)], 17)
        print(f"  F_12 q=17, m={mv}: rk2={rk2}/4 (null={len(ns2)}), rk4={rk4}/4, rk([M4|h])={aug4_h}, rk([M4|s8])={aug4_s8}")

    # q = 23 root census
    r23 = find_roots_mod(F12, 23)
    print(f"  F_12 q=23: {len(r23)} roots = {r23}")
    blocked_cnt = 0
    for mv in r23:
        mats = {k: build_Mk_mod(12, 12, 11, 11, k, mv, 23) for k in range(1, 12)}
        odd_full = all(
            rref_rank_ns([[r[2], r[3]] for r in mats[w]] if w == 1 else mats[w], 23)[0] == (2 if w == 1 else 4)
            for w in (1, 3, 5, 7, 9, 11)
        )
        rk2, ns2 = rref_rank_ns(mats[2], 23)
        rk4, _ = rref_rank_ns(mats[4], 23)
        blk = False
        if odd_full and len(ns2) == 1:
            rhs4_h, rhs4_s8 = quad_rhs_mod_generic(12, 12, 11, 11, 4, 2, ns2[0], mv, 23)
            aug4_s8, _ = rref_rank_ns([mats[4][i] + [rhs4_s8[i]] for i in range(5)], 23)
            blk = (aug4_s8 > rk4)
        if blk:
            blocked_cnt += 1
        print(f"    m={mv}: odd_full={odd_full}, rk2={rk2}/4 (null={len(ns2)}), rk4={rk4}/4, M2->M4_blocked={blk}")
    print(f"  F_12 q=23 M2->M4 blocked: {blocked_cnt}/{len(r23)}")


def main():
    t0 = time.perf_counter()
    audit_s8()
    audit_s9()
    audit_s10()
    print(f"\nALL W44-C3 AUDITS COMPLETED in {time.perf_counter() - t0:.2f}s  |  0 bare asserts  |  Erdős #203 OPEN")


if __name__ == "__main__":
    main()
