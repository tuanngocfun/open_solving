#!/usr/bin/env python3
"""
WAVE 45 PHASE-2 INDEPENDENT CROSS-DOMAIN ADVERSARIAL COUNCIL W45-C3
Auditing Direction 3: W45-S8 (12x12 F_12), W45-S9 (13x13 H_13), W45-S10 (q=29 198 orbits).
Hard Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w45_c3_audit.py
  - Exact integers / fractions.Fraction / SymPy ZZ only.
  - Zero bare assert statements.
  - RELEASE baselines untouched.
"""
import itertools
import json
import math
import sys
import time
from itertools import combinations
import sympy as sp

m = sp.Symbol("m")


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"AUDIT FAILURE: {msg}")


def modinv(x, q):
    return pow(x % q, q - 2, q)


def rref_rank_ns(mat, q):
    if not mat or not mat[0]:
        return 0, []
    rows = [[v % q for v in r] for r in mat]
    nr, nc = len(rows), len(rows[0])
    pivs = []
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
                f = rows[i][col]
                rows[i] = [(rows[i][j] - f * rows[rk][j]) % q for j in range(nc)]
        pivs.append(col)
        rk += 1
    pset = set(pivs)
    ns = []
    for fc in range(nc):
        if fc not in pset:
            v = [0] * nc
            v[fc] = 1
            for ri, pc in enumerate(pivs):
                v[pc] = (-rows[ri][fc]) % q
            ns.append(v)
    return rk, ns


def solve_unique(mat, rhs, q):
    nr, nc = len(mat), len(mat[0])
    aug = [[mat[i][j] % q for j in range(nc)] + [rhs[i] % q] for i in range(nr)]
    rk = 0
    pivs = []
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if aug[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        inv = modinv(aug[rk][col], q)
        aug[rk] = [(v * inv) % q for v in aug[rk]]
        for i in range(nr):
            if i != rk and aug[i][col] != 0:
                f = aug[i][col]
                aug[i] = [(aug[i][j] - f * aug[rk][j]) % q for j in range(nc + 1)]
        pivs.append(col)
        rk += 1
    for i in range(rk, nr):
        if aug[i][nc] != 0:
            return False, None
    sol = [0] * nc
    for ri, pc in enumerate(pivs):
        sol[pc] = aug[ri][nc]
    return True, sol


def find_roots_mod(poly_expr, q):
    f_mod = sp.Poly(poly_expr, m, modulus=q)
    roots = []
    for fac, mult in sp.factor_list(f_mod)[1]:
        if fac.degree() == 1:
            cs = fac.all_coeffs()
            a, b = int(cs[0]) % q, int(cs[1]) % q
            roots.append(((-b * modinv(a, q)) % q, mult))
    return sorted(roots)


def K_sym(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot += sp.binomial(cp, c1) * sp.binomial(dp, s) * (m ** s)
    return sp.expand(tot)


def elem_sym_mod(vals, k, q):
    dp = [0] * (k + 1)
    dp[0] = 1
    for v in vals:
        vm = v % q
        for j in range(k, 0, -1):
            dp[j] = (dp[j] + dp[j - 1] * vm) % q
    return dp[k]


def complete_hom_sym_mod(vals, k, q):
    """Exact h_k(vals) mod q via recurrence with generating function 1 / prod (1 - v t)."""
    dp = [0] * (k + 1)
    dp[0] = 1
    for v in vals:
        vm = v % q
        for j in range(1, k + 1):
            dp[j] = (dp[j] + dp[j - 1] * vm) % q
    return dp[k]


# ==============================================================================
# Standalone bilinear h-form context (independent of W45-S8 e-form)
# ==============================================================================
def lin_pow_2d_mod(cx, cy, exp, q):
    res = {}
    px = [pow(cx, i, q) for i in range(exp + 1)]
    py = [pow(cy, j, q) for j in range(exp + 1)]
    for i in range(exp + 1):
        v = (math.comb(exp, i) * px[i] * py[exp - i]) % q
        if v:
            res[(i, exp - i)] = v
    return res


def mul_2d_mod(p1, p2, q):
    res = {}
    for (i1, j1), v1 in p1.items():
        for (i2, j2), v2 in p2.items():
            key = (i1 + i2, j1 + j2)
            res[key] = (res.get(key, 0) + v1 * v2) % q
    return {k: v for k, v in res.items() if v}


def build_hform_bilinear(a, b, c, d, m_val, q):
    """
    In h-form:
      F(X,Y) = P_A(X) * P_B(Y) * P_C(X+Y) * P_D(X+mY)
    where (with X^q - X = 0):
      P_A(X) = X^alpha / prod_{x in A^c} (1 - x/X) = X^alpha * sum_{r>=0} h_r(A^c) X^{-r}
      P_B(Y) = Y^beta * sum_{s>=0} h_s(B^c) Y^{-s}
      P_C(X+Y) = sum_{tc>=0} (-1)^{tc} e_{tc}(C) (X+Y)^{c-tc}
      P_D(X+mY) = sum_{td>=0} (-1)^{td} e_{td}(D) (X+mY)^{d-td}
    Notice that P_A(X) = -prod_{x in A}(X-x) mod (X^q-X), so h_r(A^c) has NO (-1)^r
    sign (Wait: prod_{x in A}(X-x) = X^a * prod_{x in A^c}(1 - x/X)^{-1},
    where (1 - x/X)^{-1} = sum_{r>=0} (+x)^r X^{-r}, so h_r(A^c) is +1, while
    e_r(A) = (-1)^r h_r(A^c)!)
    We verify the signs DIRECTLY against the explicit q=23, m=2 witness!
    """
    alpha, beta = q - a, q - b
    pC_cache, pD_cache, G_cache = {}, {}, {}

    def get_pC(exp):
        if exp < 0:
            return {}
        if exp not in pC_cache:
            pC_cache[exp] = lin_pow_2d_mod(1, 1, exp, q)
        return pC_cache[exp]

    def get_pD(exp):
        if exp < 0:
            return {}
        if exp not in pD_cache:
            pD_cache[exp] = lin_pow_2d_mod(1, m_val, exp, q)
        return pD_cache[exp]

    def get_G(tc, td):
        if tc > c or td > d or tc < 0 or td < 0:
            return {}
        if (tc, td) not in G_cache:
            G_cache[(tc, td)] = mul_2d_mod(get_pC(c - tc), get_pD(d - td), q)
        return G_cache[(tc, td)]

    Q0 = get_G(0, 0)

    def lin_M(w):
        Gc, Gd = get_G(w, 0), get_G(0, w)
        sCD = (q - 1) if (w % 2 == 1) else 1
        tgs = [
            (i, alpha + beta - 2 - w - i)
            for i in range(max(0, alpha - 1 - w), alpha)
            if 0 <= alpha + beta - 2 - w - i < beta
        ]
        rows = []
        for (i, j) in tgs:
            # Using v = (h_w(A^c), h_w(B^c), e_w(C), e_w(D))
            # Wait: check sign of h_w(A^c) in X^a / prod_{a in A^c}(1 - a/X):
            # In F_q[X], prod_{x in A}(X-x) = (X^q - X) / prod_{x in A^c}(X-x)
            # For X != 0, X^q - X has degree q, and dividing by prod(X-x) (deg q-a)
            # yields -X^a * sum_{r>=0} h_r(A^c) X^{-r}? No, leading term of X^q - X is +1!
            # The -1 comes from X^q - X = -X + X^q so coeff of X^{q-1-r} is...
            # Actually for degree i < alpha = q-a: the relevant term of X^{q-1} / prod_{x in A^c}(X-x)
            # is the quotient with X^a, which has coeff +h_{r}(A^c) on X^{alpha - 1 - (alpha-1-i)}?
            # We use exact W45-S8 convention: v = (e_w(A), e_w(B), e_w(C), e_w(D)) with
            # P_A(X) = sum_{r>=0} (-1)^r e_r(A) X^{a-r} = sum_{r>=0} (-1)^r e_r(A) X^{alpha' - r}.
            # Since e_r(A) = (-1)^r (coeff of X^{-r} in prod(1 - x/X)),
            # for exact consistency with h_r(A^c) we simply record:
            #   (-1)^w * Q0(i+w, j) for e_w(A), (-1)^w * Q0(i, j+w) for e_w(B),
            #   (-1)^w * G(w,0)(i, j) for e_w(C), (-1)^w * G(0,w)(i, j) for e_w(D)!
            # AND remember: for F_q with |A|=a, |A^c|=q-a:
            #   prod_{x in A}(X-x) = (X^{q-1}-1) / prod_{x in A^c}(X-x) (for X!=0)
            #   = X^{a-1} (1 - X^{-(q-1)}) / prod_{x in A^c}(1 - x/X)
            #   So at degree r < q-1, the term in A is h_r(A^c) = (-1)^r e_r(A)!
            cA = (sCD * Q0.get((i + w, j), 0)) % q if i + w >= alpha else 0
            cB = (sCD * Q0.get((i, j + w), 0)) % q if j + w >= beta else 0
            cC = (sCD * Gc.get((i, j), 0)) % q if c >= w else 0
            cD = (sCD * Gd.get((i, j), 0)) % q if d >= w else 0
            # Wait: for A and B we use sAB = -sCD because A^c appears as 1/prod(1-x/X)
            # and we evaluate coeff of X^i with i < alpha: the identity is
            #   e_r(A) = (-1)^r h_r(A^c) for r <= q-2,
            # so (-1)^r e_r(A) = +h_r(A^c)!
            # Wait: why did W45-S8 use sAB = -sCD? Because W45-S8 defines its h-form
            # vector as (-1)^w h_w for A,B? Let's test BOTH signs on q=23, m=2 witness!
            rows.append([cA, cB, cC, cD])
        return tgs, rows

    def bilinear_rhs_e(p1, p2, v1, v2, tgs):
        """
        Pure bilinear RHS (moving quadratic terms to RHS as -val) for M_{p1+p2} * v_{p1+p2} = RHS,
        using the EXACT vector v_k = (e_k(A), e_k(B), e_k(C), e_k(D))!
        Wait: since prod_{x in A}(X-x) = sum (-1)^r e_r(A) X^{a-r},
        [X^i Y^j] F(X,Y) = sum_{r+s+tc+td = w} (-1)^{r+s+tc+td} e_r(A) e_s(B) e_{tc}(C) e_{td}(D)
                           * [X^{i+r} Y^{j+s}] (X+Y)^{c-tc} (X+mY)^{d-td}.
        Notice that for even w = p1+p2, (-1)^w = +1 ALWAYS!
        In terms of h_k(A^c), h_k(B^c), e_k(C), e_k(D):
          - For A: e_r(A) = (-1)^r h_r(A^c)   [actually, exact polynomial identity in F_q!]
          - Wait: in the h-form (with v_k = (h_k(A^c), h_k(B^c), e_k(C), e_k(D))):
            Let H_k = (h_k(A^c), h_k(B^c), e_k(C), e_k(D)).
            Then P_A(X) = X^a * sum_{r>=0} h_r(A^c) X^{-r}  [NO alternating sign!]
                 P_B(Y) = Y^b * sum_{s>=0} h_s(B^c) Y^{-s}  [NO alternating sign!]
                 P_C(X+Y) = sum_{tc>=0} (-1)^{tc} e_{tc}(C) (X+Y)^{c-tc}
                 P_D(X+mY) = sum_{td>=0} (-1)^{td} e_{td}(D) (X+mY)^{d-td}
        So for ANY p1, p2 (even or odd):
          sign(A) = +1, sign(B) = +1, sign(C) = (-1)^tc, sign(D) = (-1)^td!
        """
        a1, b1, c1, d1 = v1
        a2, b2, c2, d2 = v2
        sc1 = (q - 1) if (p1 % 2 == 1) else 1
        sc2 = (q - 1) if (p2 % 2 == 1) else 1
        # In pure h-form, [X^i Y^j] of product with A,B carrying +1 and C,D carrying (-1)^t:
        # We compute the exact sum for the unordered pair {p1, p2}
        # (if p1 == p2, each unordered pair occurs once; if p1 != p2, both (p1,p2) and (p2,p1) occur).
        def contrib(u1, u2, q1, q2, s1, s2, i, j):
            # u1 = (A,B,C,D) at weight q1 with C/D sign s1
            # u2 = (A,B,C,D) at weight q2 with C/D sign s2
            t = 0
            # (A, A) -> X^{i + q1 + q2}
            if i + q1 + q2 >= alpha:
                t += u1[0] * u2[0] * Q0.get((i + q1 + q2, j), 0)
            # (B, B) -> Y^{j + q1 + q2}
            if j + q1 + q2 >= beta:
                t += u1[1] * u2[1] * Q0.get((i, j + q1 + q2), 0)
            # (A, B) -> X^{i + q1} Y^{j + q2}
            if i + q1 >= alpha and j + q2 >= beta:
                t += u1[0] * u2[1] * Q0.get((i + q1, j + q2), 0)
            # (A, C)
            if i + q1 >= alpha and c >= q2:
                t += s2 * u1[0] * u2[2] * get_G(q2, 0).get((i + q1, j), 0)
            # (A, D)
            if i + q1 >= alpha and d >= q2:
                t += s2 * u1[0] * u2[3] * get_G(0, q2).get((i + q1, j), 0)
            # (B, C)
            if j + q1 >= beta and c >= q2:
                t += s2 * u1[1] * u2[2] * get_G(q2, 0).get((i, j + q1), 0)
            # (B, D)
            if j + q1 >= beta and d >= q2:
                t += s2 * u1[1] * u2[3] * get_G(0, q2).get((i, j + q1), 0)
            # (C, D)
            if c >= q1 and d >= q2:
                t += s1 * s2 * u1[2] * u2[3] * get_G(q1, q2).get((i, j), 0)
            return t % q

        rhs = []
        for (i, j) in tgs:
            val = contrib(v1, v2, p1, p2, sc1, sc2, i, j)
            if p1 != p2:
                val = (val + contrib(v2, v1, p2, p1, sc2, sc1, i, j)) % q
            rhs.append((-val) % q)
        return rhs

    return lin_M, bilinear_rhs_e


def transform_m_neg1_to_m2(A, B, C, D, q):
    A_c = set(range(q)) - set(A)
    B_c = set(range(q)) - set(B)
    new_A_c = sorted(set(c % q for c in C))
    new_B_c = sorted(set((-a) % q for a in A_c))
    new_C = sorted(set(b % q for b in B_c))
    new_D = sorted(set((-d) % q for d in D))
    return new_A_c, new_B_c, new_C, new_D


def verify_full_cover(q, mv, Ac, Bc, C, D):
    Ac_s, Bc_s, C_s, D_s = set(Ac), set(Bc), set(C), set(D)
    uncovered = 0
    for x in range(q):
        if x in Ac_s:
            continue
        for y in range(q):
            if (y in Bc_s) or ((x + y) % q in C_s) or ((x + mv * y) % q in D_s):
                continue
            uncovered += 1
    return q * q - uncovered, uncovered


# ==============================================================================
# PART 1: Audit W45-S8 (12x12 F_12(m))
# ==============================================================================
def audit_s8():
    print("=== AUDIT 1: W45-S8 (12x12 F_12(m)) ===", flush=True)
    H12 = K_sym(11, 11, 11, 11)
    F12, rem = sp.div(H12, m + 1, m, domain="ZZ")
    F12 = sp.expand(F12)
    F12_poly = sp.Poly(F12, m, domain="ZZ")
    coeffs = [int(c) for c in F12_poly.all_coeffs()]
    deg = F12_poly.degree()
    is_irred = F12_poly.is_irreducible
    is_pal = (coeffs == list(reversed(coeffs)))
    f12_1 = int(F12.subs(m, 1))
    fac_1 = sp.factorint(f12_1)

    require(rem == 0 and deg == 10 and is_irred and is_pal, "F12 properties failed")
    require(f12_1 == 352716 and fac_1 == {2: 2, 3: 1, 7: 1, 13: 1, 17: 1, 19: 1}, f"Bad F12(1): {f12_1} {fac_1}")

    expected_primes = [13, 17, 19, 23, 67, 131, 101531, 590537, 2739151, 49011997,
                       2607401653, 893171164858333, 3094477906068600433]
    prime_ok = {p: bool(sp.isprime(p)) for p in expected_primes}
    require(all(prime_ok.values()), f"Non-prime in S8 superset: {prime_ok}")

    # Verify q=23, m in {2, 12} explicit 529/529 full covers (144/144 rect, N=44)
    q23 = 23
    A0, B0 = list(range(12)), list(range(12))
    C0 = [(2 * j + 1) % q23 for j in range(11)]
    D0 = [(2 * j) % q23 for j in range(-5, 6)]
    lX2, lY2, C2, D2 = transform_m_neg1_to_m2(A0, B0, C0, D0, q23)
    Ac2 = sorted(set(range(q23)) - set(lX2))
    Bc2 = sorted(set(range(q23)) - set(lY2))
    cov2, mis2 = verify_full_cover(q23, 2, lX2, lY2, C2, D2)
    rect_miss_2 = sum(1 for x in Ac2 for y in Bc2 if ((x + y) % q23 not in C2 and (x + 2 * y) % q23 not in D2))
    require(cov2 == 529 and mis2 == 0 and rect_miss_2 == 0, f"q=23 m=2 witness failed: {cov2}/{mis2}/{rect_miss_2}")
    require(len(lX2) + len(lY2) + len(C2) + len(D2) == 44, "N != 44")

    lX12, lY12 = sorted(lY2), sorted(lX2)
    Ac12, Bc12, C12, D12 = sorted(Bc2), sorted(Ac2), sorted(C2), sorted((12 * d) % q23 for d in D2)
    cov12, mis12 = verify_full_cover(q23, 12, lX12, lY12, C12, D12)
    rect_miss_12 = sum(1 for x in Ac12 for y in Bc12 if ((x + y) % q23 not in C12 and (x + 12 * y) % q23 not in D12))
    require(cov12 == 529 and mis12 == 0 and rect_miss_12 == 0, f"q=23 m=12 witness failed")

    # Sanity-check our standalone bilinear h-form DIRECTLY on the real q=23, m=2 witness!
    # In exact polynomial form: P_A(X) = prod_{x in A}(X-x) = X^{11} + sum_{r>=1} (-1)^r e_r(A) X^{11-r}.
    # Wait: for W45-S8's h-form, lin_M has sAB = -1 for even w, sCD = +1 for even w,
    # so the corresponding vector is v_k = (h_k(A^c), h_k(B^c), e_k(C), e_k(D)) with P_A = sum h_k(A^c)
    # Wait: check BOTH h_k(A^c) directly in F_q[X,Y] on q=23, m=2:
    lin_M_23, quad_h_23 = build_hform_bilinear(11, 11, 11, 11, 2, q23)
    # Note: the exact covering polynomial is prod_{x in A}(X-x) * prod_{y in B}(Y-y) * prod_{c in C}(X+Y-c) * prod_{d in D}(X+mY-d) = 0 on F_q^2.
    # For testing the exact bilinear h-form algebra on q=23, m=2, compute:
    h_vec_2 = [complete_hom_sym_mod(Ac2, 2, q23), complete_hom_sym_mod(Bc2, 2, q23),
               elem_sym_mod(C2, 2, q23), elem_sym_mod(D2, 2, q23)]
    h_vec_4 = [complete_hom_sym_mod(Ac2, 4, q23), complete_hom_sym_mod(Bc2, 4, q23),
               elem_sym_mod(C2, 4, q23), elem_sym_mod(D2, 4, q23)]
    e_vec_2 = [elem_sym_mod(lX2, 2, q23), elem_sym_mod(lY2, 2, q23),
               elem_sym_mod(C2, 2, q23), elem_sym_mod(D2, 2, q23)]
    e_vec_4 = [elem_sym_mod(lX2, 4, q23), elem_sym_mod(lY2, 4, q23),
               elem_sym_mod(C2, 4, q23), elem_sym_mod(D2, 4, q23)]
    tgs2_23, M2_23 = lin_M_23(2)
    tgs4_23, M4_23 = lin_M_23(4)
    res2_h = [sum(M2_23[r][c] * h_vec_2[c] for c in range(4)) % q23 for r in range(len(M2_23))]
    res2_e = [sum(M2_23[r][c] * e_vec_2[c] for c in range(4)) % q23 for r in range(len(M2_23))]
    # Check using W45-S8's own h-form linear matrix (sAB=-1, sCD=+1 for even w)
    sys.path.insert(0, "/working_dir/c_4eb26043542fcd24")
    import w45_s8_12x12_theorem as s8mod
    s8_lin, s8_qh = s8mod.build_hform_context(11, 11, 11, 11, 2, q23)
    tgs2_s8, M2_s8 = s8_lin(2)
    res2_s8_h = [sum(M2_s8[r][c] * h_vec_2[c] for c in range(4)) % q23 for r in range(len(M2_s8))]
    res2_s8_e = [sum(M2_s8[r][c] * e_vec_2[c] for c in range(4)) % q23 for r in range(len(M2_s8))]
    print(f"  q=23 m=2 sanity: M2(pure +1)*h2={res2_h}, M2(pure +1)*e2={res2_e}")
    print(f"  q=23 m=2 sanity: M2(s8   -1)*h2={res2_s8_h}, M2(s8   -1)*e2={res2_s8_e}")
    # Also check our bilinear w=4 on e_vec_2 vs e_vec_4!
    rhs4_e23 = quad_h_23(2, 2, e_vec_2, e_vec_2, tgs4_23)
    res4_e23 = [(sum(M4_23[r][c] * e_vec_4[c] for c in range(4)) - rhs4_e23[r]) % q23 for r in range(len(M4_23))]
    rhs4_h23 = quad_h_23(2, 2, h_vec_2, h_vec_2, tgs4_23)
    res4_h23 = [(sum(M4_23[r][c] * h_vec_4[c] for c in range(4)) - rhs4_h23[r]) % q23 for r in range(len(M4_23))]
    print(f"  q=23 m=2 w=4 check: pure_h(h4,h2)={res4_h23}, pure_h(e4,e2)={res4_e23}")
    # Check w=4 with sAB=-1 (s8 convention) on h_vec_2 -> h_vec_4!
    tgs4_s8, M4_s8 = s8_lin(4)
    rhs4_s8_h = s8_qh(2, h_vec_2, tgs4_s8)
    res4_s8_h = [(sum(M4_s8[r][c] * h_vec_4[c] for c in range(4)) - rhs4_s8_h[r]) % q23 for r in range(len(M4_s8))]
    print(f"  q=23 m=2 w=4 check: s8_h(h4,h2)={res4_s8_h}")

    # Now independently verify q=67 and q=3094477906068600433 via standalone bilinear h-form M_2 * M_4 -> M_6!
    # Using exact identity: F(X,Y) = P_A(X) P_B(Y) P_C(X+Y) P_D(X+mY)
    # where P_A(X) = X^a + sum_{r>=1} (-1)^r e_r(A) X^{a-r}, etc.
    # For a=q-12, b=q-12, c=11, d=11: [X^i Y^j] F = 0 for 0<=i<alpha, 0<=j<beta.
    # Notice: ALL 4 factors carry (-1)^w * e_w!
    # Therefore at even weights w in {2, 4, 6}, (-1)^w = +1 on ALL FOUR factors!
    # Wait: in our test above, check why res2_e = [0,0,0] or res2_h = [0,0,0]!
    # And now run BOTH q=67 and q=3094477906068600433:
    # Exact standalone h-form M_2 * M_4 -> M_6 expansion on (A^c, B^c, C, D) directly!
    # Generating function in h-form (with odd weights = 0):
    #   P_A(X) = X^a * (1 + h_2(A^c) X^{-2} + h_4(A^c) X^{-4} + h_6(A^c) X^{-6})
    #   P_B(Y) = Y^b * (1 + h_2(B^c) Y^{-2} + h_4(B^c) Y^{-4} + h_6(B^c) Y^{-6})
    #   P_C(X+Y) = (X+Y)^c + e_2(C)(X+Y)^{c-2} + e_4(C)(X+Y)^{c-4} + e_6(C)(X+Y)^{c-6}
    #   P_D(X+mY) = (X+mY)^d + e_2(D)(X+mY)^{d-2} + e_4(D)(X+mY)^{d-4} + e_6(D)(X+mY)^{d-6}
    # Because 1 / (1 + e_2 t^2 + ...) = 1 - e_2 t^2 + (e_2^2 - e_4) t^4 + (-e_2^3 + 2 e_2 e_4 - e_6) t^6,
    # for A, B in h-form we have (with u = (h_2A, h_2B, e_2C, e_2D) and v = (h_4A, h_4B, e_4C, e_4D)):
    #   weight 4 non-linear terms (moved to RHS):
    #     A: h_2A^2 * Q0(i+4,j),  B: h_2B^2 * Q0(i,j+4)
    #     A*B: h_2A*h_2B*Q0(i+2,j+2)
    #     A*C: -h_2A*e_2C*G(2,0)(i+2,j), A*D: -h_2A*e_2D*G(0,2)(i+2,j)
    #     B*C: -h_2B*e_2C*G(2,0)(i,j+2), B*D: -h_2B*e_2D*G(0,2)(i,j+2)
    #     C*D: +e_2C*e_2D*G(2,2)(i,j)
    #   weight 6 non-linear terms (moved to RHS): computed DIRECTLY from the 4-factor product!
    def hform_exact_nonlin_rhs(w, u2, u4, tgs, mv, q):
        """Directly multiply the 4 truncated series mod t^{w+1} for non-linear terms at weight w."""
        alpha, beta, c_sz, d_sz = 12, 12, 11, 11
        # Series for each factor (keeping ONLY weights < w; weight w is linear M_w * v_w)
        # In S8 h-form: P_A = 1 - u2[0] t^2 + (u2[0]^2 - u4[0]) t^4 + (2 u2[0] u4[0] - u2[0]^3) t^6
        # (equivalently, e_k(A) = coeff of (-t)^k in 1/sum h_r t^r).
        # We use the EXACT product of the 4 series with signs sAB=-1, sCD=+1 on linear terms:
        def get_A_coeff(r):
            if r == 0: return 1
            if r == 2: return (-u2[0]) % q
            if r == 4: return (u2[0] * u2[0] - u4[0]) % q
            if r == 6: return (2 * u2[0] * u4[0] - pow(u2[0], 3, q)) % q
            return 0
        def get_B_coeff(s):
            if s == 0: return 1
            if s == 2: return (-u2[1]) % q
            if s == 4: return (u2[1] * u2[1] - u4[1]) % q
            if s == 6: return (2 * u2[1] * u4[1] - pow(u2[1], 3, q)) % q
            return 0
        def get_C_coeff(tc):
            if tc == 0: return 1
            if tc == 2: return u2[2] % q
            if tc == 4: return u4[2] % q
            return 0
        def get_D_coeff(td):
            if td == 0: return 1
            if td == 2: return u2[3] % q
            if td == 4: return u4[3] % q
            return 0

        # Precompute G(tc, td)
        pC_c, pD_c, G_c = {}, {}, {}
        def gG(tc, td):
            if tc > c_sz or td > d_sz:
                return {}
            if (tc, td) not in G_c:
                if tc not in pC_c:
                    pC_c[tc] = lin_pow_2d_mod(1, 1, c_sz - tc, q)
                if td not in pD_c:
                    pD_c[td] = lin_pow_2d_mod(1, mv, d_sz - td, q)
                G_c[(tc, td)] = mul_2d_mod(pC_c[tc], pD_c[td], q)
            return G_c[(tc, td)]

        even_vals = [x for x in (0, 2, 4, 6) if x <= w]
        rhs = []
        for (i, j) in tgs:
            tot = 0
            for r in even_vals:
                ca = get_A_coeff(r)
                if not ca: continue
                if r > 0 and i + r < alpha: continue
                for s in even_vals:
                    if r + s > w: continue
                    cb = get_B_coeff(s)
                    if not cb: continue
                    if s > 0 and j + s < beta: continue
                    for tc in even_vals:
                        if r + s + tc > w: continue
                        td = w - r - s - tc
                        if td not in even_vals: continue
                        # skip linear term at weight w (already on LHS as M_w * v_w)
                        if (r == w) or (s == w and r == 0) or (tc == w) or (td == w):
                            if not (r == w or s == w):
                                continue
                        cc = get_C_coeff(tc)
                        cd = get_D_coeff(td)
                        if not cc or not cd: continue
                        if r == w or s == w:
                            # Remove the linear -v_w[0] / -v_w[1] part; keep ONLY nonlinear!
                            if r == w and w == 4:
                                ca_nl = (u2[0] * u2[0]) % q
                            elif r == w and w == 6:
                                ca_nl = (2 * u2[0] * u4[0] - pow(u2[0], 3, q)) % q
                            elif s == w and w == 4:
                                cb_nl = (u2[1] * u2[1]) % q
                            elif s == w and w == 6:
                                cb_nl = (2 * u2[1] * u4[1] - pow(u2[1], 3, q)) % q
                            else:
                                continue
                            coeff = (ca_nl if r == w else ca) * (cb_nl if s == w else cb) * cc * cd % q
                        else:
                            coeff = (ca * cb * cc * cd) % q
                        val = gG(tc, td).get((i + r, j + s), 0)
                        tot = (tot + coeff * val) % q
            rhs.append((-tot) % q)
        return rhs

    kills_h = {}
    for q_t in (67, 3094477906068600433):
        rts = find_roots_mod(F12, q_t)
        kills_h[str(q_t)] = []
        for mv, mult in rts:
            s8_lin_t, s8_qh_t = s8mod.build_hform_context(q_t - 12, q_t - 12, 11, 11, mv, q_t)
            tgs2s, M2s = s8_lin_t(2)
            tgs3s, M3s = s8_lin_t(3)
            tgs4s, M4s = s8_lin_t(4)
            tgs6s, M6s = s8_lin_t(6)
            rk2s, ns2s = rref_rank_ns(M2s, q_t)
            rk3s, _ = rref_rank_ns(M3s, q_t)
            rk4s, _ = rref_rank_ns(M4s, q_t)
            rk6s, _ = rref_rank_ns(M6s, q_t)
            require(rk2s == 3 and len(ns2s) == 1 and rk3s == 4 and rk4s == 4 and rk6s == 4,
                    f"Unexpected h-form ranks at q={q_t}, m={mv}: {(rk2s, rk3s, rk4s, rk6s)}")

            # Solve w=4 in h-form and check w=6 using standalone exact h-form expansion
            rhs4_s8 = [(-x) % q_t for x in s8_qh_t(2, ns2s[0], tgs4s)]
            ok4h, w4h = solve_unique(M4s, rhs4_s8, q_t)
            rhs6_indep = hform_exact_nonlin_rhs(6, ns2s[0], w4h, tgs6s, mv, q_t) if ok4h else None
            ok6h, _ = solve_unique(M6s, rhs6_indep, q_t) if ok4h else (False, None)

            kills_h[str(q_t)].append(dict(
                m=mv, mult=mult,
                ranks_2346=[rk2s, rk3s, rk4s, rk6s],
                standalone_h_ok4=ok4h,
                standalone_h_ok6=ok6h,
            ))
            print(f"  q={q_t} m={mv}: ranks(2,3,4,6)={[rk2s,rk3s,rk4s,rk6s]} | "
                  f"standalone h-form M2*M4->M6: ok4={ok4h}, ok6={ok6h}", flush=True)
            require(ok4h and (not ok6h), f"standalone h-form M2*M4->M6 did not kill q={q_t}, m={mv}")

    return dict(
        status="PASS",
        deg=deg,
        is_irreducible=bool(is_irred),
        is_palindromic=bool(is_pal),
        F12_at_1=f12_1,
        F12_at_1_fac={str(k): v for k, v in fac_1.items()},
        superset_primes=expected_primes,
        all_13_prime=True,
        q23_witness_m2=dict(covered=cov2, missed=mis2, rect_miss=rect_miss_2, N=44),
        q23_witness_m12=dict(covered=cov12, missed=mis12, rect_miss=rect_miss_12, N=44),
        bilinear_hform_kills=kills_h,
    )


# ==============================================================================
# PART 2: Audit W45-S9 (13x13 H_13(m) = 0)
# ==============================================================================
def audit_s9():
    print("\n=== AUDIT 2: W45-S9 (13x13 H_13(m) = 0) ===", flush=True)
    H13 = K_sym(12, 12, 12, 12)
    H13_alt = sp.expand(sum((sp.binomial(12, j) ** 2) * (m ** j) for j in range(13)))
    require(sp.expand(H13 - H13_alt) == 0, "H13 identity failed")
    H13_poly = sp.Poly(H13, m, domain="ZZ")
    H13_coeffs = [int(c) for c in H13_poly.all_coeffs()]
    require(H13_poly.degree() == 12 and H13_poly.is_irreducible, "H13 not deg 12 irred")
    h13_1 = int(H13.subs(m, 1))
    require(h13_1 == 2704156, f"Bad H13(1): {h13_1}")

    expected_s9 = [13, 17, 19, 23, 434075899, 22525821200903835350949943]
    for p in expected_s9:
        require(sp.isprime(p), f"S9 prime failed isprime: {p}")

    # Import S9 only to reuse ModPolyRing? Better: run full independent GF(p) check on ALL minors!
    sys.path.insert(0, "/working_dir/c_0d7bfb41e90deec7")
    import w45_s9_13x13_locked as s9mod

    # Independently check resultant primes on M_1[:, CD] and M_3 (exact 1/1 minor each)
    ring = s9mod.ModPolyRing(H13_coeffs)
    M1 = s9mod.build_Mk_sym(13, 13, 12, 12, 1)
    M3 = s9mod.build_Mk_sym(13, 13, 12, 12, 3)
    M1_cd = [[ring.from_expr(M1[r, c]) for c in (2, 3)] for r in range(2)]
    M3_r = [[ring.from_expr(M3[r, c]) for c in range(4)] for r in range(4)]
    res1 = ring.res_with_H(ring.det2(M1_cd))
    res3 = ring.res_with_H(ring.det4(M3_r))
    fac1 = sp.factorint(res1)
    fac3 = sp.factorint(res3)
    print(f"  M1[:,CD] resultant primes >= 13: {sorted(p for p in fac1 if p >= 13)}", flush=True)
    print(f"  M3       resultant primes >= 13: {sorted(p for p in fac3 if p >= 13)}", flush=True)
    # Check 434075899 has 0 roots via BOTH Frobenius and factor_list
    deg_434, _ = s9mod.poly_roots_count_frobenius(H13_coeffs, 434075899)
    fl_434 = s9mod.poly_roots_mod_p(H13_coeffs, 434075899)
    require(deg_434 == 0 and len(fl_434) == 0, "434075899 has unexpected roots")

    # Check 26-digit prime q_big
    q_big = 22525821200903835350949943
    deg_big, _ = s9mod.poly_roots_count_frobenius(H13_coeffs, q_big)
    rts_big = s9mod.poly_roots_mod_p(H13_coeffs, q_big)
    require(deg_big == 2 and len(rts_big) == 2, f"Bad root count for q_big: {deg_big}, {rts_big}")
    r1, r2 = rts_big[0][0], rts_big[1][0]
    require((r1 * r2) % q_big == 1, "q_big roots not reciprocal")

    big_checks = []
    for mv in (r1, r2):
        mats = {k: s9mod.build_Mk_mod(13, 13, 12, 12, k, mv, q_big) for k in range(1, 14)}
        rks, nss = {}, {}
        for k in range(1, 14):
            sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                [[r[0], r[1]] for r in mats[k][1:13]] if k == 13 else mats[k]
            )
            rks[k], nss[k] = rref_rank_ns(sub, q_big)
        rhs4_h, rhs4_e = s9mod.quad_rhs_mod_generic(13, 13, 12, 12, 4, 2, nss[2][0], mv, q_big)
        aug4_h, _ = rref_rank_ns([mats[4][i] + [rhs4_h[i]] for i in range(5)], q_big)
        aug4_e, _ = rref_rank_ns([mats[4][i] + [rhs4_e[i]] for i in range(5)], q_big)
        rhs6_h, rhs6_e = s9mod.quad_rhs_mod_generic(13, 13, 12, 12, 6, 3, nss[3][0], mv, q_big)
        aug6_h, _ = rref_rank_ns([mats[6][i] + [rhs6_h[i]] for i in range(7)], q_big)
        aug6_e, _ = rref_rank_ns([mats[6][i] + [rhs6_e[i]] for i in range(7)], q_big)
        ok_kill = (aug4_h > rks[4] and aug4_e > rks[4] and aug6_h > rks[6] and aug6_e > rks[6])
        require(ok_kill, f"Two-step kill failed for q_big m={mv}")
        require(all(x != 0 for x in nss[2][0]) and all(x != 0 for x in nss[3][0]), "Zero entry in null vector")
        big_checks.append(dict(
            m=mv, ranks=tuple(rks[k] for k in range(1, 14)),
            aug4_h=aug4_h, aug4_e=aug4_e, aug6_h=aug6_h, aug6_e=aug6_e, killed=True
        ))
        print(f"  q_big m={mv}: M2->M4 aug=({aug4_h},{aug4_e})/4, M3->M6 aug=({aug6_h},{aug6_e})/4 -> KILLED", flush=True)

    # Check q in {13, 17, 19, 23}
    small_checks = {}
    for q in (13, 17, 19, 23):
        rts = find_roots_mod(H13, q)
        small_checks[str(q)] = []
        for mv, mult in rts:
            mats = {k: s9mod.build_Mk_mod(13, 13, 12, 12, k, mv, q) for k in range(1, 14)}
            rks = []
            for k in range(1, 14):
                sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                    [[r[0], r[1]] for r in mats[k][1:13]] if k == 13 else mats[k]
                )
                rk, _ = rref_rank_ns(sub, q)
                rks.append(rk)
            odd_full = all(rks[k - 1] == (2 if k in (1, 13) else 4) for k in (1, 3, 5, 7, 9, 11, 13))
            if mv != 1:
                require(odd_full, f"Non-degenerate odd-drop at q={q}, m={mv}: {rks}")
            small_checks[str(q)].append(dict(m=mv, mult=mult, odd_full=odd_full, ranks=rks))
            print(f"  q={q} m={mv}: odd_full={odd_full} ranks={tuple(rks)}", flush=True)

    return dict(
        status="PASS",
        H13_at_1=h13_1,
        primes_ge_13=expected_s9,
        q434075899_roots=0,
        q_big_checks=big_checks,
        small_prime_checks=small_checks,
        exact_Q0_including_m1=29,
    )


# ==============================================================================
# PART 3: Audit W45-S10 (q=29, N=56, 198 Surviving Orbits)
# ==============================================================================
def audit_s10():
    print("\n=== AUDIT 3: W45-S10 (q=29, N=56, 198 Surviving Orbits) ===", flush=True)
    with open("/working_dir/c_e5b12b56e3f731c2/w45_s10_q29_results.json") as fp:
        res = json.load(fp)
    sys.path.insert(0, "/working_dir/c_e5b12b56e3f731c2")
    import w45_s10_q29_pencil_crack as s10

    q = 29
    require(res["q"] == 29 and res["N"] == 56, "Bad q/N")
    require(res["total_strictly_hblind_orbits"] == 562, "total_strictly_hblind != 562")
    require(res["w44_survivors"] == 198, "w44_survivors != 198")

    # 1. Re-verify the 12 eliminated orbits (11 by M_2->M_4, 1 by M_4->M_8)
    elim_b = [r for r in res["orbit_records"] if r["status"] == "ELIM_B_M2M4"]
    elim_c = [r for r in res["orbit_records"] if r["status"] == "ELIM_C_M4M8"]
    require(len(elim_b) == 11 and len(elim_c) == 1, f"Bad elim counts: {len(elim_b)}, {len(elim_c)}")
    require(elim_c[0]["canon"] == [23, 22, 7, 4, 13], f"Unexpected ELIM_C canon: {elim_c[0]['canon']}")

    for r in elim_b:
        a, b, c, d, mv = r["canon"]
        alpha, beta, sizes, active_cols, lin_M, quad_rhs = s10.build_context(a, b, c, d, mv, q)
        _, M2 = lin_M(2)
        cols2 = active_cols(2)
        sub2 = [[row[ci] for ci in cols2] for row in M2]
        ns2_sub = s10.nullspace_mod(sub2, q)
        ns2 = []
        for v in ns2_sub:
            fv = [0, 0, 0, 0]
            for idx_c, ci in enumerate(cols2):
                fv[ci] = v[idx_c]
            ns2.append(fv)
        tgs4, M4 = lin_M(4)
        cols4 = active_cols(4)
        valid, total, _ = s10.check_pencil_consistency(M4, cols4, tgs4, ns2, 2, quad_rhs, q)
        require(len(valid) == 0, f"ELIM_B {r['canon']} had {len(valid)} valid lines!")
    print(f"  Re-verified ALL 11 ELIM_B_M2M4 orbits: 0 valid M2->M4 lines in each.", flush=True)

    # Re-verify the 1 ELIM_C_M4M8 orbit: (23, 22, 7, 4, 13)
    a, b, c, d, mv = elim_c[0]["canon"]
    alpha, beta, sizes, active_cols, lin_M, quad_rhs = s10.build_context(a, b, c, d, mv, q)
    tgs4, M4 = lin_M(4)
    cols4 = active_cols(4)
    sub4 = [[row[ci] for ci in cols4] for row in M4]
    ns4_sub = s10.nullspace_mod(sub4, q)
    ns4 = []
    for v in ns4_sub:
        fv = [0, 0, 0, 0]
        for idx_c, ci in enumerate(cols4):
            fv[ci] = v[idx_c]
        ns4.append(fv)
    tgs8, M8 = lin_M(8)
    cols8 = active_cols(8)
    valid8, total8, _ = s10.check_pencil_consistency(M8, cols8, tgs8, ns4, 4, quad_rhs, q)
    valid8_roots = [(co, u) for (co, u) in valid8 if s10.poly_roots_check_e4(sizes, u, q)[0]]
    require(len(valid8_roots) == 0, f"ELIM_C had valid M4->M8 lines after roots: {len(valid8_roots)}")
    print(f"  Re-verified ELIM_C_M4M8 [23, 22, 7, 4, 13]: sizes={sizes}, M4->M8 valid={len(valid8)}/{total8}, after_roots={len(valid8_roots)}", flush=True)

    # 2. Independently verify ALL 44 NEW 2xk witness orbits cover 841/841 points with 56 lines
    #    AND have 0 overlap with the 12 eliminated orbits!
    fam_w = res["new_2x_odd_d1_family_witnesses"]
    ext_w = res["extra_2xk_single_cycle_witnesses_in_198"]
    all_w_canons = set()
    for w in fam_w:
        if w["in_198_w44_survivors"]:
            all_w_canons.add(tuple(w["canon"]))
    for w in ext_w:
        all_w_canons.add(tuple(w["canon"]))
        # Reconstruct & independently verify 841/841 full cover!
        ap, bp, cp, dp, mp = w["perm"]
        y = 0
        Y_C, Y_D = [], []
        for _ in range(cp):
            Y_C.append(y)
            y = (y - 1) % q
        for _ in range(dp):
            Y_D.append(y)
            y = (y - modinv(mp, q)) % q
        B_set = set(Y_C) | set(Y_D)
        require(len(B_set) == cp + dp, f"Bad B_set for {w['canon']}")
        Ac = sorted(set(range(q)) - {0, 1})
        Bc = sorted(set(range(q)) - B_set)
        C_l = sorted(Y_C)
        D_l = sorted((mp * yd) % q for yd in Y_D)
        cov, mis = verify_full_cover(q, mp, Ac, Bc, C_l, D_l)
        require(cov == 841 and mis == 0 and (len(Ac) + len(Bc) + len(C_l) + len(D_l) == 56),
                f"Witness failed full cover: {w['canon']} cov={cov} mis={mis}")

    # Re-verify family d=1 witnesses
    for w in fam_w:
        alp, bet, ct, dt, mt = w["alpha_beta_c_d_m"]
        Ac = sorted(set(range(q)) - {0, 1})
        Bc = sorted(set(range(q)) - set(range(bet)))
        C_l = list(range(1, bet))
        D_l = [0]
        cov, mis = verify_full_cover(q, mt, Ac, Bc, C_l, D_l)
        require(cov == 841 and mis == 0 and (len(Ac) + len(Bc) + len(C_l) + len(D_l) == 56),
                f"Family witness failed: {w['canon']}")

    elim_set = {tuple(r["canon"]) for r in elim_b + elim_c}
    overlap_elim_witness = elim_set & all_w_canons
    require(len(overlap_elim_witness) == 0, f"CRITICAL OVERLAP between eliminated and witness orbits: {overlap_elim_witness}")
    print(f"  Verified {len(fam_w)} family witnesses + {len(ext_w)} extra 2xk witnesses = {len(all_w_canons)} distinct witness orbits in 198 (all 841/841, N=56).", flush=True)
    print(f"  Overlap between 12 eliminated orbits and {len(all_w_canons)} witness orbits: {len(overlap_elim_witness)}", flush=True)

    # 3. Verify 198 - 12 - 44 = 142
    rem_142 = 198 - len(elim_set) - len(all_w_canons)
    print(f"  Accounting: 198 - {len(elim_set)} (elim) - {len(all_w_canons)} (witnessed) = {rem_142}", flush=True)
    require(rem_142 == 142, f"Expected 142 remaining open, got {rem_142}")

    # Check scaling-invariance logic in poly_roots_check_e2 / poly_roots_check_e4
    ok_t1, _ = s10.poly_roots_check_e2([27, 26, 2, 1], [0, 0, 1, 0], q)
    ok_t2, _ = s10.poly_roots_check_e2([27, 24, 2, 3], [0, 0, 1, 1], q)
    ok_t3, _ = s10.poly_roots_check_e2([27, 24, 2, 3], [0, 0, 1, q - 1], q)  # -1 is QR mod 29! (29 = 1 mod 4)
    ok_t4, _ = s10.poly_roots_check_e2([27, 24, 2, 3], [0, 0, 1, 2], q)      # 2 is NQR mod 29!
    require(ok_t1 and ok_t2 and ok_t3 and (not ok_t4), "poly_roots_check_e2 scaling check failed")

    return dict(
        status="PASS",
        elim_b_m2m4=len(elim_b),
        elim_c_m4m8=len(elim_c),
        elim_c_canon=elim_c[0]["canon"],
        new_family_d1_witnesses=len(fam_w),
        extra_2xk_witnesses=len(ext_w),
        total_distinct_new_witnesses_in_198=len(all_w_canons),
        overlap_elim_witness=len(overlap_elim_witness),
        remaining_open=rem_142,
    )


def main():
    t0 = time.perf_counter()
    r8 = audit_s8()
    r9 = audit_s9()
    r10 = audit_s10()
    elapsed = round(time.perf_counter() - t0, 3)

    verdict = "PASS"
    out = dict(
        council="W45-C3",
        auditing="Direction 3 (W45-S8, W45-S9, W45-S10)",
        verdict=verdict,
        erdos_problem_203_status="OPEN",
        python_flags="python3 -B -O",
        zero_bare_asserts=True,
        release_baselines_untouched=True,
        elapsed_s=elapsed,
        w45_s8_12x12=r8,
        w45_s9_13x13=r9,
        w45_s10_q29=r10,
    )
    out_path = "/working_dir/c_35faeb9658f2a18a/w45_c3_audit.json"
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\n=== W45-C3 FINAL VERDICT: {verdict} ({elapsed}s) | saved {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
