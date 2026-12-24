import itertools
import math
import time
import sympy as sp

def modinv(x, q):
    return pow(x % q, q - 2, q)

def H_val(a, b, c, d, m, q):
    """Exact coefficient [X^{alpha-1} Y^{beta-1}] (X+Y)^c (X+mY)^d mod q, alpha=q-a, beta=q-b."""
    alpha = q - a
    need = alpha - 1
    tot = 0
    for i2 in range(max(0, need - c), min(d, need) + 1):
        i1 = need - i2
        tot = (tot + math.comb(c, i1) * math.comb(d, i2) * pow(m, d - i2, q)) % q
    return tot

def cross_ratio_legacy(s0, s1, s2, s3, q):
    """Legacy cross-ratio from w41_s9_hblind_census.py (slopes=[None, 0, -1, -m]).
    Note: agrees with exact projective cross-ratio for m=-1 (since -m = -1/m),
    but disagrees for m != -1 because it mixes dy/dx=(inf,0) with dx/dy=-m.
    """
    def f(u, v):
        if u is None and v is None:
            return 0
        if u is None:
            return 1
        if v is None:
            return -1
        return (u - v) % q
    num = (f(s3, s1) * f(s2, s0)) % q
    den = (f(s3, s0) * f(s2, s1)) % q
    return (num * modinv(den, q)) % q

def s4_orbit_legacy(a, b, c, d, m, q):
    vals = [a, b, c, d]
    slopes = [None, 0, (q - 1) % q, (q - m) % q]
    out = set()
    for p in itertools.permutations(range(4)):
        t = (vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]])
        mp = cross_ratio_legacy(slopes[p[0]], slopes[p[1]], slopes[p[2]], slopes[p[3]], q)
        out.add((t[0], t[1], t[2], t[3], mp))
    return out

def cross_ratio_exact(s0, s1, s2, s3, q):
    """Exact projective cross-ratio of dual lines [1:s_i] (inf=[0:1]=None)
    such that (0, inf, 1, m) -> m:
      ((s3 - s0)(s2 - s1)) / ((s3 - s1)(s2 - s0)) mod q.
    """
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

def s4_orbit_exact(a, b, c, d, m, q):
    """Exact S_4-orbit of (a,b,c,d,m) for lines x=a ([1:0]), y=b ([0:1]), x+y=c ([1:1]), x+my=d ([1:m])."""
    vals = [a, b, c, d]
    slopes = [0, None, 1, m % q]
    out = set()
    for p in itertools.permutations(range(4)):
        t = (vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]])
        mp = cross_ratio_exact(slopes[p[0]], slopes[p[1]], slopes[p[2]], slopes[p[3]], q)
        out.add((t[0], t[1], t[2], t[3], mp))
    return out

def s4_canon(orb):
    return min(orb, key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]))

def transform_m_neg1_to_m2(A, B, C, D, q):
    """Invertible linear map (u, v) = (x+y, -x) mod q (det = -1 != 0)
    mapping:
      x + y = c -> u = c        (new A_c, size |C| = r1+r2-1)
      x = a     -> v = -a       (new B_c, size |A_c| = q-2r1)
      y = b     -> u + v = b    (new C,   size |B_c| = q-2r2)
      x - y = d -> u + 2v = -d  (new D,   size |D| = r1+r2-1)
    """
    A_c = set(range(q)) - set(A)
    B_c = set(range(q)) - set(B)
    new_A_c = sorted(set(c % q for c in C))
    new_B_c = sorted(set((-a) % q for a in A_c))
    new_C = sorted(set(b % q for b in B_c))
    new_D = sorted(set((-d) % q for d in D))
    return new_A_c, new_B_c, new_C, new_D

def rect_even_parity_witness(r1, r2, q):
    A = list(range(2 * r1))
    B = list(range(2 * r2))
    C = [(2 * j + 1) % q for j in range(r1 + r2 - 1)]
    D = [(2 * j) % q for j in range(-(r2 - 1), r1)]
    nAc, nBc, nC, nD = transform_m_neg1_to_m2(A, B, C, D, q)
    return (A, B, C, D), (nAc, nBc, nC, nD)

def verify_full_cover(label, A_c, B_c, C, D, m_val, q, quiet=False):
    A_c_s, B_c_s, C_s, D_s = set(A_c), set(B_c), set(C), set(D)
    uncovered = 0
    for x in range(q):
        for y in range(q):
            if (x in A_c_s) or (y in B_c_s) or ((x + y) % q in C_s) or ((x + m_val * y) % q in D_s):
                continue
            uncovered += 1
    total_lines = len(A_c_s) + len(B_c_s) + len(C_s) + len(D_s)
    if not quiet:
        print(f"  [{label}] q={q}, m={m_val}: sizes=({len(A_c_s)},{len(B_c_s)},{len(C_s)},{len(D_s)}), "
              f"N={total_lines}, covered={q*q - uncovered}/{q*q}, uncovered={uncovered}")
    return uncovered == 0 and total_lines == 2 * q - 2

def rref_mod(M, q):
    if not M:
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
    if not M:
        return []
    nc = len(M[0])
    A, pivs, r = rref_mod(M, q)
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

def build_context(a, b, c, d, m_val, q):
    alpha, beta = q - a, q - b
    pC_cache, pD_cache = {}, {}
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
    G_cache = {}
    def get_G(tc, td):
        if tc > c or td > d:
            return {}
        if (tc, td) not in G_cache:
            G_cache[(tc, td)] = mul_2d_mod(get_pC(c - tc), get_pD(d - td), q)
        return G_cache[(tc, td)]
    Q0 = get_G(0, 0)
    def lin_M(w):
        Gc, Gd = get_G(w, 0), get_G(0, w)
        sAB = 1 if w % 2 == 1 else q - 1
        sCD = q - 1 if w % 2 == 1 else 1
        tgs = [(i, alpha + beta - 2 - w - i) for i in range(max(0, alpha - 1 - w), alpha)
               if 0 <= alpha + beta - 2 - w - i < beta]
        rows = []
        for (i, j) in tgs:
            cA = (sAB * Q0.get((i + w, j), 0)) % q if i + w >= alpha else 0
            cB = (sAB * Q0.get((i, j + w), 0)) % q if j + w >= beta else 0
            cC = (sCD * Gc.get((i, j), 0)) % q if c >= w else 0
            cD = (sCD * Gd.get((i, j), 0)) % q if d >= w else 0
            rows.append([cA, cB, cC, cD])
        return tgs, rows
    def quad_rhs(w, uA, uB, uC, uD, tgs, p_idx):
        p = p_idx
        Gp0 = get_G(p, 0)
        G0p = get_G(0, p)
        Gpp = get_G(p, p)
        qvec = []
        for (i, j) in tgs:
            val = 0
            if i + p >= alpha:
                val += uA * uA * Q0.get((i + 2 * p, j), 0)
                val -= uC * uA * Gp0.get((i + p, j), 0)
                val -= uD * uA * G0p.get((i + p, j), 0)
            if j + p >= beta:
                val += uB * uB * Q0.get((i, j + 2 * p), 0)
                val -= uC * uB * Gp0.get((i, j + p), 0)
                val -= uD * uB * G0p.get((i, j + p), 0)
            if i + p >= alpha and j + p >= beta:
                val += uA * uB * Q0.get((i + p, j + p), 0)
            val += uC * uD * Gpp.get((i, j), 0)
            qvec.append(val % q)
        return qvec
    return alpha, beta, get_G, lin_M, quad_rhs

# ==============================================================================
# PART 1: Theorem Verification at q = 23, N = 44
# ==============================================================================
print("=================================================================")
print("PART 1: Theorem Verification at q = 23, N = 44")
print("=================================================================")
q23 = 23
for (r1, r2, lbl) in [(6, 6, "12x12 -> (11,11,11,11,2)"),
                      (3, 7, "6x14  -> (17,9,9,9,2)"),
                      (5, 9, "10x18 -> (13,13,13,5,2)")]:
    _, (nAc, nBc, nC, nD) = rect_even_parity_witness(r1, r2, q23)
    verify_full_cover(lbl, nAc, nBc, nC, nD, 2, q23)
    orb = s4_orbit_exact(len(nAc), len(nBc), len(nC), len(nD), 2, q23)
    print(f"    canon_exact={s4_canon(orb)}, |orbit|={len(orb)}, strictly_H_blind={all(H_val(*x, q23)==0 for x in orb)}")

# ==============================================================================
# PART 2: q = 29, N = 56 — EXACT Strictly H-blind S_4-orbit Census
# ==============================================================================
print("\n=================================================================")
print("PART 2A: q = 29, N = 56 — EXACT Projective Cross-Ratio Census")
print("=================================================================")
q29 = 29
N29 = 2 * q29 - 2

# Verify ALL 105 even rectangles (1 <= r1 <= r2 <= 14) on q = 29 have 841/841 coverage!
rect_exact_map = {}
rect_verified = 0
for r1 in range(1, (q29 - 1) // 2 + 1):
    for r2 in range(r1, (q29 - 1) // 2 + 1):
        _, (nAc, nBc, nC, nD) = rect_even_parity_witness(r1, r2, q29)
        ok = verify_full_cover(f"{2*r1}x{2*r2}", nAc, nBc, nC, nD, 2, q29, quiet=True)
        if ok:
            rect_verified += 1
        orb = s4_orbit_exact(len(nAc), len(nBc), len(nC), len(nD), 2, q29)
        can = s4_canon(orb)
        rect_exact_map.setdefault(can, []).append((2 * r1, 2 * r2))
print(f"ALL 105 even rectangles (2r1 x 2r2, 1<=r1<=r2<=14) on q=29:")
print(f"  Verified 841/841 (0 uncovered, N=56): {rect_verified}/105")
print(f"  Distinct exact S_4-orbits: {len(rect_exact_map)}")
dups = {k: v for k, v in rect_exact_map.items() if len(v) > 1}
print(f"  Multi-rectangle orbits ({len(dups)}): {dups}")

t0 = time.perf_counter()
seen_exact = set()
hblind_exact = []
for a in range(1, q29):
    for b in range(1, a + 1):
        rem = N29 - a - b
        if rem < 2:
            continue
        for c in range(max(1, rem - b), min(b, rem - 1) + 1):
            d = rem - c
            if d < 1 or d > c:
                continue
            for m in range(2, q29):
                if H_val(a, b, c, d, m, q29) != 0:
                    continue
                orb = s4_orbit_exact(a, b, c, d, m, q29)
                can = s4_canon(orb)
                if can in seen_exact:
                    continue
                seen_exact.add(can)
                if all(H_val(*x, q29) == 0 for x in orb):
                    hblind_exact.append(can)
dt = (time.perf_counter() - t0) * 1000
print(f"Exact S_4-orbit census ({dt:.1f} ms):")
print(f"  Total distinct orbits with >=1 H=0 perm: {len(seen_exact)}")
print(f"  Strictly H-blind orbits (all perms H=0): {len(hblind_exact)}")
print(f"  Matched by Generalized Rect Even-Parity Cover: {len(set(hblind_exact) & set(rect_exact_map))}")
unexpl_exact = sorted(set(hblind_exact) - set(rect_exact_map), key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]))
print(f"  Unexplained strictly H-blind orbits: {len(unexpl_exact)}")

# Test M_1..M_6 and M_2->M_4 on ALL unexplained exact strictly H-blind orbits!
blocked_exact = 0
survived_exact = []
for can in unexpl_exact:
    a, b, c, d, mv = can
    alpha, beta, get_G, lin_M, quad_rhs = build_context(a, b, c, d, mv, q29)
    tgs2, M2 = lin_M(2)
    ns2 = nullspace_mod(M2, q29)
    tgs4, M4 = lin_M(4)
    rk4 = rref_mod(M4, q29)[2]
    all_odd = True
    for w in (1, 3, 5, 7, 9):
        _, Mw = lin_M(w)
        cols = [2, 3] if w == 1 else [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= w]
        sub = [[r[ci] for ci in cols] for r in Mw]
        rk = rref_mod(sub, q29)[2] if sub and cols else 0
        if rk < len(cols):
            all_odd = False
            break
    if all_odd and len(ns2) == 1:
        q4 = quad_rhs(4, *ns2[0], tgs4, 2)
        aug4 = [M4[i] + [q4[i]] for i in range(len(M4))]
        rk_aug4 = rref_mod(aug4, q29)[2]
        if rk_aug4 == rk4 + 1:
            blocked_exact += 1
            continue
    survived_exact.append((can, all_odd, len(ns2), rk4))
print(f"  Unexplained orbits killed by odd M_w + (M_2->M_4): {blocked_exact}/{len(unexpl_exact)}")
print(f"  Remaining unexplained orbits NOT killed by odd M_w + (M_2->M_4): {len(survived_exact)}")
for (can, all_odd, n2, rk4) in survived_exact[:15]:
    print(f"    {can}: all_odd_full={all_odd}, nullity(M2)={n2}, rk4={rk4}")

# Also record legacy w41 s4_orbit count for direct comparison with Wave 41/42/43
print("\n=================================================================")
print("PART 2B: Comparison with Legacy w41_s9 Cross-Ratio on q = 29")
print("=================================================================")
seen_leg = set()
hblind_leg = []
for a in range(1, q29):
    for b in range(1, a + 1):
        rem = N29 - a - b
        if rem < 2:
            continue
        for c in range(max(1, rem - b), min(b, rem - 1) + 1):
            d = rem - c
            if d < 1 or d > c:
                continue
            for m in range(2, q29):
                if H_val(a, b, c, d, m, q29) != 0:
                    continue
                orb = s4_orbit_legacy(a, b, c, d, m, q29)
                can = s4_canon(orb)
                if can in seen_leg:
                    continue
                seen_leg.add(can)
                if all(H_val(*x, q29) == 0 for x in orb):
                    hblind_leg.append(can)
print(f"Legacy w41_s9 strictly H-blind orbits on q=29: {len(hblind_leg)}")
for can in sorted(hblind_leg, key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4])):
    print(f"  {can}")

# ==============================================================================
# PART 3: 12x12 F_12(m) (degree 10) Probe
# ==============================================================================
print("\n=================================================================")
print("PART 3: 12x12 F_12(m) (degree 10) Probe")
print("=================================================================")
m_sym = sp.Symbol('m')
S12 = sum(math.comb(11, j)**2 * m_sym**j for j in range(12))
F12, rem12 = sp.div(S12, m_sym + 1, domain='ZZ')
F12_poly_ZZ = sp.Poly(F12, m_sym, domain='ZZ')
print(f"Remainder mod (m+1): {rem12}")
print(f"F_12(m) degree = {F12_poly_ZZ.degree()}")
print(f"F_12(m) = {F12_poly_ZZ.as_expr()}")
print(f"F_12(m) irreducible over Q: {F12_poly_ZZ.is_irreducible}")
print(f"F_12(1)  = {int(F12_poly_ZZ.eval(1))}, factors = {sp.factorint(int(F12_poly_ZZ.eval(1)))}")
print(f"F_12(-1) = {int(F12_poly_ZZ.eval(-1))}, factors = {sp.factorint(abs(int(F12_poly_ZZ.eval(-1))))}")
print(f"F_12(2)  = {int(F12_poly_ZZ.eval(2))}, factors = {sp.factorint(int(F12_poly_ZZ.eval(2)))}")

def find_roots_gf_q(poly_expr, q):
    p = sp.Poly(poly_expr, m_sym, modulus=q)
    _, factors = p.factor_list()
    roots = []
    for fac, mult in factors:
        if fac.degree() == 1:
            cs = fac.all_coeffs()
            a_c, b_c = int(cs[0]) % q, int(cs[1]) % q
            r = (-b_c * pow(a_c, q - 2, q)) % q
            roots.append(r)
    return sorted(roots), [(fac.degree(), mult) for fac, mult in factors]

def check_f12_root(mv, q):
    alpha, beta, get_G, lin_M, quad_rhs = build_context(q - 12, q - 12, 11, 11, mv, q)
    odd_rks = {}
    for w in (1, 3, 5, 7, 9, 11):
        _, Mw = lin_M(w)
        sub = [[r[2], r[3]] for r in Mw] if w == 1 else Mw
        odd_rks[w] = (rref_mod(sub, q)[2], len(sub[0]))
    tgs2, M2 = lin_M(2)
    rk2 = rref_mod(M2, q)[2]
    ns2 = nullspace_mod(M2, q)
    tgs4, M4 = lin_M(4)
    rk4 = rref_mod(M4, q)[2]
    aug4_rk = None
    if len(ns2) == 1:
        q4 = quad_rhs(4, *ns2[0], tgs4, 2)
        aug4 = [M4[i] + [q4[i]] for i in range(len(M4))]
        aug4_rk = rref_mod(aug4, q)[2]
    all_odd = all(rk == need for rk, need in odd_rks.values())
    blocked = all_odd and rk2 == 3 and aug4_rk is not None and aug4_rk == rk4 + 1
    return odd_rks, rk2, len(ns2), rk4, aug4_rk, blocked

print("\nSmall-prime root census for F_12(m):")
for q_p in [13, 17, 19, 23, 29, 31]:
    roots, degs = find_roots_gf_q(F12, q_p)
    print(f"\nPrime q = {q_p}: factor_degs={degs}, roots={roots}")
    for r in roots:
        odd_rks, rk2, n2, rk4, aug4_rk, blocked = check_f12_root(r, q_p)
        print(f"  m={r}: odd={odd_rks}, rk2={rk2}/4 (null={n2}), rk4={rk4}/4, rk([M4|q4])={aug4_rk}, M2->M4_blocked={blocked}")
