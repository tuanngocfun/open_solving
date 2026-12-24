import math
import time
import sympy as sp

def modinv(x, q):
    return pow(x % q, q - 2, q)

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
        if exp < 0: return {}
        if exp not in pC_cache: pC_cache[exp] = lin_pow_2d_mod(1, 1, exp, q)
        return pC_cache[exp]
    def get_pD(exp):
        if exp < 0: return {}
        if exp not in pD_cache: pD_cache[exp] = lin_pow_2d_mod(1, m_val, exp, q)
        return pD_cache[exp]
    G_cache = {}
    def get_G(tc, td):
        if tc > c or td > d: return {}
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
        """Exact quadratic cross-term vector at weight w = 2*p_idx from e_{p_idx} = (uA,uB,uC,uD).
        All other e_t = 0.
        """
        p = p_idx
        sgn_p_AB = (-1) ** (p - 1)  # coeff of e_p in X^alpha -> (-1)^{p-1} e_p X^{alpha-p}
        sgn_p_CD = (-1) ** p        # coeff of e_p in (X+Y-u)^c -> (-1)^p e_p (X+Y)^{c-p}
        # Twice reducing Q0: (sgn_p_AB)^2 = +1
        # Once reducing CD: sgn_p_CD * sgn_p_AB = -1
        # Zero reducing CD*CD: (sgn_p_CD)^2 = +1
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
# TASK 1: Deep Algebraic Moment Analysis of the 3 surviving q=23 H-blind orbits
# ==============================================================================
print("=================================================================")
print("TASK 1: q = 23, N = 44 — Algebraic Analysis of 3 Surviving Orbits")
print("=================================================================")
q = 23
surviving = [
    (11, 11, 11, 11, 2),
    (13, 13, 13, 5, 2),
    (17, 9, 9, 9, 2),
]

for (a, b, c, d, mv) in surviving:
    alpha, beta, get_G, lin_M, quad_rhs = build_context(a, b, c, d, mv, q)
    print(f"\n--- Orbit {(a, b, c, d, mv)}  (|A|={alpha}, |B|={beta}, |C|={c}, |D|={d}, m={mv}) ---")
    for w in range(1, 9):
        tgs, Mw = lin_M(w)
        if w == 1:
            cols = [2, 3]
        else:
            cols = [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= w]
        sub = [[row[ci] for ci in cols] for row in Mw]
        rk = rref_mod(sub, q)[2] if sub and cols else 0
        ns = nullspace_mod(sub, q) if sub and cols else []
        print(f"  M_{w}: rows={len(Mw):2d}, cols={len(cols)}, rk={rk}/{len(cols)}, nullity={len(ns)}")
        if len(ns) in (1, 2) and w <= 5:
            for vec in ns:
                full = [0, 0, 0, 0]
                for pos, ci in enumerate(cols):
                    full[ci] = vec[pos]
                print(f"      ns_{w}: {full}")

    # Test M_2 -> M_4 if ns2 is 1D
    tgs2, M2 = lin_M(2)
    ns2 = nullspace_mod(M2, q)
    tgs4, M4 = lin_M(4)
    rk4 = rref_mod(M4, q)[2]
    if len(ns2) == 1:
        u = ns2[0]
        q4 = quad_rhs(4, *u, tgs4, 2)
        aug4 = [M4[i] + [q4[i]] for i in range(len(M4))]
        rk_aug4 = rref_mod(aug4, q)[2]
        print(f"  [M_2 -> M_4] rk(M4)={rk4}, rk([M4|q4])={rk_aug4}")
    elif len(ns2) == 2:
        print(f"  [M_2 -> M_4] nullity(M2)=2, quadratic pencil analysis needed (dim 2)")

    # Test M_3 -> M_6 if ns3 is 1D
    tgs3, M3 = lin_M(3)
    ns3 = nullspace_mod(M3, q)
    tgs6, M6 = lin_M(6)
    rk6 = rref_mod(M6, q)[2]
    if len(ns3) == 1:
        u = ns3[0]
        q6 = quad_rhs(6, *u, tgs6, 3)
        aug6 = [M6[i] + [q6[i]] for i in range(len(M6))]
        rk_aug6 = rref_mod(aug6, q)[2]
        print(f"  [M_3 -> M_6] rk(M6)={rk6}, rk([M6|q6])={rk_aug6}")


# ==============================================================================
# TASK 2: 10x10 F_10(m) Closure Probe on GCD Primes
# ==============================================================================
print("\n=================================================================")
print("TASK 2: 10x10 F_10(m) GF(q) Roots & M_1..M_9 / M_2->M_4 Check")
print("=================================================================")
m = sp.Symbol('m')
F10 = sp.div(sum(math.comb(9, j)**2 * m**j for j in range(10)), m + 1, domain='ZZ')[0]
F10_poly_ZZ = sp.Poly(F10, m, domain='ZZ')
print(f"F_10(m) = {F10_poly_ZZ.as_expr()}")

def find_roots_gf_q(poly_expr, q):
    """Find all roots of poly_expr in GF(q) using SymPy's fast factor_list over GF(q)."""
    p = sp.Poly(poly_expr, m, modulus=q)
    _, factors = p.factor_list()
    roots = []
    for fac, mult in factors:
        if fac.degree() == 1:
            # a*m + b = 0 => m = -b/a mod q
            cs = fac.all_coeffs()
            a_c, b_c = int(cs[0]) % q, int(cs[1]) % q
            r = (-b_c * pow(a_c, q - 2, q)) % q
            roots.append(r)
    return sorted(roots)

def check_f10_root(mv, q):
    alpha, beta, get_G, lin_M, quad_rhs = build_context(q - 10, q - 10, 9, 9, mv, q)
    odd_rks = {}
    for w in (1, 3, 5, 7, 9):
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
    return odd_rks, rk2, rk4, aug4_rk, blocked

test_primes = [11, 13, 17, 19, 313, 3847, 68227, 6935538662183]
for q_p in test_primes:
    t0 = time.perf_counter()
    roots = find_roots_gf_q(F10, q_p)
    dt = (time.perf_counter() - t0) * 1000
    print(f"\nPrime q = {q_p} ({dt:.1f} ms): {len(roots)} roots = {roots}")
    for r in roots:
        odd_rks, rk2, rk4, aug4_rk, blocked = check_f10_root(r, q_p)
        print(f"  m={r}: odd={odd_rks}, rk2={rk2}/4, rk4={rk4}/4, rk([M4|q4])={aug4_rk}, M2->M4_blocked={blocked}")
