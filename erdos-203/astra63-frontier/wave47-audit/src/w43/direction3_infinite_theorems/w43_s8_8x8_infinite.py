import sympy as sp
from math import gcd
from itertools import combinations

m_sym = sp.Symbol('m')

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

def factor_int_str(n):
    n = abs(int(n))
    if n <= 1:
        return str(n)
    f = sp.factorint(n)
    return " * ".join(f"{p}^{e}" if e > 1 else f"{p}" for p, e in sorted(f.items()))

def poly_eval_mod(expr, val, q):
    p = sp.Poly(expr, m_sym, domain=sp.ZZ)
    res = 0
    for coeff in p.all_coeffs():
        res = (res * val + int(coeff)) % q
    return res

def find_roots_mod(poly_expr, q):
    # Fast root finding mod prime q via Cantor-Zassenhaus (sympy ground_roots / gf_factor)
    if q <= 500:
        coeffs = [int(c) % q for c in sp.Poly(poly_expr, m_sym, domain=sp.ZZ).all_coeffs()]
        roots = []
        for r in range(q):
            val = 0
            for c in coeffs:
                val = (val * r + c) % q
            if val == 0:
                roots.append(r)
        return roots
    # Use sympy polynomial factorization over GF(q)
    f_mod = sp.Poly(poly_expr, m_sym, modulus=q)
    factors = sp.factor_list(f_mod)[1]
    roots = []
    for fac, _ in factors:
        if fac.degree() == 1:
            cs = fac.all_coeffs()  # [1, b] -> root = -b mod q
            a = int(cs[0]) % q
            b = int(cs[1]) % q
            roots.append((-b * pow(a, q - 2, q)) % q)
    return sorted(roots)

def rref_rank(mat, p):
    rows = [[v % p for v in r] for r in mat]
    nr, nc = len(rows), len(rows[0])
    piv_cols = []
    rk = 0
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if rows[i][col] != 0:
                piv = i; break
        if piv == -1: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], p - 2, p)
        rows[rk] = [(v * inv) % p for v in rows[rk]]
        for i in range(nr):
            if i != rk and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [(rows[i][j] - f * rows[rk][j]) % p for j in range(nc)]
        piv_cols.append(col)
        rk += 1
    free_cols = [c for c in range(nc) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        v = [0] * nc
        v[fc] = 1
        for r_idx, pc in enumerate(piv_cols):
            v[pc] = (-rows[r_idx][fc]) % p
        basis.append(v)
    return rk, basis

def build_rhs_pair_mod(alpha, beta, c, d, w, p1, p2, v1, v2, mv, q):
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
            Kval = poly_eval_mod(K_sym(*args), mv, q)
            val = (val + v1[a] * v2[b] * Kval) % q
        rhs.append((-val) % q)
    return rhs

print("=== 1. H_8(m) and F_8(m) ===")
H8 = K_sym(7, 7, 7, 7)
F8 = sp.simplify(H8 / (m_sym + 1))
F8 = sp.expand(F8)
print("H8(m) =", H8)
print("H8(m) factored =", sp.factor(H8))
print("F8(m) =", F8)
fac_F8 = sp.factor_list(F8)
print("F8 irreducible over Q?", len(fac_F8[1]) == 1 and fac_F8[1][0][1] == 1)

def red_F(expr):
    _, r = sp.div(sp.expand(expr), F8, m_sym, domain='ZZ')
    return sp.expand(r)

def build_rhs_pair_sym(alpha, beta, c, d, w, p1, p2, v1, v2):
    rhs = []
    pairs = [(a, b) for a in range(4) for b in range(4) if (a < b if p1 == p2 else a != b)]
    for row_idx in range(w + 1):
        ub = alpha - 1 - w + row_idx
        vb = beta - 1 - row_idx
        val = sp.Integer(0)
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
            val += v1[a] * v2[b] * K_sym(*args)
        rhs.append(red_F(-val))
    return rhs

print("\n=== 2. Build M_1 .. M_8 for 8x8 (alpha=beta=8, c=d=7) ===")
Ms = {k: build_Mk(8, 8, 7, 7, k) for k in range(1, 9)}

all_exc_primes = {11, 13, 17, 19, 23, 29, 181, 14519, 922309}

def minor_gcd_res(M, row_tuples, col_idx):
    g = 0
    for rows in row_tuples:
        det_r = red_F(M[list(rows), list(col_idx)].det())
        if det_r != 0:
            r = abs(int(sp.resultant(det_r, F8, m_sym)))
            g = gcd(g, r)
    return g

print("\n=== 3. Exact Resultant / Minor-GCD Table with F_8(m) ===")
g1 = minor_gcd_res(Ms[1], [(0, 1)], (2, 3))
print(f"  M1[:,C,D] (2x2): {factor_int_str(g1)}")
g2 = 0
for cols in combinations(range(4), 3):
    det_c = red_F(Ms[2][:, list(cols)].det())
    if det_c != 0:
        g2 = gcd(g2, abs(int(sp.resultant(det_c, F8, m_sym))))
print(f"  M2 (3x4, 3x3 gcd): {factor_int_str(g2)}")
g3 = minor_gcd_res(Ms[3], [(0, 1, 2, 3)], (0, 1, 2, 3))
print(f"  M3 (4x4, det): {factor_int_str(g3)}")
g4 = minor_gcd_res(Ms[4], list(combinations(range(5), 4)), (0, 1, 2, 3))
print(f"  M4 (5x4, 4x4 gcd): {factor_int_str(g4)}")
# For M5 (6x4), use 3 well-spaced 4x4 minors (all 15 is also fast!)
g5 = minor_gcd_res(Ms[5], [(0,1,2,3), (1,2,3,4), (2,3,4,5), (0,1,4,5)], (0, 1, 2, 3))
print(f"  M5 (6x4, 4-minor gcd): {factor_int_str(g5)}")
# For M6 (7x4), sample 4 minors
g6 = minor_gcd_res(Ms[6], [(0,1,2,3), (1,2,3,4), (2,3,4,5), (3,4,5,6)], (0, 1, 2, 3))
print(f"  M6 (7x4, 4-minor gcd): {factor_int_str(g6)}")
# For M7 (8x4), sample 4 minors
g7 = minor_gcd_res(Ms[7], [(0,1,2,3), (2,3,4,5), (4,5,6,7), (0,2,5,7)], (0, 1, 2, 3))
print(f"  M7 (8x4, 4-minor gcd): {factor_int_str(g7)}")
# M8[:, A^c, B^c] (9x2)
g8 = minor_gcd_res(Ms[8], [(0,1), (1,2), (2,3), (3,4), (4,5), (5,6), (6,7), (7,8)], (0, 1))
print(f"  M8[:,Ac,Bc] (9x2, 2x2 gcd): {factor_int_str(g8)}")

for gval in (g1, g2, g3, g4, g5, g6, g7, g8):
    if gval > 1:
        for p in sp.factorint(gval):
            if p >= 11:
                all_exc_primes.add(p)

print("\n=== 4. Symbolic M_2 -> M_4 Obstruction over Q[m]/(F_8(m)) ===")
v2_raw = []
for j in range(4):
    cols = [i for i in range(4) if i != j]
    det_j = red_F(Ms[2][:, cols].det())
    v2_raw.append(red_F(((-1)**j) * det_j))

all_c = []
for e in v2_raw:
    all_c.extend(abs(int(c)) for c in sp.Poly(e, m_sym, domain=sp.ZZ).all_coeffs())
g_v2 = 0
for c in all_c:
    g_v2 = gcd(g_v2, c)
v2_prim = [sp.expand(e / g_v2) for e in v2_raw]
print(f"  M2 nullspace integer content gcd = {g_v2} [{factor_int_str(g_v2)}]")
chk = [red_F(sum(Ms[2][r, c] * v2_prim[c] for c in range(4))) for r in range(3)]
print(f"  Verify M2 * v2_prim mod F8 = {chk}")

# Check ratio e2D / e2C mod F8
e2C_p = sp.Poly(v2_prim[2], m_sym, domain='QQ')
F8_p = sp.Poly(F8, m_sym, domain='QQ')
inv_e2C = sp.invert(e2C_p, F8_p)
_, ratio_DC = sp.div(sp.expand(v2_prim[3] * inv_e2C.as_expr()), F8, m_sym, domain='QQ')
print(f"  e2D / e2C mod F8 = {ratio_DC}")

rhs4_sym = build_rhs_pair_sym(8, 8, 7, 7, 4, 2, 2, v2_prim, v2_prim)
M4_aug = sp.Matrix([[red_F(Ms[4][r, c]) for c in range(4)] + [rhs4_sym[r]] for r in range(5)])
det_aug = red_F(M4_aug.det())
print(f"  det([M4 | rhs4]) mod F8 == 0? {det_aug == 0}")
if det_aug != 0:
    R_aug = abs(int(sp.resultant(det_aug, F8, m_sym)))
    print(f"  Res(det([M4 | rhs4]), F8) = {factor_int_str(R_aug)}")
    for p in sp.factorint(R_aug):
        if p >= 11:
            all_exc_primes.add(p)

print(f"\n=== 5. Check ALL {len(all_exc_primes)} primes >= 11: {sorted(all_exc_primes)} ===")
for q in sorted(all_exc_primes):
    roots = find_roots_mod(F8, q)
    if not roots:
        print(f"  q={q}: NO roots of F8(m) mod {q} (vacuously CLOSED)")
        continue
    print(f"  q={q}: roots={roots}")
    for mv in roots:
        rks = {}
        nss = {}
        for k in (1, 2, 3, 4, 5, 6, 7, 8):
            cols = (2, 3) if k == 1 else ((0, 1) if k == 8 else (0, 1, 2, 3))
            mat = [[poly_eval_mod(Ms[k][r, c], mv, q) for c in cols] for r in range(k + 1)]
            rk, ns = rref_rank(mat, q)
            rks[k] = rk
            nss[k] = ns
        msg = f"    m={mv}: rk(M1CD,M2,M3,M4,M5,M6,M7,M8AB)=({rks[1]},{rks[2]},{rks[3]},{rks[4]},{rks[5]},{rks[6]},{rks[7]},{rks[8]})"
        if rks[2] == 3:
            m4 = [[poly_eval_mod(Ms[4][r, c], mv, q) for c in range(4)] for r in range(5)]
            rhs4 = build_rhs_pair_mod(8, 8, 7, 7, 4, 2, 2, nss[2][0], nss[2][0], mv, q)
            rk4_aug, _ = rref_rank([m4[i] + [rhs4[i]] for i in range(5)], q)
            msg += f" | M2->M4: {rk4_aug}/{rks[4]}"
        if rks[3] == 3:
            m6 = [[poly_eval_mod(Ms[6][r, c], mv, q) for c in range(4)] for r in range(7)]
            rhs6 = build_rhs_pair_mod(8, 8, 7, 7, 6, 3, 3, nss[3][0], nss[3][0], mv, q)
            rk6_aug, _ = rref_rank([m6[i] + [rhs6[i]] for i in range(7)], q)
            msg += f" | M3->M6: {rk6_aug}/{rks[6]}"
        print(msg)
