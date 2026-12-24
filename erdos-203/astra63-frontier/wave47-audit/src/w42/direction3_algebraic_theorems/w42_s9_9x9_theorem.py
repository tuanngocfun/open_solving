import math
from itertools import combinations
import sympy as sp

m = sp.Symbol('m')

def K_sym(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot += sp.binomial(cp, c1) * sp.binomial(dp, s) * (m ** s)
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

def poly_eval_mod(poly_coeffs, val, q):
    res = 0
    for c in poly_coeffs:
        res = (res * val + c) % q
    return res

def to_coeffs(expr):
    p = sp.Poly(expr, m, domain=sp.ZZ)
    return [int(c) for c in p.all_coeffs()]

def matrix_rank_mod(M_coeffs, val, q):
    rows = len(M_coeffs)
    cols = len(M_coeffs[0])
    mat = [[poly_eval_mod(M_coeffs[r][c], val, q) for c in range(cols)] for r in range(rows)]
    rank = 0
    for col in range(cols):
        piv = None
        for r in range(rank, rows):
            if mat[r][col] % q != 0:
                piv = r
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col], q - 2, q)
        for c in range(col, cols):
            mat[rank][c] = (mat[rank][c] * inv) % q
        for r in range(rows):
            if r != rank and mat[r][col] != 0:
                factor = mat[r][col]
                for c in range(col, cols):
                    mat[r][c] = (mat[r][c] - factor * mat[rank][c]) % q
        rank += 1
    return rank

def poly_roots_mod_p(coeffs, p):
    # Use SymPy's fast factor_list over GF(p) to find linear roots even for huge primes p!
    poly = sp.Poly(coeffs, m, modulus=p)
    roots = []
    for fac, exp in poly.factor_list()[1]:
        if fac.degree() == 1:
            fc = fac.all_coeffs()
            # fc[0]*m + fc[1] = 0 mod p
            a = int(fc[0]) % p
            b = int(fc[1]) % p
            r = (-b * pow(a, -1, p)) % p
            roots.append(r)
    return sorted(roots)

print("=== TASK 1: H_9(m), IRREDUCIBILITY, AND LEGENDRE IDENTITY ===")
H9 = sum((sp.binomial(8, j) ** 2) * (m ** j) for j in range(9))
H9 = sp.expand(H9)
K88 = K_sym(8, 8, 8, 8)
print("H9(m) =", H9)
print("H9 - K(8,8,8,8) =", sp.expand(H9 - K88))
fl = sp.factor_list(H9)
print("Factor list over Q:", fl)
print("Irreducible over Q?:", len(fl[1]) == 1 and fl[1][0][1] == 1 and sp.degree(fl[1][0][0], m) == 8)

# Legendre identity: (1-m)^8 * P_8((1+m)/(1-m))
leg_rhs = sp.expand((1 - m)**8 * sp.legendre(8, (1 + m) / (1 - m)))
print("(1-m)^8 * P_8((1+m)/(1-m)) - H9(m) =", sp.simplify(leg_rhs - H9))
print("H9(0) =", H9.subs(m, 0))
print("H9(1) =", H9.subs(m, 1), "=", sp.factorint(int(H9.subs(m, 1))))
print("H9(-1) =", H9.subs(m, -1), "=", sp.factorint(abs(int(H9.subs(m, -1)))))

print("\n=== TASK 2: EXACT RESULTANTS FOR M_1, M_3, M_5, M_7, M_9 ===")
alpha, beta, c, d = 9, 9, 8, 8
M1 = build_Mk(alpha, beta, c, d, 1)
M3 = build_Mk(alpha, beta, c, d, 3)
M5 = build_Mk(alpha, beta, c, d, 5)
M7 = build_Mk(alpha, beta, c, d, 7)
M9 = build_Mk(alpha, beta, c, d, 9)
print(f"Shapes: M1={M1.shape}, M3={M3.shape}, M5={M5.shape}, M7={M7.shape}, M9={M9.shape}")

# Verify M9 boundary rows t=0 and t=9
print("M9 row 0 mod H9:", [sp.rem(M9[0, j], H9, m) for j in range(4)])
print("M9 row 9 mod H9:", [sp.rem(M9[9, j], H9, m) for j in range(4)])

# Use Poly(..., domain=ZZ) for fast exact resultants
H9_p = sp.Poly(H9, m, domain=sp.ZZ)

# M1[:, C, D]
det1 = sp.Poly(M1[:, 2:4].det(), m, domain=sp.ZZ)
res1 = abs(int(sp.resultant(det1, H9_p)))
fac1 = sp.factorint(res1)
print(f"\nM_1[:,C,D] (2x2): deg(det)={det1.degree()}")
print(f"  Res = {res1}")
print(f"  Fac = {fac1}")

# M3 (4x4)
det3 = sp.Poly(M3.det(), m, domain=sp.ZZ)
res3 = abs(int(sp.resultant(det3, H9_p)))
fac3 = sp.factorint(res3)
print(f"\nM_3 (4x4): deg(det)={det3.degree()}")
print(f"  Res = {res3}")
print(f"  Fac = {fac3}")

# Helper for GCD of minor resultants over ZZ
def minor_res_gcd(M_sub, k_size, name):
    rows = M_sub.rows
    all_idxs = list(combinations(range(rows), k_size))
    print(f"\n{name} ({rows}x{k_size}): {len(all_idxs)} minors")
    g = 0
    # Sample well-spread minors first to drop g rapidly
    sample_order = all_idxs
    for count, idxs in enumerate(sample_order):
        mv = sp.Poly(M_sub[list(idxs), :].det(), m, domain=sp.ZZ)
        if mv.is_zero:
            continue
        rv = abs(int(sp.resultant(mv, H9_p)))
        g = math.gcd(g, rv)
        if g == 1:
            print(f"  Hit gcd=1 after {count+1} minors!")
            break
    fac_g = sp.factorint(g) if g > 1 else {}
    print(f"  gcd Res = {g}")
    print(f"  Fac     = {fac_g}")
    return g, fac_g

g5, fac5 = minor_res_gcd(M5, 4, "M_5 (6x4)")
g7, fac7 = minor_res_gcd(M7, 4, "M_7 (8x4)")
g9, fac9 = minor_res_gcd(M9[1:9, 0:2], 2, "M_9[1:9,A^c,B^c] (8x2)")

print("\n=== TASK 3: FILTER ALL RESULTANT PRIMES p >= 11 WITH H_9 ROOTS IN GF(p) ===")
all_res_primes = sorted(set(p for f in (fac1, fac3, fac5, fac7, fac9) for p in f if p >= 11))
print(f"All distinct resultant primes p >= 11 ({len(all_res_primes)}): {all_res_primes}")

H9_coeffs = to_coeffs(H9)
M1_CD_c = [[to_coeffs(M1[r, c]) for c in range(2, 4)] for r in range(M1.rows)]
M3_c = [[to_coeffs(M3[r, c]) for c in range(4)] for r in range(M3.rows)]
M5_c = [[to_coeffs(M5[r, c]) for c in range(4)] for r in range(M5.rows)]
M7_c = [[to_coeffs(M7[r, c]) for c in range(4)] for r in range(M7.rows)]
M9_AB_c = [[to_coeffs(M9[r, c]) for c in range(0, 2)] for r in range(1, 9)]

def which_matrices(p):
    tags = []
    if p in fac1: tags.append("M1")
    if p in fac3: tags.append("M3")
    if p in fac5: tags.append("M5")
    if p in fac7: tags.append("M7")
    if p in fac9: tags.append("M9")
    return tags

surviving = []
for p in all_res_primes:
    roots = poly_roots_mod_p(H9_coeffs, p)
    tags = which_matrices(p)
    if roots:
        print(f"  p={p} (in {tags}): {len(roots)} root(s) = {roots}")
        for r in roots:
            rk1 = matrix_rank_mod(M1_CD_c, r, p)
            rk3 = matrix_rank_mod(M3_c, r, p)
            rk5 = matrix_rank_mod(M5_c, r, p)
            rk7 = matrix_rank_mod(M7_c, r, p)
            rk9 = matrix_rank_mod(M9_AB_c, r, p)
            drop = (rk1 < 2 or rk3 < 4 or rk5 < 4 or rk7 < 4 or rk9 < 2)
            mark = " *** DROP ***" if drop else " (FULL)"
            print(f"    m={r}: rks=({rk1}/2, {rk3}/4, {rk5}/4, {rk7}/4, {rk9}/2){mark}")
            if drop:
                surviving.append((p, r, (rk1, rk3, rk5, rk7, rk9)))
    else:
        print(f"  p={p} (in {tags}): NO roots in GF({p})")

print(f"\nTotal surviving (p, m) rank-drop exceptions with p >= 11: {len(surviving)}")
for item in surviving:
    print(" ", item)
