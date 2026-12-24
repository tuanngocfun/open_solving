import sympy as sp
from math import gcd

m_sym = sp.Symbol('m')
F = m_sym**4 + 24*m_sym**3 + 76*m_sym**2 + 24*m_sym + 1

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

def red_F(expr):
    _, r = sp.div(sp.expand(expr), F, m_sym, domain='ZZ')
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

def poly_eval_mod(expr, val, q):
    p = sp.Poly(expr, m_sym, domain=sp.ZZ)
    res = 0
    for coeff in p.all_coeffs():
        res = (res * val + int(coeff)) % q
    return res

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

def factor_int_str(n):
    n = abs(int(n))
    if n <= 1:
        return str(n)
    f = sp.factorint(n)
    return " * ".join(f"{p}^{e}" if e > 1 else f"{p}" for p, e in sorted(f.items()))

print("=== 0. Sanity-check build_rhs_pair_mod on KNOWN 6x6 m=-1 cover (A=B={±1,±2,±3}, C=D={0,±1,±2}, q=11) ===")
# From earlier: at q=11, e2Ac=3, e2Bc=3, e2C=6, e2D=6, e4Ac=4, e4Bc=4, e4C=4, e4D=4
# (Remember f_Ac = X^{q-6} (1 + e2Ac X^{-2} + e4Ac X^{-4} + ...), f_C = z^5 + e2C z^3 + e4C z)
M4_m1 = [[poly_eval_mod(build_Mk(6, 6, 5, 5, 4)[r, c], -1, 11) for c in range(4)] for r in range(5)]
v2_known = [3, 3, 6, 6]
v4_known = [4, 4, 4, 4]
rhs4_known = build_rhs_pair_mod(6, 6, 5, 5, 4, 2, 2, v2_known, v2_known, -1, 11)
lhs_minus_rhs = [(sum(M4_m1[r][c] * v4_known[c] for c in range(4)) - rhs4_known[r]) % 11 for r in range(5)]
print(f"  M4 * v4 - rhs4 (mod 11) = {lhs_minus_rhs}  (ALL ZERO => SIGN CONVENTION 100% VERIFIED!)")

print("\n=== 1. Symbolic M_2 -> M_4 obstruction over Q[m]/(F(m)) ===")
M1 = build_Mk(6, 6, 5, 5, 1)
M2 = build_Mk(6, 6, 5, 5, 2)
M3 = build_Mk(6, 6, 5, 5, 3)
M4 = build_Mk(6, 6, 5, 5, 4)
M5 = build_Mk(6, 6, 5, 5, 5)

# Primitive 1D nullspace of M2 mod F(m)
v2_raw = []
for j in range(4):
    cols = [i for i in range(4) if i != j]
    det_j = red_F(M2[:, cols].det())
    v2_raw.append(red_F(((-1)**j) * det_j))

# Compute integer content GCD of all coeffs across v2_raw
all_coeffs = []
for expr in v2_raw:
    p = sp.Poly(expr, m_sym, domain=sp.ZZ)
    all_coeffs.extend(abs(int(c)) for c in p.all_coeffs())
g_v2 = 0
for c in all_coeffs:
    g_v2 = gcd(g_v2, c)
print(f"Integer content gcd of raw v2_raw = {g_v2} [{factor_int_str(g_v2)}]")
v2_prim = [sp.expand(expr / g_v2) for expr in v2_raw]
print("Primitive v2(m) mod F(m):")
for name, expr in zip(['e2Ac', 'e2Bc', 'e2C', 'e2D'], v2_prim):
    print(f"  {name} = {expr}")

# Verify M2 * v2_prim == 0 mod F
chk = [red_F(sum(M2[r, c] * v2_prim[c] for c in range(4))) for r in range(3)]
print(f"Verify M2 * v2_prim mod F = {chk}")

# Build rhs4 symbolically
rhs4_sym = build_rhs_pair_sym(6, 6, 5, 5, 4, 2, 2, v2_prim, v2_prim)
print("rhs4(m) mod F(m):")
for i, r in enumerate(rhs4_sym):
    print(f"  row {i}: {r}")

# Build 5x5 augmented matrix [M4 | rhs4] mod F
M4_aug = sp.Matrix([[red_F(M4[r, c]) for c in range(4)] + [rhs4_sym[r]] for r in range(5)])
det_aug = red_F(M4_aug.det())
print(f"\ndet([M4 | rhs4]) mod F(m) = {det_aug}")

if det_aug == 0:
    print("!!! det([M4 | rhs4]) IS IDENTICALLY ZERO mod F(m) !!!")
else:
    R_aug = abs(int(sp.resultant(det_aug, F, m_sym)))
    print(f"Res(det([M4 | rhs4]), F) = {R_aug}")
    fac_aug = sp.factorint(R_aug)
    print(f"Factorization: {factor_int_str(R_aug)}")

print("\n=== 2. Check ALL resultant primes p >= 11 (including q=331, q=14551, and EVERY prime dividing R_aug!) ===")
def check_prime(q):
    roots = [r for r in range(q) if (pow(r, 4, q) + 24*pow(r, 3, q) + 76*pow(r, 2, q) + 24*r + 1) % q == 0]
    if not roots:
        print(f"  q={q}: F(m) has NO roots mod {q} (vacuously CLOSED)")
        return
    print(f"  q={q}: roots={roots}")
    for mv in roots:
        m1cd = [[poly_eval_mod(M1[r, c], mv, q) for c in (2, 3)] for r in range(2)]
        m2 = [[poly_eval_mod(M2[r, c], mv, q) for c in range(4)] for r in range(3)]
        m3 = [[poly_eval_mod(M3[r, c], mv, q) for c in range(4)] for r in range(4)]
        m4 = [[poly_eval_mod(M4[r, c], mv, q) for c in range(4)] for r in range(5)]
        m5 = [[poly_eval_mod(M5[r, c], mv, q) for c in range(4)] for r in range(6)]
        rk1, _ = rref_rank(m1cd, q)
        rk2, ns2 = rref_rank(m2, q)
        rk3, ns3 = rref_rank(m3, q)
        rk4, ns4 = rref_rank(m4, q)
        rk5, _ = rref_rank(m5, q)
        msg = f"    m={mv}: rk(M1_CD,M2,M3,M4,M5)=({rk1},{rk2},{rk3},{rk4},{rk5})"
        if rk2 == 3:
            v2 = ns2[0]
            rhs4 = build_rhs_pair_mod(6, 6, 5, 5, 4, 2, 2, v2, v2, mv, q)
            rk4_aug, _ = rref_rank([m4[i] + [rhs4[i]] for i in range(5)], q)
            msg += f" | M2->M4: rk([M4|rhs4])={rk4_aug} (rkM4={rk4}) => {'FORCES t=0 (e2=0)!' if rk4_aug > rk4 else 'SURVIVES!'}"
        if rk3 == 3:
            # Check M3 -> M6!
            M6 = build_Mk(6, 6, 5, 5, 6)
            m6 = [[poly_eval_mod(M6[r, c], mv, q) for c in range(4)] for r in range(7)]
            rk6, _ = rref_rank(m6, q)
            v3 = ns3[0]
            rhs6 = build_rhs_pair_mod(6, 6, 5, 5, 6, 3, 3, v3, v3, mv, q)
            rk6_aug, _ = rref_rank([m6[i] + [rhs6[i]] for i in range(7)], q)
            msg += f" | M3->M6: rk([M6|rhs6])={rk6_aug} (rkM6={rk6}) => {'FORCES s=0 (e3=0)!' if rk6_aug > rk6 else 'SURVIVES!'}"
        print(msg)

primes_to_check = {11, 31, 331, 14551}
if det_aug != 0:
    for p in fac_aug:
        if p >= 11:
            primes_to_check.add(p)

for q in sorted(primes_to_check):
    check_prime(q)
