import sympy as sp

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

def poly_eval_mod(expr, val, q):
    p = sp.Poly(expr, m_sym, domain=sp.ZZ)
    res = 0
    for coeff in p.all_coeffs():
        res = (res * val + int(coeff)) % q
    return res

def rref_rank_and_solve(mat, p, rhs=None):
    aug = rhs is not None
    rows = [[v % p for v in r] + ([rhs[i] % p] if aug else []) for i, r in enumerate(mat)]
    nr, nc = len(rows), len(mat[0])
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
                rows[i] = [(rows[i][j] - f * rows[rk][j]) % p for j in range(len(rows[0]))]
        piv_cols.append(col)
        rk += 1
    if aug:
        consistent = all(rows[i][nc] == 0 for i in range(rk, nr))
        sol = None
        if consistent and rk == nc:
            sol = [0] * nc
            for r_idx, pc in enumerate(piv_cols):
                sol[pc] = rows[r_idx][nc]
        return rk, consistent, sol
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

def build_rhs_triple_mod(alpha, beta, c, d, w, p1, p2, p3, v1, v2, v3, mv, q):
    # p1 == p2 == p3 (e.g., 2, 2, 2 -> w=6), strictly distinct factor indices a < b < c
    rhs = []
    triples = [(a, b, f) for a in range(4) for b in range(a + 1, 4) for f in range(b + 1, 4)]
    for row_idx in range(w + 1):
        ub = alpha - 1 - w + row_idx
        vb = beta - 1 - row_idx
        val = 0
        for a, b, f in triples:
            args = [ub, vb, c, d]
            for idx, pk in ((a, p1), (b, p2), (f, p3)):
                if idx == 0: args[0] += pk
                elif idx == 1: args[1] += pk
                elif idx == 2: args[2] -= pk
                elif idx == 3: args[3] -= pk
            Kval = poly_eval_mod(K_sym(*args), mv, q)
            val = (val + v1[a] * v2[b] * v3[f] * Kval) % q
        rhs.append((-val) % q)
    return rhs

Ms = {k: build_Mk(8, 8, 7, 7, k) for k in (2, 4, 6, 8)}

print("=== 1. Close q=29, m in {4, 22} via M_4 -> M_8 ===")
q = 29
for mv in (4, 22):
    m4 = [[poly_eval_mod(Ms[4][r, c], mv, q) for c in range(4)] for r in range(5)]
    rk4, ns4 = rref_rank_and_solve(m4, q)
    v4 = ns4[0]
    m8_ab = [[poly_eval_mod(Ms[8][r, c], mv, q) for c in (0, 1)] for r in range(9)]
    rhs8 = build_rhs_pair_mod(8, 8, 7, 7, 8, 4, 4, v4, v4, mv, q)
    rk8, cons, _ = rref_rank_and_solve(m8_ab, q, rhs=rhs8)
    print(f"  q=29, m={mv}: rk(M4)={rk4}/4, v4={v4}; rk(M8[:,Ac,Bc])={rk8}/2, consistent(M8*v8 = s^2*rhs8)? {cons}")
    if not cons:
        print(f"    => FORCES s=0 => e4=0 => f_C(z) = z^7 => NO COVER!")

print("\n=== 2. Close q=181, m in {55, 79} via (M_2, M_4) -> M_6 ===")
q = 181
for mv in (55, 79):
    m2 = [[poly_eval_mod(Ms[2][r, c], mv, q) for c in range(4)] for r in range(3)]
    m4 = [[poly_eval_mod(Ms[4][r, c], mv, q) for c in range(4)] for r in range(5)]
    m6 = [[poly_eval_mod(Ms[6][r, c], mv, q) for c in range(4)] for r in range(7)]
    rk2, ns2 = rref_rank_and_solve(m2, q)
    v2 = ns2[0]
    rhs4 = build_rhs_pair_mod(8, 8, 7, 7, 4, 2, 2, v2, v2, mv, q)
    rk4, cons4, v4 = rref_rank_and_solve(m4, q, rhs=rhs4)
    # Build total weight-6 RHS = rhs(v2, v4) + rhs(v2, v2, v2)
    r24 = build_rhs_pair_mod(8, 8, 7, 7, 6, 2, 4, v2, v4, mv, q)
    r222 = build_rhs_triple_mod(8, 8, 7, 7, 6, 2, 2, 2, v2, v2, v2, mv, q)
    rhs6 = [(r24[i] + r222[i]) % q for i in range(7)]
    rk6, cons6, v6 = rref_rank_and_solve(m6, q, rhs=rhs6)
    print(f"  q=181, m={mv}: rk(M2)={rk2}/4, v2={v2}; rk(M4)={rk4}/4, cons4={cons4}, v4={v4}; rk(M6)={rk6}/4, consistent(M6*v6 = t^3*rhs6)? {cons6}")
    if not cons6:
        print(f"    => FORCES t=0 => e2=e4=e6=0 => f_C(z) = z^7 => NO COVER!")
