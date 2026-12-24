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

def build_rhs_pair(alpha, beta, c, d, w, p1, p2, v1, v2, mv, q):
    # w = p1 + p2, distinct factor indices (a, b) with a < b if p1 == p2 else a != b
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

# Wait: verify the sign convention for f_{A^c}(X) f_{B^c}(Y) f_C(X+Y) f_D(X+mY) on (alpha, beta, c, d) = (7, 7, 6, 6):
# Note: in M_k, [e_k(A^c), e_k(B^c), e_k(C), e_k(D)] is multiplied by K(ub+k, vb, c, d), etc.
# Every e_r carries (-1)^r, so a product e_r e_s carries (-1)^{r+s} = (-1)^w, identical to the linear term (-1)^w e_w!
# Check the exact pairing with a quick 2x2 algebraic sanity check on f_{A^c} = X^2 - e1 X + e2, etc.
q = 479
for mv in (112, 278):
    print(f"=== FULL CLOSURE CHECK: q={q}, m={mv} ===")
    M2 = build_Mk(7, 7, 6, 6, 2)
    M3 = build_Mk(7, 7, 6, 6, 3)
    M4 = build_Mk(7, 7, 6, 6, 4)
    M5 = build_Mk(7, 7, 6, 6, 5)
    M6 = build_Mk(7, 7, 6, 6, 6)
    M7 = build_Mk(7, 7, 6, 6, 7)

    rk2, ns2 = rref_rank([[poly_eval_mod(M2[r,c], mv, q) for c in range(4)] for r in range(3)], q)
    rk3, ns3 = rref_rank([[poly_eval_mod(M3[r,c], mv, q) for c in range(4)] for r in range(4)], q)
    M4m = [[poly_eval_mod(M4[r,c], mv, q) for c in range(4)] for r in range(5)]
    M6m = [[poly_eval_mod(M6[r,c], mv, q) for c in range(4)] for r in range(7)]
    rk4, _ = rref_rank(M4m, q)
    rk5, _ = rref_rank([[poly_eval_mod(M5[r,c], mv, q) for c in range(4)] for r in range(6)], q)
    rk6, _ = rref_rank(M6m, q)
    rk7, _ = rref_rank([[poly_eval_mod(M7[r,c], mv, q) for c in range(2)] for r in range(8)], q)

    v2, v3 = ns2[0], ns3[0]
    rhs4 = build_rhs_pair(7, 7, 6, 6, 4, 2, 2, v2, v2, mv, q)
    rk4_aug, _ = rref_rank([M4m[i] + [rhs4[i]] for i in range(5)], q)
    print(f"  Step 1 (M2->M4): rk(M2)={rk2}/4, v2={v2}; rk(M4)={rk4}/4, rk([M4|rhs4])={rk4_aug}/5")
    print(f"    => rhs4 in col(M4)? {rk4_aug == rk4}  ==> IF False, FORCES t=0 => e_2=0 AND e_4=0!")

    rhs6 = build_rhs_pair(7, 7, 6, 6, 6, 3, 3, v3, v3, mv, q)
    rk6_aug, _ = rref_rank([M6m[i] + [rhs6[i]] for i in range(7)], q)
    print(f"  Step 2 (M3->M6, given e1=e2=e4=0): rk(M3)={rk3}/4, v3={v3}; rk(M6)={rk6}/4, rk([M6|rhs6])={rk6_aug}/5")
    print(f"    => rhs6 in col(M6)? {rk6_aug == rk6}  ==> IF False, FORCES s=0 => e_3=0 AND e_6=0!")
    print(f"  Step 3 (M5, M7 given e1=e2=e3=e4=e6=0): rk(M5)={rk5}/4 => e_5=0; rk(M7[:,A,B])={rk7}/2 => e_7(A^c)=e_7(B^c)=0 => (0,0) uncovered!")
