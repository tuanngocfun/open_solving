import sympy as sp

m = sp.Symbol('m')

def K_mod(u, v, cp, dp, m_val, q):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return 0
    tot = 0
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            term = (sp.binomial(cp, c1) * sp.binomial(dp, s)) % q
            term = (int(term) * pow(m_val, s, q)) % q
            tot = (tot + term) % q
    return tot

def build_Mk_mod(alpha, beta, c, d, k, m_val, q):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_mod(ub + k, vb, c, d, m_val, q),
            K_mod(ub, vb + k, c, d, m_val, q),
            K_mod(ub, vb, c - k, d, m_val, q),
            K_mod(ub, vb, c, d - k, m_val, q),
        ])
    return rows

def rank_and_nullspace_mod(mat_in, q):
    rows = len(mat_in)
    cols = len(mat_in[0])
    mat = [row[:] for row in mat_in]
    piv_cols = []
    r_idx = 0
    for c_idx in range(cols):
        piv = None
        for r in range(r_idx, rows):
            if mat[r][c_idx] % q != 0:
                piv = r
                break
        if piv is None:
            continue
        mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv = pow(mat[r_idx][c_idx], q - 2, q)
        for c in range(c_idx, cols):
            mat[r_idx][c] = (mat[r_idx][c] * inv) % q
        for r in range(rows):
            if r != r_idx and mat[r][c_idx] != 0:
                fac = mat[r][c_idx]
                for c in range(c_idx, cols):
                    mat[r][c] = (mat[r][c] - fac * mat[r_idx][c]) % q
        piv_cols.append(c_idx)
        r_idx += 1
    rank = r_idx
    free_cols = [c for c in range(cols) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        vec = [0] * cols
        vec[fc] = 1
        for i, pc in enumerate(piv_cols):
            vec[pc] = (-mat[i][fc]) % q
        basis.append(vec)
    return rank, basis

def build_rhs_quad(alpha, beta, c, d, j, v, m_val, q):
    # For k = 2*j, computes the quadratic cross-term vector from e_j = lambda * v
    # Sum over all tuples (r, s, ii, jj) in {0, j}^4 with r + s + ii + jj == 2*j
    k = 2 * j
    tuples = []
    for r in (0, j):
        for s in (0, j):
            for ii in (0, j):
                for jj in (0, j):
                    if r + s + ii + jj == k:
                        tuples.append((r, s, ii, jj))
    rhs = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        val = 0
        for (r, s, ii, jj) in tuples:
            coef = 1
            if r == j: coef = (coef * v[0]) % q
            if s == j: coef = (coef * v[1]) % q
            if ii == j: coef = (coef * v[2]) % q
            if jj == j: coef = (coef * v[3]) % q
            kval = K_mod(ub + r, vb + s, c - ii, d - jj, m_val, q)
            val = (val + coef * kval) % q
        rhs.append(val)
    return rhs

q = 945431
alpha, beta, c, d = 9, 9, 8, 8
roots = [114726, 718340]
print(f"Reciprocal check: 114726 * 718340 mod {q} = {(114726 * 718340) % q}")

for m_val in roots:
    print(f"\n=== CLOSURE FOR q = {q}, m = {m_val} ===")
    M1 = build_Mk_mod(alpha, beta, c, d, 1, m_val, q)
    M1_CD = [[row[2], row[3]] for row in M1]
    rk1, _ = rank_and_nullspace_mod(M1_CD, q)
    print(f"  rk(M_1[:,C,D]) = {rk1}/2 -> forces e_1 = (0, 0, 0, 0)")

    # Step A: M_2 -> M_4
    M2 = build_Mk_mod(alpha, beta, c, d, 2, m_val, q)
    rk2, ns2 = rank_and_nullspace_mod(M2, q)
    print(f"  rk(M_2) = {rk2}/4, nullspace dim = {len(ns2)}")
    for idx, v2 in enumerate(ns2):
        print(f"    v2[{idx}] = {v2}")
    if rk2 == 3:
        v2 = ns2[0]
        M4 = build_Mk_mod(alpha, beta, c, d, 4, m_val, q)
        rhs4 = build_rhs_quad(alpha, beta, c, d, 2, v2, m_val, q)
        aug4 = [M4[i] + [rhs4[i]] for i in range(len(M4))]
        rk4, _ = rank_and_nullspace_mod(M4, q)
        rk4_aug, _ = rank_and_nullspace_mod(aug4, q)
        print(f"  M_4: rk(M_4) = {rk4}/4, rk([M_4 | rhs_4]) = {rk4_aug}/5")
        print(f"    rhs_4 = {rhs4}")
        if rk4_aug == 5:
            print("    ==> FORCES mu^2 = 0 => mu = 0 => e_2 = e_4 = (0, 0, 0, 0)!")

    # Step B: M_3 -> M_6 (now e_1 = e_2 = e_4 = 0!)
    M3 = build_Mk_mod(alpha, beta, c, d, 3, m_val, q)
    rk3, ns3 = rank_and_nullspace_mod(M3, q)
    print(f"  rk(M_3) = {rk3}/4, nullspace dim = {len(ns3)}")
    for idx, v3 in enumerate(ns3):
        print(f"    v3[{idx}] = {v3}")
    if rk3 == 3:
        v3 = ns3[0]
        M6 = build_Mk_mod(alpha, beta, c, d, 6, m_val, q)
        rhs6 = build_rhs_quad(alpha, beta, c, d, 3, v3, m_val, q)
        aug6 = [M6[i] + [rhs6[i]] for i in range(len(M6))]
        rk6, _ = rank_and_nullspace_mod(M6, q)
        rk6_aug, _ = rank_and_nullspace_mod(aug6, q)
        print(f"  M_6: rk(M_6) = {rk6}/4, rk([M_6 | rhs_6]) = {rk6_aug}/5")
        print(f"    rhs_6 = {rhs6}")
        if rk6_aug == 5:
            print("    ==> FORCES lambda^2 = 0 => lambda = 0 => e_3 = e_6 = (0, 0, 0, 0)!")

    # Step C: Verify M_5, M_7, M_9[:,A^c,B^c] full rank
    M5 = build_Mk_mod(alpha, beta, c, d, 5, m_val, q)
    M7 = build_Mk_mod(alpha, beta, c, d, 7, m_val, q)
    M9 = build_Mk_mod(alpha, beta, c, d, 9, m_val, q)
    M9_AB = [[row[0], row[1]] for row in M9[1:9]]
    rk5, _ = rank_and_nullspace_mod(M5, q)
    rk7, _ = rank_and_nullspace_mod(M7, q)
    rk9, _ = rank_and_nullspace_mod(M9_AB, q)
    print(f"  Remaining odd ranks: rk(M_5)={rk5}/4, rk(M_7)={rk7}/4, rk(M_9_AB)={rk9}/2")
    if rk1 == 2 and rk2 == 3 and rk4_aug == 5 and rk3 == 3 and rk6_aug == 5 and rk5 == 4 and rk7 == 4 and rk9 == 2:
        print(f"  *** UNCONDITIONALLY CLOSED: NO COVER for (q={q}, m={m_val})! ***")
