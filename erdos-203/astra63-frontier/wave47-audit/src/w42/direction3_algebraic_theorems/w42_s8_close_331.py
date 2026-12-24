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
        rk += 1
    return rk

M6 = build_Mk(6, 6, 5, 5, 6)
q = 331
for mv in (34, 185):
    m6_ab = [[poly_eval_mod(M6[r, c], mv, q) for c in (0, 1)] for r in range(7)]
    rk = rref_rank(m6_ab, q)
    print(f"q={q}, m={mv}: rk(M6[:, A^c, B^c]) = {rk}/2  (M6 shape 7x2)")
    if rk == 2:
        print(f"  => Forces e6(A^c)=e6(B^c)=0 => e6(A)=e6(B)=0 => f_A(z)=z^2(z^4+e4(A)) DOUBLE ROOT AT 0 => NO COVER!")
