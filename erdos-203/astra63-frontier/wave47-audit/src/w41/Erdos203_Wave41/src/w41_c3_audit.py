import math
from itertools import combinations
import sympy as sp

def need(cond, msg):
    if not cond:
        raise ValueError(msg)

m_sym = sp.Symbol('m')
x_sym = sp.Symbol('x')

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

def rref_mod(mat_int, p):
    rows = [[v % p for v in row] for row in mat_int]
    nrows, ncols = len(rows), len(rows[0])
    piv_cols = []
    r = 0
    for col in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if rows[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][col], p - 2, p)
        rows[r] = [(v * inv) % p for v in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p for j in range(ncols)]
        piv_cols.append(col)
        r += 1
    free_cols = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        v = [0] * ncols
        v[fc] = 1
        for r_idx, pc in enumerate(piv_cols):
            v[pc] = (-rows[r_idx][fc]) % p
        basis.append(v)
    return len(piv_cols), basis

def check_cover(A, B, C, D, mv, q):
    Cset = set(c % q for c in C)
    Dset = set(d % q for d in D)
    return sum(1 for a in A for b in B if ((a + b) % q in Cset) or ((a + mv * b) % q in Dset))

print("=== TASK 1A: Legendre Identity H_k(m) == (1-m)^{k-1} P_{k-1}((1+m)/(1-m)) for k=1..12 ===")
for k in range(1, 13):
    n = k - 1
    Hk = sp.expand(sum(sp.binomial(n, j)**2 * m_sym**j for j in range(n + 1)))
    Pk_expr = sp.legendre(n, (1 + m_sym) / (1 - m_sym))
    rhs = sp.expand(sp.cancel((1 - m_sym)**n * Pk_expr))
    diff = sp.expand(Hk - rhs)
    need(diff == 0, f"Legendre mismatch at k={k}: {diff}")
    # Also cross-check against K_sym(n, n, n, n)
    diff_K = sp.expand(Hk - K_sym(n, n, n, n))
    need(diff_K == 0, f"K_sym mismatch at k={k}: {diff_K}")
print("  PASS: Exact polynomial identity verified over Q[m] for ALL k = 1..12 (and matches K(k-1,k-1,k-1,k-1)).")

print("\n=== TASK 1B: Universal Even-k (m=-1) Explicit Cover & Distinctness (including 2r <= q <= 4r-3) ===")
fails_s9 = []
edge_s9 = []
for r in range(1, 7):
    k = 2 * r
    for q in sp.primerange(k, max(4 * r + 10, 40)):
        if q < k:
            continue
        A = [i % q for i in range(k)]
        B = [i % q for i in range(k)]
        C = [(2 * j + 1) % q for j in range(k - 1)]
        D = [(2 * j) % q for j in range(-(r - 1), r)]
        dist_ok = (len(set(A)) == k and len(set(B)) == k and len(set(C)) == k - 1 and len(set(D)) == k - 1)
        cov = check_cover(A, B, C, D, q - 1, q)
        if not dist_ok or cov != k * k:
            fails_s9.append((k, q, len(set(A)), len(set(C)), len(set(D)), cov))
        if q <= 4 * r - 3:
            edge_s9.append((k, q, dist_ok, cov == k * k))
print(f"  W41-S9 cover (A=B={{0..2r-1}}, C={{1,3..4r-3}}, D={{-(2r-2)..2r-2}} step 2): fails={fails_s9}")
print(f"  Edge cases 2r <= q <= 4r-3 checked: {len(edge_s9)}, all distinct+covered={all(x[2] and x[3] for x in edge_s9)}")
for ex in edge_s9[:8]:
    print(f"    k={ex[0]:2d}, q={ex[1]:2d}: distinct={ex[2]}, covered={ex[3]}")

# Also check W41-S7 symmetric cover: A=B={±(1+jd)} for j=0..r-1, C=D={jd} for j=-(r-1)..r-1, step d=1
fails_s7_sym = []
for r in range(1, 7):
    k = 2 * r
    for q in sp.primerange(k + 1, max(4 * r + 10, 40)):
        d = 1
        A = [((1 + j * d) % q) for j in range(r)] + [(-(1 + j * d) % q) for j in range(r)]
        C = [(j * d) % q for j in range(-(r - 1), r)]
        dist_ok = (len(set(A)) == k and len(set(C)) == k - 1)
        cov = check_cover(A, A, C, C, q - 1, q)
        if not dist_ok or cov != k * k:
            fails_s7_sym.append((k, q, len(set(A)), len(set(C)), cov))
print(f"  W41-S7 symmetric cover (A=B={{±1..±r}}, C=D={{-(r-1)..r-1}}): fails={fails_s7_sym}")

print("\n=== TASK 1C: General Odd-k Parity Theorem Bound (q >= k+2 vs q > 2k) ===")
# Check edge case: does k + 2 <= q <= 2k work for odd k?
# Note: in GF(q), if A is a subset of size q-k, then |A^c| = k.
# The identity f_A(X) f_{A^c}(X) = X^q - X holds in GF(q)[X] whenever A <= GF(q).
# Wait: comparing coeff of X^{q-1-w} gives e_w(A) + ... + (-1)^w e_w(A^c) = 0 for 1 <= w <= q-2 (so q >= k+2 suffices for ALL w <= k).
# And P(X,Y) = f_A(X) f_B(Y) prod_C (X+Y-c) prod_D (X+mY-d) has total deg 2(q-k) + 2(k-1) = 2q-2.
# Wait: reduction mod (X^q-X, Y^q-Y) drops degree by q-1 -> max reduced degree is q-1.
# For degree-drop w (target total degree 2q-2-w) to be immune to wrap-around: 2q-2-w > q-1 <=> q >= w+2.
# Wait: what about M_w row indices? ub = k-1-w+t, vb = k-1-t; for k <= q-2, 0 <= ub, vb?
# In P(X,Y) mod (X^q-X, Y^q-Y), the monomial X^i Y^j with 0<=i,j<=q-1 requires i+w <= q-1? NO, we take coeff of X^{q-1-k+t} Y^{q-1-t} in P BEFORE reducing, wait:
# X^q - X replaces X^q by X (degree 1), NOT by 0! So coeff of X^{q-1-k+t} Y^{q-1-t} in P matches coeff in Q(X,Y) ONLY if no term of total deg >= 2q-2-w+q-1 exists, which is impossible since max deg is 2q-2!
# Wait: check X^i Y^j with i >= q: coeff of X^{i} Y^{j} is Q_X(i-q, j), which ONLY hits X^{i-(q-1)} Y^j -> total deg drops by q-1.
# Check if H_k(m) even has roots for odd k in [k+2, 2k]:
for k in (3, 5, 7, 9):
    n = k - 1
    for q in sp.primerange(k + 2, 2 * k + 1):
        roots = [r for r in range(2, q) if sum(math.comb(n, j)**2 * pow(r, j, q) for j in range(n + 1)) % q == 0]
        if roots:
            print(f"  k={k}, q={q} (in [k+2, 2k]): H_{k} roots = {roots}")
            for mv in roots:
                for w in range(1, k + 1, 2):
                    Mw = build_Mk(k, k, k - 1, k - 1, w)
                    mat = [[poly_eval_mod(Mw[r, c], mv, q) for c in range(4)] for r in range(Mw.rows)]
                    if w == 1:
                        rk, _ = rref_mod([row[2:4] for row in mat], q)
                        print(f"    m={mv}, w=1: rk(CD)={rk}/2")
                    elif w == k:
                        rk, _ = rref_mod([row[0:2] for row in mat], q)
                        print(f"    m={mv}, w={w}: rk(AB)={rk}/2")
                    else:
                        rk, _ = rref_mod(mat, q)
                        print(f"    m={mv}, w={w}: rk={rk}/4")

print("\n=== TASK 2: Audit W41-S8 7x7 Resultants & Probe (q=479, m=112, 278) ===")
H7 = K_sym(6, 6, 6, 6)
print("  H7(m) =", H7)
print("  Irreducible over Q?:", len(sp.factor_list(H7)[1]) == 1 and sp.factor_list(H7)[1][0][1] == 1)

M7_mats = {w: build_Mk(7, 7, 6, 6, w) for w in range(1, 8)}
det_M1_CD = sp.expand(M7_mats[1][:, 2:4].det())
det_M3 = sp.expand(M7_mats[3].det())
r1 = abs(int(sp.resultant(det_M1_CD, H7, m_sym)))
r3 = abs(int(sp.resultant(det_M3, H7, m_sym)))
g5 = 0
for idxs in combinations(range(M7_mats[5].rows), 4):
    g5 = math.gcd(g5, abs(int(sp.resultant(M7_mats[5][list(idxs), :].det(), H7, m_sym))))
g7 = 0
for idxs in combinations(range(1, 7), 2):
    g7 = math.gcd(g7, abs(int(sp.resultant(M7_mats[7][list(idxs), 0:2].det(), H7, m_sym))))

print(f"  Res(det M1[:,C,D], H7) = {r1} = {sp.factorint(r1)}")
print(f"  Res(det M3, H7)        = {r3} = {sp.factorint(r3)}")
print(f"  gcd Res(M5 4x4, H7)    = {g5} = {sp.factorint(g5)}")
print(f"  gcd Res(M7 2x2, H7)    = {g7} = {sp.factorint(g7)}")

# Check roots of H7 mod 316637
roots_316637 = [r for r in range(316637) if poly_eval_mod(H7, r, 316637) == 0]
print(f"  H7 roots mod 316637: {roots_316637}")

# Probe q=479, m=112 and m=278
for mv in (112, 278):
    print(f"\n  --- Probing q=479, m={mv} (H7(m) mod 479 = {poly_eval_mod(H7, mv, 479)}) ---")
    for w in range(1, 8):
        Mw = M7_mats[w]
        mat = [[poly_eval_mod(Mw[r, c], mv, 479) for c in range(4)] for r in range(Mw.rows)]
        if w == 1:
            rk_cd, ns_cd = rref_mod([row[2:4] for row in mat], 479)
            print(f"    M1[:,C,D] ({Mw.rows}x2): rank={rk_cd}/2, null={ns_cd}")
        elif w == 7:
            rk_ab, ns_ab = rref_mod([row[0:2] for row in mat], 479)
            print(f"    M7[:,A,B] ({Mw.rows}x2): rank={rk_ab}/2, null={ns_ab}")
        else:
            rk, ns = rref_mod(mat, 479)
            print(f"    M{w} ({Mw.rows}x4): rank={rk}/4, null={ns}")

print("\n=== TASK 3: Audit W41-S7 6x6 F(m) ===")
F6 = m_sym**4 + 24*m_sym**3 + 76*m_sym**2 + 24*m_sym + 1
print("  H6(m) factored:", sp.factor(K_sym(5, 5, 5, 5)))
for mv, Apos, Bpos, Cpos, Dpos in [
    (2, (3, 4, 5), (3, 4, 5), (1, 2), (1, 2)),
    (6, (3, 4, 5), (1, 3, 5), (1, 2), (1, 2)),
]:
    q = 11
    A = [v % q for v in list(Apos) + [-v for v in Apos]]
    B = [v % q for v in list(Bpos) + [-v for v in Bpos]]
    C = [0] + [v % q for v in list(Cpos) + [-v for v in Cpos]]
    D = [0] + [v % q for v in list(Dpos) + [-v for v in Dpos]]
    need(len(set(A)) == 6 and len(set(B)) == 6 and len(set(C)) == 5 and len(set(D)) == 5, "sizes")
    cov = check_cover(A, B, C, D, mv, q)
    print(f"  q=11, m={mv}: F(m) mod 11 = {poly_eval_mod(F6, mv, q)}, distinct=True, covered={cov}/36")

for p in (331, 14551):
    roots = [r for r in range(p) if poly_eval_mod(F6, r, p) == 0]
    print(f"  F(m) roots mod {p}: {roots}")
