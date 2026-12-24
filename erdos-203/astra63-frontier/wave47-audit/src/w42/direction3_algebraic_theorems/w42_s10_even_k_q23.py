import math
import time
import itertools
import sympy as sp

m = sp.Symbol('m')

# ==============================================================================
# PART 1 & 2: Exact Symbolic M_1..M_7 and M_2 -> M_4 over Q[m]/(F_{2r}(m))
# ==============================================================================

def compute_Q_remainder_weight(alpha, beta, c, d, w, eA, eB, eC, eD, ring_add, ring_mul, zero, one):
    """Exact symbolic/modular remainder of Q(X,Y) mod (f_A(X), f_B(Y)) at total weight w.
    f_A(X) = X^alpha + sum_{t=1}^w (-1)^t eA[t] X^{alpha-t}
    f_B(Y) = Y^beta  + sum_{t=1}^w (-1)^t eB[t] Y^{beta-t}
    Q(X,Y) = prod(X+Y-u) prod(X+mY-v) = (sum_{t=0}^w (-1)^t eC[t] (X+Y)^{c-t}) * (sum_{t=0}^w (-1)^t eD[t] (X+mY)^{d-t})
    Actually, use exact bivariate poly expansion truncated to weight <= w (homogeneous in weight!).
    Each entry is a dict: (deg_X, deg_Y) -> coeff_of_weight_w, or keep weight dict w' -> coeff.
    To be ultra-fast: compute for exact tuple (tC, tD) with tC + tD <= w, reduce mod (f_A, f_B)
    keeping only exact total weight w in (eA, eB, eC, eD).
    """
    pass


def poly_mul_1d_mod(a, b, F, K_zero):
    """Multiply two polynomials in Q[m] (lists, low->high) and reduce mod monic F."""
    res = [K_zero] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                res[i + j] += ai * bj
    # Reduce mod monic F
    degF = len(F) - 1
    while len(res) > degF:
        lead = res.pop()
        if lead != 0:
            off = len(res) - degF
            for i in range(degF):
                res[off + i] -= lead * F[i]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def exact_M_and_rhs4_over_Q(k, F_sym):
    """Compute exact M1, M2, M3, M4, rhs4, M5, ..., M_{k-1} over K = Q[m] / (F_sym).
    For even k = 2r: alpha = beta = k, c = d = k - 1.
    Returns dict with ranks and exact minors/resultants.
    """
    alpha = beta = k
    c = d = k - 1
    F_poly = sp.Poly(F_sym, m, domain='QQ')

    def red(expr):
        p = sp.Poly(expr, m, domain='QQ')
        _, r = sp.div(p, F_poly)
        return r.as_expr()

    from fractions import Fraction

    class QuotField:
        def __init__(self, f_poly):
            self.deg = f_poly.degree()
            lc = Fraction(f_poly.LC().numerator, f_poly.LC().denominator)
            # Monic low->high coefficients
            all_c = [Fraction(c.numerator, c.denominator) / lc for c in reversed(f_poly.all_coeffs())]
            self.mod = all_c  # length deg+1, last is 1

        def red(self, p):
            p = list(p)
            while len(p) > self.deg:
                lead = p.pop()
                if lead:
                    off = len(p) - self.deg
                    for i in range(self.deg):
                        p[off + i] -= lead * self.mod[i]
            while len(p) > 1 and p[-1] == 0:
                p.pop()
            if not p:
                return (Fraction(0),)
            return tuple(p)

        def add(self, a, b):
            n = max(len(a), len(b))
            res = [Fraction(0)] * n
            for i, x in enumerate(a):
                res[i] += x
            for i, x in enumerate(b):
                res[i] += x
            while len(res) > 1 and res[-1] == 0:
                res.pop()
            return tuple(res)

        def sub(self, a, b):
            n = max(len(a), len(b))
            res = [Fraction(0)] * n
            for i, x in enumerate(a):
                res[i] += x
            for i, x in enumerate(b):
                res[i] -= x
            while len(res) > 1 and res[-1] == 0:
                res.pop()
            return tuple(res)

        def mul(self, a, b):
            res = [Fraction(0)] * (len(a) + len(b) - 1)
            for i, ai in enumerate(a):
                if ai:
                    for j, bj in enumerate(b):
                        if bj:
                            res[i + j] += ai * bj
            return self.red(res)

        def inv(self, a):
            # Extended Euclidean algorithm in Q[m]
            r0 = list(self.mod)
            r1 = list(a)
            t0 = [Fraction(0)]
            t1 = [Fraction(1)]
            while any(r1):
                # poly divmod r0 / r1
                while len(r0) > 1 and r0[-1] == 0: r0.pop()
                while len(r1) > 1 and r1[-1] == 0: r1.pop()
                d0, d1 = len(r0) - 1, len(r1) - 1
                q_poly = [Fraction(0)] * max(1, d0 - d1 + 1)
                rem = list(r0)
                while len(rem) - 1 >= d1 and any(rem):
                    deg_diff = len(rem) - 1 - d1
                    coef = rem[-1] / r1[-1]
                    q_poly[deg_diff] = coef
                    for i in range(d1 + 1):
                        rem[deg_diff + i] -= coef * r1[i]
                    while len(rem) > 1 and rem[-1] == 0:
                        rem.pop()
                # t2 = t0 - q_poly * t1
                qt = [Fraction(0)] * (len(q_poly) + len(t1) - 1)
                for i, qi in enumerate(q_poly):
                    if qi:
                        for j, tj in enumerate(t1):
                            if tj:
                                qt[i + j] += qi * tj
                nt = [Fraction(0)] * max(len(t0), len(qt))
                for i, x in enumerate(t0): nt[i] += x
                for i, x in enumerate(qt): nt[i] -= x
                while len(nt) > 1 and nt[-1] == 0: nt.pop()
                r0, r1 = r1, rem
                t0, t1 = t1, nt
            # r0 is nonzero constant
            sc = r0[0]
            return self.red([x / sc for x in t0])

    QF = QuotField(F_poly)

    class KElem:
        __slots__ = ('t',)
        def __init__(self, t):
            self.t = t
        def __bool__(self):
            return any(self.t)
        def __add__(self, o):
            return KElem(QF.add(self.t, o.t))
        def __sub__(self, o):
            return KElem(QF.sub(self.t, o.t))
        def __neg__(self):
            return KElem(tuple(-x for x in self.t))
        def __mul__(self, o):
            return KElem(QF.mul(self.t, o.t))
        def __truediv__(self, o):
            return KElem(QF.mul(self.t, QF.inv(o.t)))

    class KWrap:
        zero = KElem((Fraction(0),))
        one = KElem((Fraction(1),))
        def __call__(self, n):
            return KElem((Fraction(int(n)),))
        def to_sympy(self, val):
            return sum(sp.Rational(c.numerator, c.denominator) * m**i for i, c in enumerate(val.t))

    K = KWrap()

    def to_K(expr):
        p = sp.Poly(expr, m, domain='QQ')
        _, r = sp.div(p, F_poly)
        cs = [Fraction(c.numerator, c.denominator) for c in reversed(r.all_coeffs())]
        return KElem(QF.red(cs))

    def to_sym(val):
        return K.to_sympy(val)

    # Precompute Q0(X,Y) = (X+Y)^c (X+mY)^d as dict (i, j) -> K element
    def binom_lin(cx, cy, exp):
        res = {}
        px = [K.one] * (exp + 1)
        py = [K.one] * (exp + 1)
        for t in range(1, exp + 1):
            px[t] = px[t - 1] * cx
            py[t] = py[t - 1] * cy
        for i in range(exp + 1):
            res[(i, exp - i)] = K(math.comb(exp, i)) * px[i] * py[exp - i]
        return res

    def mul_2d(p1, p2):
        res = {}
        for (i1, j1), v1 in p1.items():
            if not v1:
                continue
            for (i2, j2), v2 in p2.items():
                if not v2:
                    continue
                key = (i1 + i2, j1 + j2)
                res[key] = res.get(key, K.zero) + v1 * v2
        return {kk: vv for kk, vv in res.items() if vv}

    mK = to_K(m)

    def get_G(tc, td):
        if tc > c or td > d:
            return {}
        return mul_2d(binom_lin(K.one, K.one, c - tc), binom_lin(K.one, mK, d - td))

    Q0 = get_G(0, 0)

    # Helper: compute linear matrix M_w (assuming all lower odd e_{2s+1}=0 for odd w,
    # or just extracting linear part for w).
    def linear_M(w):
        Gc = get_G(w, 0) if c >= w else {}
        Gd = get_G(0, w) if d >= w else {}
        sgn_AB = K.one if (w % 2 == 1) else -K.one
        sgn_CD = -K.one if (w % 2 == 1) else K.one
        targets = []
        for i in range(max(0, alpha - 1 - w), alpha):
            j = alpha + beta - 2 - w - i
            if 0 <= j < beta:
                targets.append((i, j))
        rows = []
        for (i, j) in targets:
            cA = sgn_AB * Q0.get((i + w, j), K.zero) if i + w >= alpha else K.zero
            cB = sgn_AB * Q0.get((i, j + w), K.zero) if j + w >= beta else K.zero
            cC = sgn_CD * Gc.get((i, j), K.zero) if c >= w else K.zero
            cD = sgn_CD * Gd.get((i, j), K.zero) if d >= w else K.zero
            rows.append([cA, cB, cC, cD])
        return targets, rows

    def rref_K(mat):
        if not mat:
            return [], [], 0
        nr = len(mat)
        nc = len(mat[0])
        A = [row[:] for row in mat]
        pivs = []
        r = 0
        for col in range(nc):
            piv = None
            for i in range(r, nr):
                if A[i][col]:
                    piv = i
                    break
            if piv is None:
                continue
            A[r], A[piv] = A[piv], A[r]
            inv = K.one / A[r][col]
            A[r] = [x * inv for x in A[r]]
            for i in range(nr):
                if i != r and A[i][col]:
                    fac = A[i][col]
                    A[i] = [A[i][j] - fac * A[r][j] for j in range(nc)]
            pivs.append(col)
            r += 1
            if r == nr:
                break
        return A, pivs, r

    def nullspace_K(mat):
        nc = len(mat[0])
        A, pivs, r = rref_K(mat)
        pset = set(pivs)
        basis = []
        for fc in range(nc):
            if fc not in pset:
                vec = [K.zero] * nc
                vec[fc] = K.one
                for ri, pc in enumerate(pivs):
                    vec[pc] = -A[ri][fc]
                basis.append(vec)
        return basis

    def minors_gcd_res(mat_sym_cols):
        """Compute GCD of resultants of full-size minors with F_poly (in ZZ)."""
        nr = len(mat_sym_cols)
        nc = len(mat_sym_cols[0])
        if nr < nc:
            return None
        # Convert to sym expressions mod F_poly, clearing row denominators to stay fast
        S = [[sp.Poly(to_sym(x), m, domain='QQ').as_expr() for x in row] for row in mat_sym_cols]
        F_zz = sp.Poly(F_sym, m, domain='ZZ')
        g = 0
        # For large C(nr, nc), cap minor check only after g shrinks, or check all if <= 35
        combos = list(itertools.combinations(range(nr), nc))
        for ridx in combos:
            sub = sp.Matrix([S[i] for i in ridx])
            det_p = sp.Poly(sub.det(), m, domain='QQ')
            if det_p.is_zero:
                continue
            _, det_zz = det_p.clear_denoms()
            r_val = sp.resultant(sp.Poly(det_zz.as_expr(), m, domain='ZZ'), F_zz, m)
            g = math.gcd(g, abs(int(r_val)))
            if g == 1:
                break
        return g

    # Odd matrices M_1[:, C, D], M_3, M_5, ..., M_{k-1}
    odd_info = {}
    for w in range(1, k, 2):
        tgs, Mw = linear_M(w)
        if w == 1:
            Mw_sub = [[row[2], row[3]] for row in Mw]
        else:
            Mw_sub = Mw
        _, _, rk = rref_K(Mw_sub)
        need = len(Mw_sub[0])
        odd_info[w] = (len(Mw_sub), rk, need)

    # M2 (linear weight 2)
    tgs2, M2 = linear_M(2)
    _, _, rk2 = rref_K(M2)
    ns2 = nullspace_K(M2)

    # M4 (linear weight 4) and quadratic cross-term vector q4(u2)
    tgs4, M4 = linear_M(4)
    _, _, rk4 = rref_K(M4)

    rhs4_info = None
    if len(ns2) == 1:
        uA, uB, uC, uD = ns2[0]
        # Compute exact weight-4 remainder of Q(X,Y) mod (X^alpha + uA X^{alpha-2}, Y^beta + uB Y^{beta-2})
        # with Q_weight4_no_e4 = Q0 - uC G(2,0) - uD G(0,2) + uC^2? NO:
        # In Q = (sum (-1)^t eC[t] (X+Y)^{c-t})(sum (-1)^t eD[t] (X+mY)^{d-t}):
        #   coeff of tC=2, tD=0 is +uC * G(2,0)
        #   coeff of tC=0, tD=2 is +uD * G(0,2)
        #   coeff of tC=2, tD=2 is +uC*uD * G(2,2)   (weight 4!)
        # And remember reduction of X^i Y^j mod (X^alpha + uA X^{alpha-2}, Y^beta + uB Y^{beta-2}):
        #   X^s -> -uA X^{s-2} (weight +2)
        #   Y^t -> -uB Y^{t-2} (weight +2)
        # Since every term in G(tC, tD) starts with weight tC + tD:
        #   - For weight 0 (Q0): reduce TWICE (either A,A; A,B; or B,B)!
        #       X^i Y^j -> +uA^2 X^{i-4} Y^j (if i >= alpha and i-2 >= alpha, i.e. i >= alpha+2)
        #               -> +uA*uB X^{i-2} Y^{j-2} (if i >= alpha and j >= beta)
        #               -> +uB^2 X^i Y^{j-4} (if j >= beta+2)
        #     Wait: in Q0, i+j = 2k-2 = alpha+beta-2, so i>=alpha and j>=beta is impossible!
        #     Can i >= alpha+2? Yes: i = alpha+2, j = beta-4!
        #   - For weight 2 (+uC*G(2,0) + uD*G(0,2)): reduce ONCE (either A or B)!
        #       X^i Y^j -> -uA X^{i-2} Y^j (if i >= alpha)
        #               -> -uB X^i Y^{j-2} (if j >= beta)
        #   - For weight 4 (+uC*uD*G(2,2)): reduce ZERO times!
        # Let's double check the sign of G(2,0) and G(0,2):
        #   prod(X+Y-u) = (X+Y)^c - e1(C)(X+Y)^{c-1} + e2(C)(X+Y)^{c-2} - e3(C)(X+Y)^{c-3} + e4(C)(X+Y)^{c-4} ...
        #   So e2(C) has sign +1, e2(D) has sign +1, e2(C)*e2(D) has sign +1!
        #   And f_A(X) = X^alpha + e2(A) X^{alpha-2} + e4(A) X^{alpha-4} ...
        #   So X^alpha -> -e2(A) X^{alpha-2} - e4(A) X^{alpha-4} ...
        #   Applying X^s -> -uA X^{s-2} TWICE gives (-uA)^2 = +uA^2!
        G20 = get_G(2, 0)
        G02 = get_G(0, 2)
        G22 = get_G(2, 2)
        q4 = []
        for (i, j) in tgs4:
            val = K.zero
            # From Q0 reduced twice
            # First reduce X (needs i+4 >= alpha+2, wait: start at (i+4, j): first reduction needs i+4 >= alpha,
            # second reduction needs i+2 >= alpha!)
            if i + 2 >= alpha:
                val += uA * uA * Q0.get((i + 4, j), K.zero)
            if j + 2 >= beta:
                val += uB * uB * Q0.get((i, j + 4), K.zero)
            # One X and one Y reduction from (i+2, j+2) (needs i+2 >= alpha AND j+2 >= beta)
            if i + 2 >= alpha and j + 2 >= beta:
                val += uA * uB * Q0.get((i + 2, j + 2), K.zero)
            # From +uC*G20 reduced once
            if i + 2 >= alpha:
                val -= uC * uA * G20.get((i + 2, j), K.zero)
            if j + 2 >= beta:
                val -= uC * uB * G20.get((i, j + 2), K.zero)
            # From +uD*G02 reduced once
            if i + 2 >= alpha:
                val -= uD * uA * G02.get((i + 2, j), K.zero)
            if j + 2 >= beta:
                val -= uD * uB * G02.get((i, j + 2), K.zero)
            # From +uC*uD*G22 reduced zero times
            val += uC * uD * G22.get((i, j), K.zero)
            q4.append(val)

        aug = [M4[r_i] + [q4[r_i]] for r_i in range(len(M4))]
        _, _, rk_aug = rref_K(aug)
        rhs4_in_col = (rk_aug == rk4)
        rhs4_nonzero = any(bool(x) for x in q4)
        rhs4_info = {
            "rk4": rk4,
            "rk_aug": rk_aug,
            "rows4": len(M4),
            "cols4": len(M4[0]),
            "rhs4_nonzero": rhs4_nonzero,
            "rhs4_in_col": rhs4_in_col,
            "u2": [str(to_sym(x)) for x in ns2[0]],
        }
        # Also return integer minor/resultant GCD for aug if rk_aug == 5 (4+1)!
        aug_gcd = minors_gcd_res(aug) if (len(M4) >= 5 and rk_aug == 5) else None
        rhs4_info["aug_5x5_res_gcd"] = aug_gcd
    else:
        aug_gcd = None

    return {
        "k": k,
        "odd_info": odd_info,
        "M2_rows": len(M2),
        "M2_rank": rk2,
        "ns2_dim": len(ns2),
        "M4_rows": len(M4),
        "M4_rank": rk4,
        "rhs4_info": rhs4_info,
        "odd_res_gcds": {
            w: minors_gcd_res([[row[2], row[3]] for row in linear_M(w)[1]] if w == 1 else linear_M(w)[1])
            for w in range(1, k, 2)
        } if k <= 8 else {},
    }


print("=================================================================")
print("TASKS 1 & 2: Universal Even-k (k=4,6,8,10) F_{2r}(m) Analysis")
print("=================================================================")
for k in (4, 6, 8, 10):
    t0 = time.perf_counter()
    n = k - 1
    H_k = sum(math.comb(n, j)**2 * m**j for j in range(n + 1))
    F_k, rem = sp.div(H_k, m + 1, domain='ZZ')
    F_poly_QQ = sp.Poly(F_k, m, domain='QQ')
    irred = F_poly_QQ.is_irreducible
    info = exact_M_and_rhs4_over_Q(k, F_k)
    dt = (time.perf_counter() - t0) * 1000
    print(f"\n--- k={k} ({k}x{k}), deg(F_{k})={F_poly_QQ.degree()}, irreducible_over_Q={irred} ({dt:.1f} ms) ---")
    print(f"  F_{k}(m) = {F_poly_QQ.as_expr()}")
    print(f"  Odd M_{{2j+1}} ranks (rows, rank, cols): {info['odd_info']}")
    if info['odd_res_gcds']:
        print(f"  Odd M_{{2j+1}} minor-resultant GCDs mod F_{k}: {info['odd_res_gcds']}")
    print(f"  M_2: rank={info['M2_rank']}/4 (rows={info['M2_rows']}), nullspace dim={info['ns2_dim']}")
    print(f"  M_4: rank={info['M4_rank']}/4 (rows={info['M4_rows']})")
    if info['rhs4_info']:
        ri = info['rhs4_info']
        print(f"  M_2 -> M_4: rk([M_4 | rhs_4]) = {ri['rk_aug']}/{ri['rows4']} (rk(M_4)={ri['rk4']}), "
              f"rhs4_nonzero={ri['rhs4_nonzero']}, rhs4_in_col={ri['rhs4_in_col']}")
        if ri['aug_5x5_res_gcd'] is not None:
            print(f"  Aug [M_4 | rhs_4] 5x5 minor-resultant GCD mod F_{k}: {ri['aug_5x5_res_gcd']}")
            print(f"  Factored GCD: {sp.factorint(ri['aug_5x5_res_gcd']) if ri['aug_5x5_res_gcd'] > 1 else ri['aug_5x5_res_gcd']}")


# ==============================================================================
# TASK 1 (cont.): Small primes 11 <= q <= 100 for 8x8 F_8(m)
# ==============================================================================
print("\n=================================================================")
print("TASK 1 (cont.): 8x8 F_8(m) roots & M1..M7 ranks for 11 <= q <= 100")
print("=================================================================")
def is_prime(num):
    return num >= 2 and all(num % d != 0 for d in range(2, int(num**0.5) + 1))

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
        inv = pow(A[r][c], q - 2, q)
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

def check_even_k_mod_q(k, m_val, q):
    alpha = beta = k
    c = d = k - 1
    Q0 = mul_2d_mod(lin_pow_2d_mod(1, 1, c, q), lin_pow_2d_mod(1, m_val, d, q), q)
    def get_G(tc, td):
        if tc > c or td > d:
            return {}
        return mul_2d_mod(lin_pow_2d_mod(1, 1, c - tc, q), lin_pow_2d_mod(1, m_val, d - td, q), q)
    def lin_M(w):
        Gc = get_G(w, 0)
        Gd = get_G(0, w)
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
    odd_rks = {}
    for w in range(1, k, 2):
        _, Mw = lin_M(w)
        sub = [[r[2], r[3]] for r in Mw] if w == 1 else Mw
        odd_rks[w] = (rref_mod(sub, q)[2], len(sub[0]))
    tgs2, M2 = lin_M(2)
    rk2 = rref_mod(M2, q)[2]
    ns2 = nullspace_mod(M2, q)
    tgs4, M4 = lin_M(4)
    rk4 = rref_mod(M4, q)[2]
    aug_rk = None
    if len(ns2) == 1:
        uA, uB, uC, uD = ns2[0]
        G20, G02, G22 = get_G(2, 0), get_G(0, 2), get_G(2, 2)
        q4 = []
        for (i, j) in tgs4:
            val = 0
            if i + 2 >= alpha:
                val += uA * uA * Q0.get((i + 4, j), 0)
                val -= uC * uA * G20.get((i + 2, j), 0)
                val -= uD * uA * G02.get((i + 2, j), 0)
            if j + 2 >= beta:
                val += uB * uB * Q0.get((i, j + 4), 0)
                val -= uC * uB * G20.get((i, j + 2), 0)
                val -= uD * uB * G02.get((i, j + 2), 0)
            if i + 2 >= alpha and j + 2 >= beta:
                val += uA * uB * Q0.get((i + 2, j + 2), 0)
            val += uC * uD * G22.get((i, j), 0)
            q4.append(val % q)
        aug = [M4[idx] + [q4[idx]] for idx in range(len(M4))]
        aug_rk = rref_mod(aug, q)[2]
    return odd_rks, rk2, rk4, aug_rk

F8_expr = sp.div(sum(math.comb(7, j)**2 * m**j for j in range(8)), m + 1, domain='ZZ')[0]
F8_coeffs = [int(c) for c in sp.Poly(F8_expr, m, domain='ZZ').all_coeffs()]

roots_8 = []
for q in range(11, 101):
    if not is_prime(q):
        continue
    for mv in range(2, q):
        val = 0
        for cf in F8_coeffs:
            val = (val * mv + cf) % q
        if val == 0:
            odd_rks, rk2, rk4, aug_rk = check_even_k_mod_q(8, mv, q)
            all_odd_full = all(rk == need for rk, need in odd_rks.values())
            obstructed = all_odd_full and rk2 == 3 and aug_rk is not None and aug_rk == rk4 + 1
            roots_8.append((q, mv, odd_rks, rk2, rk4, aug_rk, obstructed))
            print(f"  q={q:2d}, m={mv:2d}: odd={odd_rks}, rk2={rk2}/4, rk4={rk4}/4, rk([M4|q4])={aug_rk}, "
                  f"M2->M4_blocked={obstructed}")
print(f"Total F_8 roots in 11<=q<=100: {len(roots_8)}, blocked={sum(1 for x in roots_8 if x[6])}")


# ==============================================================================
# TASK 3: q = 23, N = 44 H = 0 Full Orbit Classification (765 S4-orbits, 6111 ordered)
# ==============================================================================
print("\n=================================================================")
print("TASK 3: q = 23, N = 44 H = 0 Full Orbit Classification (M1..M5)")
print("=================================================================")
t0 = time.perf_counter()
q = 23
N = 2 * q - 2

def modinv(x, q):
    return pow(x % q, q - 2, q)

def H_val(a, b, c, d, mv, q):
    alpha = q - a
    need = alpha - 1
    tot = 0
    for i2 in range(max(0, need - c), min(d, need) + 1):
        i1 = need - i2
        tot = (tot + math.comb(c, i1) * math.comb(d, i2) * pow(mv, d - i2, q)) % q
    return tot

def cross_ratio(s0, s1, s2, s3, q):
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

def s4_orbit(a, b, c, d, mv, q):
    vals = [a, b, c, d]
    slopes = [None, 0, q - 1, (q - mv) % q]
    out = set()
    for p in itertools.permutations(range(4)):
        t = (vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]])
        mp = cross_ratio(slopes[p[0]], slopes[p[1]], slopes[p[2]], slopes[p[3]], q)
        out.add((t[0], t[1], t[2], t[3], mp))
    return out

def s4_canon(orb):
    return min(orb, key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]))

def test_M1_to_M5_frame(a, b, c, d, mv, q):
    """Fast algebraic test on a single H=0 frame (a,b,c,d,mv).
    Returns:
      'H_NZ' if H != 0
      'ODD_CONTRADICTION_M13' if M1[:,C,D] & M3 full rank force e1=e3=0 AND min(alpha,beta,c,d)<=3 gives parity contradiction
      'M123_EXACT_1D' if r1=2, r2=3, r3=4 (reduces to 1D line t*v for e2)
      'M1234_BLOCKED' if r1=2, r2=3, r3=4, and rk([M4|q4]) = rk(M4) + 1 (forces e2=0!)
      'FULL_M1_M5' if all active M1..M5 have full column rank
      'SURVIVES' otherwise
    """
    if H_val(a, b, c, d, mv, q) != 0:
        return 'H_NZ'
    alpha, beta = q - a, q - b
    # Precompute Q0 once via dense list
    # Use dict helper for simplicity
    pC_cache = {}
    pD_cache = {}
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
            pD_cache[exp] = lin_pow_2d_mod(1, mv, exp, q)
        return pD_cache[exp]
    def get_G(tc, td):
        if tc > c or td > d:
            return {}
        return mul_2d_mod(get_pC(c - tc), get_pD(d - td), q)

    Q0 = get_G(0, 0)
    def lin_M(w):
        Gc = get_G(w, 0)
        Gd = get_G(0, w)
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

    def active_sub(M, cols_active):
        return [[row[ci] for ci in cols_active] for row in M]

    # M1 (only C, D active due to translation)
    c1 = [ci for ci, sz in [(2, c), (3, d)] if sz >= 1]
    _, M1 = lin_M(1)
    rk1 = rref_mod(active_sub(M1, c1), q)[2] if c1 else 0
    if rk1 < len(c1):
        return 'SURVIVES'

    # M2
    c2 = [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= 2]
    tgs2, M2 = lin_M(2)
    M2_sub = active_sub(M2, c2)
    rk2 = rref_mod(M2_sub, q)[2] if c2 else 0

    # M3 (valid since e1=0 for all 4 sets)
    c3 = [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= 3]
    _, M3 = lin_M(3)
    M3_sub = active_sub(M3, c3)
    rk3 = rref_mod(M3_sub, q)[2] if c3 else 0

    # Parity contradiction check at M1+M3:
    # If all odd e1=e3=0, any set of odd size <= 3 must contain 0, and any set of even size <= 2 must NOT contain 0!
    if rk3 == len(c3):
        A_has0 = (alpha in (1, 3))
        B_has0 = (beta in (1, 3))
        C_no0 = (c in (0, 2))
        D_no0 = (d in (0, 2))
        if A_has0 and B_has0 and C_no0 and D_no0:
            return 'ODD_CONTRADICTION_M13'

    # Check M2 -> M4 obstruction when rk3==len(c3) and ns2 dim == 1
    if rk3 == len(c3) and rk2 == len(c2) - 1 and len(c2) >= 2:
        ns2 = nullspace_mod(M2_sub, q)
        if len(ns2) == 1:
            u4 = [0, 0, 0, 0]
            for pos, ci in enumerate(c2):
                u4[ci] = ns2[0][pos]
            uA, uB, uC, uD = u4
            tgs4, M4 = lin_M(4)
            c4 = [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= 4]
            M4_sub = active_sub(M4, c4)
            rk4 = rref_mod(M4_sub, q)[2] if c4 else 0
            G20, G02, G22 = get_G(2, 0), get_G(0, 2), get_G(2, 2)
            q4 = []
            for (i, j) in tgs4:
                val = 0
                if i + 2 >= alpha:
                    val += uA * uA * Q0.get((i + 4, j), 0)
                    val -= uC * uA * G20.get((i + 2, j), 0)
                    val -= uD * uA * G02.get((i + 2, j), 0)
                if j + 2 >= beta:
                    val += uB * uB * Q0.get((i, j + 4), 0)
                    val -= uC * uB * G20.get((i, j + 2), 0)
                    val -= uD * uB * G02.get((i, j + 2), 0)
                if i + 2 >= alpha and j + 2 >= beta:
                    val += uA * uB * Q0.get((i + 2, j + 2), 0)
                val += uC * uD * G22.get((i, j), 0)
                q4.append(val % q)
            aug = [M4_sub[ri] + [q4[ri]] for ri in range(len(M4_sub))] if M4_sub else [[q4[ri]] for ri in range(len(tgs4))]
            rk_aug = rref_mod(aug, q)[2] if aug else 0
            if rk_aug == rk4 + 1:
                return 'M1234_BLOCKED'
            return 'M123_1D'

    # If M2 and M3 are both full column rank => e1=e2=e3=0!
    if rk2 == len(c2) and rk3 == len(c3):
        c5 = [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= 5]
        _, M5 = lin_M(5)
        rk5 = rref_mod(active_sub(M5, c5), q)[2] if c5 else 0
        if rk5 == len(c5):
            # Parity contradiction check at M1+M3+M5!
            A_has0 = (alpha in (1, 3, 5))
            B_has0 = (beta in (1, 3, 5))
            C_no0 = (c in (0, 2, 4))
            D_no0 = (d in (0, 2, 4))
            if A_has0 and B_has0 and C_no0 and D_no0:
                return 'ODD_CONTRADICTION_M135'
            return 'FULL_M1_M5'

    return 'SURVIVES'


# Enumerate ALL 6,111 ordered H=0 tuples and group into 765 S4-orbits
orbits_map = {}  # canon -> set of H=0 frames in orbit
ordered_count = 0
for a in range(1, q):
    for b in range(1, q):
        rem = N - a - b
        if rem < 2 or rem > 2 * q - 2:
            continue
        for c in range(max(1, rem - (q - 1)), min(q - 1, rem - 1) + 1):
            d = rem - c
            for mv in range(2, q):
                if H_val(a, b, c, d, mv, q) == 0:
                    ordered_count += 1
                    orb = s4_orbit(a, b, c, d, mv, q)
                    can = s4_canon(orb)
                    orbits_map.setdefault(can, []).append((a, b, c, d, mv))

print(f"Enumerated ordered H=0: {ordered_count}, distinct S4-orbits: {len(orbits_map)}")

# Classify each S4-orbit!
# IMPORTANT: An orbit is ELIMINATED if ANY of its 24 S4-permutations has H != 0!
# (Because covering existence is S4-invariant!)
# Among orbits where H=0 holds on ALL 24 permutations (the 4 strictly S4-invariant H-blind orbits),
# classify via M1..M5!
orbit_status_strict = {}
orbit_status_frame = {}
for can, h0_frames in orbits_map.items():
    orb = s4_orbit(*can, q)
    has_hnz = any(H_val(*fr, q) != 0 for fr in orb)
    if has_hnz:
        orbit_status_strict['ELIM_BY_H_IN_S4'] = orbit_status_strict.get('ELIM_BY_H_IN_S4', 0) + 1
    else:
        orbit_status_strict['H_BLIND_ALL_24'] = orbit_status_strict.get('H_BLIND_ALL_24', 0) + 1
        # Classify all H=0 frames in this strictly H-blind orbit
        statuses = set(test_M1_to_M5_frame(*fr, q) for fr in orb)
        print(f"  [H-BLIND ALL 24] canon={can}, |orb|={len(orb)}, frame_statuses={sorted(statuses)}")

    # Also classify the best status among the H=0 frames of this orbit directly (without using S4 H!=0)
    f_stats = [test_M1_to_M5_frame(*fr, q) for fr in h0_frames]
    priority = ['ODD_CONTRADICTION_M13', 'ODD_CONTRADICTION_M135', 'M1234_BLOCKED', 'M123_1D', 'FULL_M1_M5', 'SURVIVES']
    best = next((p for p in priority if p in f_stats), 'SURVIVES')
    orbit_status_frame[best] = orbit_status_frame.get(best, 0) + 1

dt = (time.perf_counter() - t0) * 1000
print(f"\nClassification via S4-frame H!=0 check ({dt:.1f} ms): {orbit_status_strict}")
print(f"Classification via M1..M5 on H=0 frames ONLY (all 765 S4-orbits): {orbit_status_frame}")
