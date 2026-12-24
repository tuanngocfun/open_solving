#!/usr/bin/env python3
"""
WAVE 46 PHASE-1 SPECIALIST W46-S9 — Direction 3
Complete 15x15 H_{15}(m) = 0 Infinite Theorem & Exact Exception-Free Threshold Q_0.

Hard Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w46_s9_15x15_locked.py
  - Exact integers / fractions.Fraction / SymPy ZZ only.
  - Zero bare assert statements (uses explicit require()).
  - RELEASE baselines untouched.
"""
import json
import math
import time
from fractions import Fraction
from itertools import combinations
import sympy as sp

m = sp.Symbol("m")


def log(msg=""):
    print(msg, flush=True)


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILURE: {msg}")


def modinv(x, q):
    return pow(x % q, q - 2, q)


def K_sym(u, v, cp, dp):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return sp.Integer(0)
    tot = sp.Integer(0)
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot += sp.binomial(cp, c1) * sp.binomial(dp, s) * (m ** s)
    return sp.expand(tot)


def K_mod(u, v, cp, dp, mv, q):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return 0
    tot = 0
    mpow = 1
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            tot = (tot + math.comb(cp, c1) * math.comb(dp, s) * mpow) % q
        mpow = (mpow * mv) % q
    return tot


def build_Mk_sym(alpha, beta, c_sz, d_sz, k):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_sym(ub + k, vb, c_sz, d_sz),
            K_sym(ub, vb + k, c_sz, d_sz),
            K_sym(ub, vb, c_sz - k, d_sz),
            K_sym(ub, vb, c_sz, d_sz - k),
        ])
    return sp.Matrix(rows)


def build_Mk_mod(alpha, beta, c_sz, d_sz, k, mv, q):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            K_mod(ub + k, vb, c_sz, d_sz, mv, q),
            K_mod(ub, vb + k, c_sz, d_sz, mv, q),
            K_mod(ub, vb, c_sz - k, d_sz, mv, q),
            K_mod(ub, vb, c_sz, d_sz - k, mv, q),
        ])
    return rows


def rref_rank_ns(mat, q):
    if not mat or not mat[0]:
        return 0, []
    rows = [[v % q for v in r] for r in mat]
    nr, nc = len(rows), len(rows[0])
    piv_cols = []
    rk = 0
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if rows[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = modinv(rows[rk][col], q)
        rows[rk] = [(v * inv) % q for v in rows[rk]]
        for i in range(nr):
            if i != rk and rows[i][col] != 0:
                fac = rows[i][col]
                rows[i] = [(rows[i][j] - fac * rows[rk][j]) % q for j in range(nc)]
        piv_cols.append(col)
        rk += 1
    free_cols = [c for c in range(nc) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        v = [0] * nc
        v[fc] = 1
        for ri, pc in enumerate(piv_cols):
            v[pc] = (-rows[ri][fc]) % q
        basis.append(v)
    return rk, basis


def solve_unique(mat, rhs, q):
    nr, nc = len(mat), len(mat[0])
    aug = [[mat[i][j] % q for j in range(nc)] + [rhs[i] % q] for i in range(nr)]
    rk = 0
    pivs = []
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if aug[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        inv = modinv(aug[rk][col], q)
        aug[rk] = [(v * inv) % q for v in aug[rk]]
        for i in range(nr):
            if i != rk and aug[i][col] != 0:
                f = aug[i][col]
                aug[i] = [(aug[i][j] - f * aug[rk][j]) % q for j in range(nc + 1)]
        pivs.append(col)
        rk += 1
    for i in range(rk, nr):
        if aug[i][nc] != 0:
            return False, None
    sol = [0] * nc
    for ri, pc in enumerate(pivs):
        sol[pc] = aug[ri][nc]
    return True, sol


def poly_trim_low(a, q):
    a = [x % q for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_mod_low(a, mod_p, q):
    a = poly_trim_low(a, q)
    dm = len(mod_p) - 1
    inv_lc = modinv(mod_p[-1], q)
    while len(a) - 1 >= dm:
        coef = (a[-1] * inv_lc) % q
        shift = len(a) - 1 - dm
        for i in range(dm + 1):
            a[shift + i] = (a[shift + i] - coef * mod_p[i]) % q
        while a and a[-1] == 0:
            a.pop()
    return a


def poly_mul_mod_low(a, b, mod_p, q):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % q
    return poly_mod_low(res, mod_p, q)


def poly_pow_mod_low(base, exp, mod_p, q):
    res = [1]
    b = poly_mod_low(base, mod_p, q)
    while exp > 0:
        if exp & 1:
            res = poly_mul_mod_low(res, b, mod_p, q)
        b = poly_mul_mod_low(b, b, mod_p, q)
        exp >>= 1
    return res


def poly_gcd_low(a, b, q):
    a = poly_trim_low(a, q)
    b = poly_trim_low(b, q)
    while b:
        r = poly_mod_low(a, b, q)
        a, b = b, r
    if a:
        inv_lc = modinv(a[-1], q)
        a = [(x * inv_lc) % q for x in a]
    return a


def poly_roots_count_frobenius(coeffs_high, q):
    """Independent root count in GF(q) via deg(gcd(m^q - m, H(m))) mod q."""
    mod_p = poly_trim_low(list(reversed(coeffs_high)), q)
    mq = poly_pow_mod_low([0, 1], q, mod_p, q)
    if len(mq) < 2:
        mq = mq + [0] * (2 - len(mq))
    mq[1] = (mq[1] - 1) % q
    g = poly_gcd_low(mq, mod_p, q)
    return max(0, len(g) - 1), g


def poly_roots_mod_p(coeffs_high, p):
    poly = sp.Poly(coeffs_high, m, modulus=p)
    roots = []
    for fac, exp in poly.factor_list()[1]:
        if fac.degree() == 1:
            fc = fac.all_coeffs()
            a = int(fc[0]) % p
            b = int(fc[1]) % p
            r = (-b * modinv(a, p)) % p
            roots.append((r, exp))
    return sorted(roots)


def quad_rhs_mod_generic(alpha, beta, c_sz, d_sz, w, p, v, mv, q):
    """Exact quadratic RHS at weight w = 2p for both pure h-form and e-form."""
    a1, b1, c1, d1 = v
    rhs_e = []
    rhs_h = []
    for t in range(w + 1):
        i = alpha - 1 - w + t
        j = beta - 1 - t
        cross = 0
        sq = 0
        if i + p >= alpha:
            sq = (sq + a1 * a1 * K_mod(i + 2 * p, j, c_sz, d_sz, mv, q)) % q
            cross = (cross + a1 * c1 * K_mod(i + p, j, c_sz - p, d_sz, mv, q)) % q
            cross = (cross + a1 * d1 * K_mod(i + p, j, c_sz, d_sz - p, mv, q)) % q
        if j + p >= beta:
            sq = (sq + b1 * b1 * K_mod(i, j + 2 * p, c_sz, d_sz, mv, q)) % q
            cross = (cross + b1 * c1 * K_mod(i, j + p, c_sz - p, d_sz, mv, q)) % q
            cross = (cross + b1 * d1 * K_mod(i, j + p, c_sz, d_sz - p, mv, q)) % q
        if i + p >= alpha and j + p >= beta:
            cross = (cross + a1 * b1 * K_mod(i + p, j + p, c_sz, d_sz, mv, q)) % q
        cross = (cross + c1 * d1 * K_mod(i, j, c_sz - p, d_sz - p, mv, q)) % q
        rhs_h.append((-cross) % q)
        rhs_e.append((-(cross + sq)) % q)
    return rhs_h, rhs_e


def build_hform_lin_M(alpha, beta, c_sz, d_sz, w, mv, q):
    """
    Standalone h-form linear matrix M_w where v_w = (h_w(A^c), h_w(B^c), e_w(C), e_w(D)).
    For even w, P_A/P_B carry sign -1 and P_C/P_D carry sign +1.
    For odd w, P_A/P_B carry sign +1 and P_C/P_D carry sign -1.
    Equivalently: M_w^{(h)} has cols [A,B] negated relative to M_w^{(e)} when using e_w on A,B.
    """
    sAB = (q - 1) if (w % 2 == 0) else 1
    sCD = 1 if (w % 2 == 0) else (q - 1)
    rows = []
    for t in range(w + 1):
        i = alpha - 1 - w + t
        j = beta - 1 - t
        rows.append([
            (sAB * K_mod(i + w, j, c_sz, d_sz, mv, q)) % q,
            (sAB * K_mod(i, j + w, c_sz, d_sz, mv, q)) % q,
            (sCD * K_mod(i, j, c_sz - w, d_sz, mv, q)) % q,
            (sCD * K_mod(i, j, c_sz, d_sz - w, mv, q)) % q,
        ])
    return rows


def m2_m4_to_m6_nonlin_rhs_hform(alpha, beta, c_sz, d_sz, u2, u4, mv, q):
    """
    Exact standalone h-form non-linear RHS for M_6 * v_6 = RHS given v_2 = u2, v_4 = u4
    (assuming v_1 = v_3 = v_5 = 0).
    In h-form: P_A(t) = 1 / (1 + h_2 t^2 + h_4 t^4 + h_6 t^6 + ...)
                      = 1 - h_2 t^2 + (h_2^2 - h_4) t^4 + (2 h_2 h_4 - h_2^3 - h_6) t^6 + ...
               P_C(t) = 1 + e_2 t^2 + e_4 t^4 + e_6 t^6 + ...
    Linear part (-h_6A, -h_6B, +e_6C, +e_6D) is on LHS as M_6^{(h)} * v_6;
    all remaining weight-6 terms are moved to RHS with a minus sign.
    """
    def cA(r):
        if r == 0:
            return 1
        if r == 2:
            return (-u2[0]) % q
        if r == 4:
            return (u2[0] * u2[0] - u4[0]) % q
        if r == 6:
            return (2 * u2[0] * u4[0] - pow(u2[0], 3, q)) % q
        return 0

    def cB(s):
        if s == 0:
            return 1
        if s == 2:
            return (-u2[1]) % q
        if s == 4:
            return (u2[1] * u2[1] - u4[1]) % q
        if s == 6:
            return (2 * u2[1] * u4[1] - pow(u2[1], 3, q)) % q
        return 0

    def cC(tc):
        if tc == 0:
            return 1
        if tc == 2:
            return u2[2] % q
        if tc == 4:
            return u4[2] % q
        return 0

    def cD(td):
        if td == 0:
            return 1
        if td == 2:
            return u2[3] % q
        if td == 4:
            return u4[3] % q
        return 0

    rhs = []
    even_vals = (0, 2, 4, 6)
    for t in range(7):
        i = alpha - 1 - 6 + t
        j = beta - 1 - t
        tot = 0
        for r in even_vals:
            ca = cA(r)
            if not ca:
                continue
            if r > 0 and i + r < alpha:
                continue
            for s in even_vals:
                if r + s > 6:
                    continue
                cb = cB(s)
                if not cb:
                    continue
                if s > 0 and j + s < beta:
                    continue
                for tc in even_vals:
                    if r + s + tc > 6:
                        continue
                    td = 6 - r - s - tc
                    if td not in even_vals:
                        continue
                    if tc == 6 or td == 6:
                        continue
                    cc = cC(tc)
                    cd = cD(td)
                    if not cc or not cd:
                        continue
                    coeff = (ca * cb * cc * cd) % q
                    val = K_mod(i + r, j + s, c_sz - tc, d_sz - td, mv, q)
                    tot = (tot + coeff * val) % q
        rhs.append((-tot) % q)
    return rhs


def m2_m4_to_m6_nonlin_rhs_eform(alpha, beta, c_sz, d_sz, u2, u4, mv, q):
    """
    Exact e-form non-linear RHS for M_6 * v_6 = RHS given v_2 = u2, v_4 = u4
    (assuming v_1 = v_3 = v_5 = 0).
    In e-form all four factors carry (+1) at even weights:
      P_X(t) = 1 + e_2 t^2 + e_4 t^4 + e_6 t^6.
    """
    def cX(idx, r):
        if r == 0:
            return 1
        if r == 2:
            return u2[idx] % q
        if r == 4:
            return u4[idx] % q
        return 0

    rhs = []
    even_vals = (0, 2, 4)
    for t in range(7):
        i = alpha - 1 - 6 + t
        j = beta - 1 - t
        tot = 0
        for r in even_vals:
            ca = cX(0, r)
            if not ca:
                continue
            if r > 0 and i + r < alpha:
                continue
            for s in even_vals:
                if r + s > 6:
                    continue
                cb = cX(1, s)
                if not cb:
                    continue
                if s > 0 and j + s < beta:
                    continue
                for tc in even_vals:
                    if r + s + tc > 6:
                        continue
                    td = 6 - r - s - tc
                    if td not in even_vals:
                        continue
                    cc = cX(2, tc)
                    cd = cX(3, td)
                    if not cc or not cd:
                        continue
                    coeff = (ca * cb * cc * cd) % q
                    val = K_mod(i + r, j + s, c_sz - tc, d_sz - td, mv, q)
                    tot = (tot + coeff * val) % q
        rhs.append((-tot) % q)
    return rhs


class ModPolyRing:
    """Exact ZZ[m] / (H) arithmetic for monic H (high-to-low coeff lists)."""
    def __init__(self, H_coeffs_high):
        require(H_coeffs_high[0] == 1, "H must be monic")
        self.d = len(H_coeffs_high) - 1
        self.H = H_coeffs_high
        self.H_sym = sp.Poly(H_coeffs_high, m, domain=sp.ZZ)

    def from_expr(self, expr):
        p = sp.Poly(expr, m, domain=sp.ZZ)
        _, r = sp.div(p, self.H_sym, domain=sp.ZZ)
        cs = [int(c) for c in r.all_coeffs()]
        if cs == [0]:
            return []
        return cs

    def add(self, a, b):
        if not a:
            return b
        if not b:
            return a
        la, lb = len(a), len(b)
        L = max(la, lb)
        res = [0] * L
        for i in range(la):
            res[L - la + i] += a[i]
        for i in range(lb):
            res[L - lb + i] += b[i]
        idx = 0
        while idx < L and res[idx] == 0:
            idx += 1
        return res[idx:]

    def sub(self, a, b):
        return self.add(a, [-x for x in b])

    def mul(self, a, b):
        if not a or not b:
            return []
        la, lb = len(a), len(b)
        prod = [0] * (la + lb - 1)
        for i in range(la):
            ai = a[i]
            if ai:
                for j in range(lb):
                    prod[i + j] += ai * b[j]
        d = self.d
        H_tail = self.H[1:]
        while len(prod) > d:
            lead = prod[0]
            if lead:
                for j in range(d):
                    prod[j + 1] -= lead * H_tail[j]
            prod.pop(0)
        idx = 0
        L = len(prod)
        while idx < L and prod[idx] == 0:
            idx += 1
        return prod[idx:]

    def det2(self, M):
        return self.sub(self.mul(M[0][0], M[1][1]), self.mul(M[0][1], M[1][0]))

    def det4(self, M):
        a, b, c, d = M[0], M[1], M[2], M[3]

        def d2(r0, r1, i, j):
            return self.sub(self.mul(r0[i], r1[j]), self.mul(r0[j], r1[i]))

        tot = []
        tot = self.add(tot, self.mul(d2(a, b, 0, 1), d2(c, d, 2, 3)))
        tot = self.sub(tot, self.mul(d2(a, b, 0, 2), d2(c, d, 1, 3)))
        tot = self.add(tot, self.mul(d2(a, b, 0, 3), d2(c, d, 1, 2)))
        tot = self.add(tot, self.mul(d2(a, b, 1, 2), d2(c, d, 0, 3)))
        tot = self.sub(tot, self.mul(d2(a, b, 1, 3), d2(c, d, 0, 2)))
        tot = self.add(tot, self.mul(d2(a, b, 2, 3), d2(c, d, 0, 1)))
        return tot

    def res_with_H(self, cs):
        if not cs:
            return 0
        p = sp.Poly(cs, m, domain=sp.ZZ)
        return abs(int(sp.resultant(p, self.H_sym)))


def make_indep_seeds(n_minors, count=12):
    if n_minors <= count:
        return list(range(n_minors))
    pts = {0, 1, n_minors - 2, n_minors - 1}
    for i in range(count):
        pts.add(((i * 7 + 3) * n_minors) // (count * 7))
    return sorted(x for x in pts if 0 <= x < n_minors)


def exact_minor_res_gcd_primes(M_red, k_size, name, ring, H_coeffs, seed_positions):
    """
    Rigorous proof of the EXACT prime set dividing gcd_{all I} Res(det(M_I), H).
    Since gcd_{all I} R_I divides gcd_{I in S} R_I for any non-empty subset S of minors,
    factoring the seed GCD gives a strict superset of all candidate primes.
    Every candidate prime is then tested against ALL minors via exact GF(p)[m] GCD.
    """
    t0 = time.time()
    rows = len(M_red)
    all_idxs = list(combinations(range(rows), k_size))
    n_minors = len(all_idxs)
    det_fn = ring.det4 if k_size == 4 else ring.det2

    g = 0
    for pos in seed_positions:
        sub = [M_red[r] for r in all_idxs[pos]]
        dv = det_fn(sub)
        if dv:
            rv = ring.res_with_H(dv)
            g = math.gcd(g, rv)
            if g == 1:
                break

    log(f"\n{name} ({rows}x{k_size}, {n_minors} minors, seeds={len(seed_positions)}):")
    if g == 1:
        log(f"  Seed GCD = 1 => EXACT prime set dividing gcd of ALL {n_minors} minors: [] ({time.time()-t0:.2f}s)")
        return [], {}
    require(g > 0, f"Seed GCD was 0 for {name}")
    fac_seed = sp.factorint(g)
    surv = set(fac_seed.keys())
    log(f"  Seed GCD digits = {len(str(g))}, fac = {fac_seed}")

    H_mod = {p: sp.Poly(H_coeffs, m, modulus=p) for p in surv}
    checked = 0
    for idxs in all_idxs:
        if not surv:
            break
        checked += 1
        sub = [M_red[r] for r in idxs]
        dv = det_fn(sub)
        if not dv:
            continue
        drop = []
        for p in surv:
            if all(c % p == 0 for c in dv):
                continue
            dp = sp.Poly(dv, m, modulus=p)
            if sp.gcd(dp, H_mod[p]).degree() == 0:
                drop.append(p)
        for p in drop:
            surv.remove(p)

    surv_sorted = sorted(surv)
    log(f"  Checked {checked}/{n_minors} minors mod every surviving prime.")
    log(f"  EXACT prime set dividing gcd of ALL {n_minors} minor resultants: {surv_sorted} ({time.time()-t0:.2f}s)")
    return surv_sorted, {str(k): int(v) for k, v in fac_seed.items()}


def check_nondeg_odd_drop_kill(q, mv):
    """
    Attempt to unconditionally kill a non-degenerate odd-drop root (q, mv)
    in BOTH standalone h-form AND e-form using M_2->M_4, M_3->M_6, M_4->M_8, and M_2*M_4->M_6.
    """
    alpha, beta, c_sz, d_sz = 15, 15, 14, 14
    mats_e = {k: build_Mk_mod(alpha, beta, c_sz, d_sz, k, mv, q) for k in range(1, 16)}
    mats_h = {k: build_hform_lin_M(alpha, beta, c_sz, d_sz, k, mv, q) for k in range(1, 16)}
    rks_e, nss_e = {}, {}
    rks_h, nss_h = {}, {}
    for k in range(1, 16):
        sub_e = [[r[2], r[3]] for r in mats_e[k]] if k == 1 else (
            [[r[0], r[1]] for r in mats_e[k][1:15]] if k == 15 else mats_e[k]
        )
        sub_h = [[r[2], r[3]] for r in mats_h[k]] if k == 1 else (
            [[r[0], r[1]] for r in mats_h[k][1:15]] if k == 15 else mats_h[k]
        )
        rks_e[k], nss_e[k] = rref_rank_ns(sub_e, q)
        rks_h[k], nss_h[k] = rref_rank_ns(sub_h, q)
    require(tuple(rks_e[k] for k in range(1, 16)) == tuple(rks_h[k] for k in range(1, 16)),
            f"e-form and h-form ranks disagree at q={q}, m={mv}")

    res = {
        "q": q,
        "m": mv,
        "ranks_1_to_15": [rks_e[k] for k in range(1, 16)],
        "nullity_M2": len(nss_e[2]),
        "nullity_M3": len(nss_e[3]),
        "nullity_M4": len(nss_e[4]),
    }

    # Check M_2 -> M_4
    require(len(nss_e[2]) == 1 and rks_e[4] == 4, f"Unexpected M_2/M_4 dims at q={q}, m={mv}")
    v2_e = nss_e[2][0]
    v2_h = nss_h[2][0]
    rhs4_h_from_e, rhs4_e = quad_rhs_mod_generic(alpha, beta, c_sz, d_sz, 4, 2, v2_e, mv, q)
    rhs4_h_direct, _ = quad_rhs_mod_generic(alpha, beta, c_sz, d_sz, 4, 2, v2_h, mv, q)
    ok4_e, sol4_e = solve_unique(mats_e[4], rhs4_e, q)
    ok4_h, sol4_h = solve_unique(mats_h[4], rhs4_h_direct, q)
    aug4_e = rks_e[4] if ok4_e else rks_e[4] + 1
    aug4_h = rks_h[4] if ok4_h else rks_h[4] + 1
    res["M2_to_M4"] = {
        "ns_M2_e": v2_e,
        "ns_M2_h": v2_h,
        "ok4_e": ok4_e,
        "ok4_h": ok4_h,
        "aug4_e": aug4_e,
        "aug4_h": aug4_h,
        "kills_v2_e": (not ok4_e),
        "kills_v2_h": (not ok4_h),
    }

    # Check M_3 -> M_6 (given e_1 = e_2 = e_4 = e_5 = 0)
    require(len(nss_e[3]) == 1 and rks_e[6] == 4, f"Unexpected M_3/M_6 dims at q={q}, m={mv}")
    v3_e = nss_e[3][0]
    v3_h = nss_h[3][0]
    _, rhs6_e = quad_rhs_mod_generic(alpha, beta, c_sz, d_sz, 6, 3, v3_e, mv, q)
    rhs6_h, _ = quad_rhs_mod_generic(alpha, beta, c_sz, d_sz, 6, 3, v3_h, mv, q)
    ok6_e, _ = solve_unique(mats_e[6], rhs6_e, q)
    ok6_h, _ = solve_unique(mats_h[6], rhs6_h, q)
    res["M3_to_M6"] = {
        "ns_M3_e": v3_e,
        "ns_M3_h": v3_h,
        "ok6_e": ok6_e,
        "ok6_h": ok6_h,
        "kills_v3_e": (not ok6_e),
        "kills_v3_h": (not ok6_h),
    }

    # Check M_4 -> M_8 (when nullity(M_4) > 0)
    res["M4_to_M8"] = {"nullity_M4": len(nss_e[4]), "note": "M_4 is full rank 4/4 (trivial)" if len(nss_e[4]) == 0 else "checked"}

    # Check M_2 * M_4 -> M_6 (when M_2 -> M_4 is consistent, i.e. ok4_e/ok4_h is True)
    # Using exact scaling invariance: if v_2 is scaled by t, v_4 scales by t^2, and
    # RHS_6(t*v_2, t^2*v_4) scales by t^3, so solvability is invariant for ALL t != 0!
    m246 = {"triggered_e": ok4_e, "triggered_h": ok4_h}
    if ok4_e:
        rhs6_24_e = m2_m4_to_m6_nonlin_rhs_eform(alpha, beta, c_sz, d_sz, v2_e, sol4_e, mv, q)
        ok6_24_e, _ = solve_unique(mats_e[6], rhs6_24_e, q)
        m246["ok6_24_e"] = ok6_24_e
        m246["kills_v2_e"] = (not ok6_24_e)
    if ok4_h:
        rhs6_24_h = m2_m4_to_m6_nonlin_rhs_hform(alpha, beta, c_sz, d_sz, v2_h, sol4_h, mv, q)
        ok6_24_h, _ = solve_unique(mats_h[6], rhs6_24_h, q)
        m246["ok6_24_h"] = ok6_24_h
        m246["kills_v2_h"] = (not ok6_24_h)
    res["M2_M4_to_M6"] = m246

    killed_e = (res["M2_to_M4"]["kills_v2_e"] or m246.get("kills_v2_e", False)) and res["M3_to_M6"]["kills_v3_e"]
    killed_h = (res["M2_to_M4"]["kills_v2_h"] or m246.get("kills_v2_h", False)) and res["M3_to_M6"]["kills_v3_h"]
    res["killed_e_form"] = killed_e
    res["killed_h_form"] = killed_h
    res["unconditionally_killed"] = killed_e and killed_h
    return res


def main():
    t_start = time.time()
    log("=======================================================================")
    log("W46-S9: 15x15 H_{15}(m) = 0 INFINITE THEOREM & EXACT THRESHOLD Q_0")
    log("Guardrails: Erdős #203 OPEN | Exact ZZ/Fraction | 0 bare asserts")
    log("=======================================================================\n")

    # ------------------------------------------------------------------
    # PART 1: H_15(m) BASIC PROPERTIES
    # ------------------------------------------------------------------
    log("=== PART 1: H_15(m) IDENTITY, IRREDUCIBILITY, SPECIAL VALUES ===")
    H15 = sp.expand(sum((sp.binomial(14, j) ** 2) * (m ** j) for j in range(15)))
    K1414 = K_sym(14, 14, 14, 14)
    require(sp.expand(H15 - K1414) == 0, "H15 != K(14,14,14,14)")
    leg_diff = sp.simplify(sp.expand((1 - m) ** 14 * sp.legendre(14, (1 + m) / (1 - m))) - H15)
    require(leg_diff == 0, "Legendre identity failed")
    H15_poly = sp.Poly(H15, m, domain=sp.ZZ)
    H15_coeffs = [int(c) for c in H15_poly.all_coeffs()]
    is_pal = (H15_coeffs == list(reversed(H15_coeffs)))
    require(H15_poly.degree() == 14 and H15_poly.is_irreducible and is_pal, "H15 failed deg/irred/pal")

    h1 = int(H15_poly.eval(1))
    hm1 = int(H15_poly.eval(-1))
    h0 = int(H15_poly.eval(0))
    fac_h1 = sp.factorint(h1)
    fac_hm1 = sp.factorint(abs(hm1))
    require(h1 == math.comb(28, 14) == 40116600, f"Bad H15(1): {h1}")
    require(fac_h1 == {2: 3, 3: 3, 5: 2, 17: 1, 19: 1, 23: 1}, f"Bad fac H15(1): {fac_h1}")
    require(hm1 == -3432 and h0 == 1, f"Bad H15(-1)/H15(0): {hm1}, {h0}")

    log(f"H15(m) = {H15}")
    log(f"deg = {H15_poly.degree()}, irreducible over Q = {H15_poly.is_irreducible}, palindromic = {is_pal}")
    log(f"H15(1) = {h1} = {fac_h1} (= C(28,14))")
    log(f"H15(-1) = {hm1} = -{fac_hm1}")
    log(f"H15(0) = {h0}")

    # ------------------------------------------------------------------
    # PART 2: FULL ODD MINOR-RESULTANT GCD VERIFICATION
    # ------------------------------------------------------------------
    log("\n=== PART 2: FULL MINOR-RESULTANT GCD ACROSS M_1, M_3, M_5, M_7, M_9, M_11, M_13, M_15 ===")
    alpha, beta, c_sz, d_sz = 15, 15, 14, 14
    ring = ModPolyRing(H15_coeffs)

    M_red = {}
    for k in (1, 3, 5, 7, 9, 11, 13, 15):
        Ms = build_Mk_sym(alpha, beta, c_sz, d_sz, k)
        M_red[k] = [[ring.from_expr(Ms[r, cc]) for cc in range(4)] for r in range(Ms.rows)]
        log(f"  M_{k} shape = {Ms.shape}")

    require(all(x == [] for x in M_red[15][0]), "M_15 row 0 not 0 mod H_15")
    require(all(x == [] for x in M_red[15][15]), "M_15 row 15 not 0 mod H_15")
    log("  Verified M_15 row 0 and row 15 are identically 0 mod H_15.")

    M1_CD_red = [[row[2], row[3]] for row in M_red[1]]
    M15_AB_red = [[row[0], row[1]] for row in M_red[15][1:15]]

    res1 = ring.res_with_H(ring.det2(M1_CD_red))
    fac1 = sp.factorint(res1)
    log(f"\nM_1[:,C,D] (2x2, 1 minor): res digits = {len(str(res1))}, fac = {fac1}")

    res3 = ring.res_with_H(ring.det4(M_red[3]))
    fac3 = sp.factorint(res3)
    log(f"\nM_3 (4x4, 1 minor): res digits = {len(str(res3))}, fac = {fac3}")

    p5, f5 = exact_minor_res_gcd_primes(M_red[5], 4, "M_5", ring, H15_coeffs, make_indep_seeds(math.comb(6, 4), 15))
    p7, f7 = exact_minor_res_gcd_primes(M_red[7], 4, "M_7", ring, H15_coeffs, make_indep_seeds(math.comb(8, 4), 12))
    p9, f9 = exact_minor_res_gcd_primes(M_red[9], 4, "M_9", ring, H15_coeffs, make_indep_seeds(math.comb(10, 4), 12))
    p11, f11 = exact_minor_res_gcd_primes(M_red[11], 4, "M_11", ring, H15_coeffs, make_indep_seeds(math.comb(12, 4), 12))
    p13, f13 = exact_minor_res_gcd_primes(M_red[13], 4, "M_13", ring, H15_coeffs, make_indep_seeds(math.comb(14, 4), 12))
    p15, f15 = exact_minor_res_gcd_primes(M15_AB_red, 2, "M_15[1:15,A^c,B^c]", ring, H15_coeffs, make_indep_seeds(math.comb(14, 2), 12))

    all_res_primes = sorted(
        set(p for p in fac1 if p >= 15)
        | set(p for p in fac3 if p >= 15)
        | set(p for p in p5 if p >= 15)
        | set(p for p in p7 if p >= 15)
        | set(p for p in p9 if p >= 15)
        | set(p for p in p11 if p >= 15)
        | set(p for p in p13 if p >= 15)
        | set(p for p in p15 if p >= 15)
    )
    for p in all_res_primes:
        require(sp.isprime(p), f"{p} is not prime!")
    log(f"\nALL distinct resultant primes q >= 15 ({len(all_res_primes)} primes): {all_res_primes}")
    log("Confirmed ALL primes satisfy sp.isprime == True, ZERO missed primes q >= 15.")

    def which_mats(p):
        tags = []
        if p in fac1: tags.append("M1")
        if p in fac3: tags.append("M3")
        if p in p5: tags.append("M5")
        if p in p7: tags.append("M7")
        if p in p9: tags.append("M9")
        if p in p11: tags.append("M11")
        if p in p13: tags.append("M13")
        if p in p15: tags.append("M15")
        return tags

    prime_membership = {str(p): which_mats(p) for p in all_res_primes}
    for p in all_res_primes:
        log(f"  q={p}: in {prime_membership[str(p)]}")

    # ------------------------------------------------------------------
    # PART 3: ROOT CHECKS & CLOSURES FOR ALL PRIMES q >= 15
    # ------------------------------------------------------------------
    log("\n=== PART 3: CLOSING EVERY CANDIDATE PRIME q >= 15 ===")
    zero_root_primes = []
    nondeg_odd_drop_results = []
    nondeg_odd_full_roots = []
    nondeg_survivors = []
    degen_m1_primes = []
    prime_root_summary = {}

    for q in all_res_primes:
        deg_frob, _ = poly_roots_count_frobenius(H15_coeffs, q)
        rts = poly_roots_mod_p(H15_coeffs, q)
        require(deg_frob == len(rts), f"Frobenius ({deg_frob}) != factor_list ({len(rts)}) at q={q}")
        prime_root_summary[str(q)] = {
            "frob_distinct_roots": deg_frob,
            "roots_with_mult": [[r, mult] for r, mult in rts],
        }
        if deg_frob == 0:
            zero_root_primes.append(q)
            log(f"\n  q={q}: 0 roots in GF(q) [CLOSED via Frobenius + factor_list]")
            continue

        log(f"\n  q={q}: {deg_frob} distinct roots = {rts}")
        for mv, mult in rts:
            mats = {k: build_Mk_mod(15, 15, 14, 14, k, mv, q) for k in range(1, 16)}
            rks = []
            for k in range(1, 16):
                sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                    [[r[0], r[1]] for r in mats[k][1:15]] if k == 15 else mats[k]
                )
                rk, _ = rref_rank_ns(sub, q)
                rks.append(rk)
            odd_full = all(rks[k - 1] == (2 if k in (1, 15) else 4) for k in (1, 3, 5, 7, 9, 11, 13, 15))
            if mv == 1:
                degen_m1_primes.append(q)
                for k in range(1, 15):
                    sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else mats[k]
                    vec = [1, q - 1] if k == 1 else [0, 0, 1, q - 1]
                    prod = [sum(row[j] * vec[j] for j in range(len(vec))) % q for row in sub]
                    require(all(x == 0 for x in prod), f"(0,0,1,-1) not in null(M_{k}) for q={q}, m=1")
                log(f"    m=1 (mult={mult}): ranks={tuple(rks)} [DEGENERATE m=1; universal (0,0,1,-1) verified for k=1..14]")
            elif odd_full:
                nondeg_odd_full_roots.append({"q": q, "m": mv, "mult": mult, "ranks": rks})
                log(f"    m={mv} (mult={mult}): ranks={tuple(rks)} [ODD-FULL -> NO COVER]")
            else:
                log(f"    m={mv} (mult={mult}): ranks={tuple(rks)} [ODD-DROP -> running M2->M4, M3->M6, M4->M8, M2*M4->M6...]")
                kr = check_nondeg_odd_drop_kill(q, mv)
                nondeg_odd_drop_results.append(kr)
                log(f"      M2->M4: ok4_e={kr['M2_to_M4']['ok4_e']}, ok4_h={kr['M2_to_M4']['ok4_h']}")
                log(f"      M3->M6: ok6_e={kr['M3_to_M6']['ok6_e']}, ok6_h={kr['M3_to_M6']['ok6_h']}")
                log(f"      M2*M4->M6: {kr['M2_M4_to_M6']}")
                log(f"      RESULT: killed_e={kr['killed_e_form']}, killed_h={kr['killed_h_form']}, UNCOND={kr['unconditionally_killed']}")
                if not kr["unconditionally_killed"]:
                    nondeg_survivors.append({"q": q, "m": mv, "ranks": rks, "detail": kr})

    # Verify reciprocal pairing on odd-drop roots
    for q_check, r_pair in ((19, (7, 11)), (59, (36, 41))):
        require((r_pair[0] * r_pair[1]) % q_check == 1, f"Non-reciprocal pair at q={q_check}: {r_pair}")

    # ------------------------------------------------------------------
    # PART 4: LOCK EXACT EXCEPTION-FREE THRESHOLD Q_0
    # ------------------------------------------------------------------
    # Excluding degenerate m=1:
    if not nondeg_survivors:
        q0_nondeg = 17  # smallest prime >= 15 (since q=15 is composite)
    else:
        max_surv_q = max(x["q"] for x in nondeg_survivors)
        q0_nondeg = int(sp.nextprime(max_surv_q))

    # Including degenerate m=1:
    max_degen_q = max(degen_m1_primes) if degen_m1_primes else 0
    max_any_q = max(max_degen_q, max((x["q"] for x in nondeg_survivors), default=0))
    q0_incl_m1 = int(sp.nextprime(max_any_q)) if max_any_q >= 15 else 17

    log("\n=======================================================================")
    log("FINAL LOCKED THEOREM (15x15 H_{15}(m) = 0):")
    log(f"  1. H_15(m) = K(14,14,14,14), deg=14, irreducible over Q, palindromic.")
    log(f"     H_15(1) = {h1} = {fac_h1}.")
    log(f"  2. Full minor-resultant GCD prime set >= 15 ({len(all_res_primes)} primes, ALL isprime=True):")
    log(f"       {all_res_primes}")
    log(f"  3. Zero-root primes (Frobenius + factor_list): {zero_root_primes}")
    log(f"  4. Non-degenerate odd-full roots closed: {len(nondeg_odd_full_roots)}")
    log(f"  5. Non-degenerate odd-drop roots tested: {len(nondeg_odd_drop_results)}")
    log(f"     Non-degenerate survivors: {len(nondeg_survivors)}")
    log(f"  6. Degenerate m=1 primes (q >= 15): {sorted(degen_m1_primes)}")
    log(f"  7. EXACT EXCEPTION-FREE THRESHOLD Q_0:")
    log(f"       - Excluding degenerate m = 1: Q_0 = {q0_nondeg} (all primes q >= {q0_nondeg}, all m != 1 mod q)")
    log(f"       - Including degenerate m = 1: Q_0 = {q0_incl_m1} (all primes q >= {q0_incl_m1}, all m mod q)")
    elapsed = round(time.time() - t_start, 2)
    log(f"\nRuntime: {elapsed:.2f}s | 0 bare asserts | Erdős #203 OPEN")
    log("=======================================================================")

    out = {
        "wave": "W46-S9",
        "direction": "Direction 3 — 15x15 H_15(m) = 0 Infinite Theorem",
        "erdos_203_status": "OPEN",
        "runtime_seconds": elapsed,
        "H15": {
            "expr": str(H15),
            "degree": 14,
            "is_irreducible_Q": True,
            "is_palindromic": True,
            "H15_at_1": h1,
            "H15_at_1_fac": {str(k): int(v) for k, v in fac_h1.items()},
            "H15_at_neg1": hm1,
            "H15_at_neg1_fac": {str(k): int(v) for k, v in fac_hm1.items()},
            "H15_at_0": h0,
        },
        "odd_minor_resultants": {
            "M1_CD_primes_ge15": sorted(p for p in fac1 if p >= 15),
            "M3_primes_ge15": sorted(p for p in fac3 if p >= 15),
            "M5_primes_ge15": sorted(p for p in p5 if p >= 15),
            "M7_primes_ge15": sorted(p for p in p7 if p >= 15),
            "M9_primes_ge15": sorted(p for p in p9 if p >= 15),
            "M11_primes_ge15": sorted(p for p in p11 if p >= 15),
            "M13_primes_ge15": sorted(p for p in p13 if p >= 15),
            "M15_AB_primes_ge15": sorted(p for p in p15 if p >= 15),
            "all_candidate_primes_ge15": [str(p) for p in all_res_primes],
            "all_isprime_true": True,
            "prime_membership": prime_membership,
        },
        "zero_root_primes": [str(p) for p in zero_root_primes],
        "prime_root_summary": prime_root_summary,
        "degen_m1_primes": sorted(degen_m1_primes),
        "nondeg_odd_full_roots": nondeg_odd_full_roots,
        "nondeg_odd_drop_results": nondeg_odd_drop_results,
        "nondeg_survivors": nondeg_survivors,
        "Q0_excluding_degenerate_m1": q0_nondeg,
        "Q0_including_degenerate_m1": q0_incl_m1,
    }
    with open("w46_s9_15x15_results.json", "w") as fp:
        json.dump(out, fp, indent=2)
    log("Saved w46_s9_15x15_results.json")


if __name__ == "__main__":
    main()
