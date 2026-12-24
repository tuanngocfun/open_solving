import math
import time
from itertools import combinations
import sympy as sp

m = sp.Symbol('m')

def log(msg=""):
    print(msg, flush=True)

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

def to_coeffs(expr):
    p = sp.Poly(expr, m, domain=sp.ZZ)
    return [int(c) for c in p.all_coeffs()]

def poly_eval_mod(poly_coeffs, val, q):
    res = 0
    for c in poly_coeffs:
        res = (res * val + c) % q
    return res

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
    poly = sp.Poly(coeffs, m, modulus=p)
    roots = []
    for fac, exp in poly.factor_list()[1]:
        if fac.degree() == 1:
            fc = fac.all_coeffs()
            a = int(fc[0]) % p
            b = int(fc[1]) % p
            r = (-b * pow(a, -1, p)) % p
            roots.append(r)
    return sorted(roots)

# Fast ZZ[m] / (H) arithmetic where H is monic (exact!)
class ModPolyRing:
    def __init__(self, H_coeffs_high):
        # H_coeffs_high: [1, c_{d-1}, ..., c_0]
        self.d = len(H_coeffs_high) - 1
        self.H = H_coeffs_high
        self.H_low = [-c for c in H_coeffs_high[1:]]
        self.H_sym = sp.Poly(H_coeffs_high, m, domain=sp.ZZ)

    def from_expr(self, expr):
        p = sp.Poly(expr, m, domain=sp.ZZ)
        _, r = sp.div(p, self.H_sym, domain=sp.ZZ)
        cs = [int(c) for c in r.all_coeffs()]
        if cs == [0]:
            return []
        return cs

    def add(self, a, b):
        if not a: return b
        if not b: return a
        la, lb = len(a), len(b)
        L = max(la, lb)
        res = [0] * L
        for i in range(la): res[L - la + i] += a[i]
        for i in range(lb): res[L - lb + i] += b[i]
        idx = 0
        while idx < L and res[idx] == 0:
            idx += 1
        return res[idx:]

    def sub(self, a, b):
        return self.add(a, [-x for x in b])

    def mul(self, a, b):
        if not a or not b: return []
        la, lb = len(a), len(b)
        prod = [0] * (la + lb - 1)
        for i in range(la):
            ai = a[i]
            if ai:
                for j in range(lb):
                    prod[i + j] += ai * b[j]
        # Reduce mod monic H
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
        # Laplace expansion along first two rows (6 pairs)
        a = M[0]
        b = M[1]
        c = M[2]
        d = M[3]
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

def fast_minor_res_gcd_primes(M_red, k_size, name, ring, H_coeffs, n_seeds=8):
    t0 = time.time()
    rows = len(M_red)
    all_idxs = list(combinations(range(rows), k_size))
    n_minors = len(all_idxs)
    det_fn = ring.det4 if k_size == 4 else ring.det2

    # Compute exact ZZ resultant on well-spread seed minors to shrink g quickly
    step = max(1, n_minors // n_seeds)
    seed_pos = sorted(set(list(range(0, n_minors, step)) + [n_minors - 1]))
    g = 0
    for pos in seed_pos:
        sub = [M_red[r] for r in all_idxs[pos]]
        dv = det_fn(sub)
        if dv:
            rv = ring.res_with_H(dv)
            g = math.gcd(g, rv)
            if g == 1:
                break
    log(f"\n{name} ({rows}x{k_size}, {n_minors} minors):")
    if g == 1:
        log(f"  Seed GCD hit 1 early! EXACT prime set dividing gcd of ALL {n_minors} minor resultants: [] ({time.time()-t0:.2f}s)")
        return [], {}
    fac_seed = sp.factorint(g) if g > 1 else {}
    surv = set(fac_seed.keys())
    log(f"  Seed ({len(seed_pos)} minors) GCD = {g}")
    log(f"  Seed GCD fac = {fac_seed} ({time.time()-t0:.2f}s)")

    # Verify every surviving prime across ALL remaining minors via exact GF(p)[m] GCD
    H_mod = {p: sp.Poly(H_coeffs, m, modulus=p) for p in surv}
    seed_set = set(seed_pos)
    for pos, idxs in enumerate(all_idxs):
        if not surv:
            break
        if pos in seed_set:
            continue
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
    log(f"  EXACT prime set dividing gcd of ALL {n_minors} minor resultants: {surv_sorted} ({time.time()-t0:.2f}s)")
    return surv_sorted, fac_seed

def main():
    t_start = time.time()
    log("=== TASK 1: H_13(m), IRREDUCIBILITY, AND LEGENDRE IDENTITY ===")
    H13 = sp.expand(sum((sp.binomial(12, j) ** 2) * (m ** j) for j in range(13)))
    K1212 = K_sym(12, 12, 12, 12)
    log(f"H13(m) = {H13}")
    log(f"H13 - K(12,12,12,12) = {sp.expand(H13 - K1212)}")
    fl = sp.factor_list(H13)
    log(f"Factor list over Q: {fl}")
    is_irred = (len(fl[1]) == 1 and fl[1][0][1] == 1 and sp.degree(fl[1][0][0], m) == 12)
    log(f"Irreducible over Q?: {is_irred}")

    leg_rhs = sp.expand((1 - m)**12 * sp.legendre(12, (1 + m) / (1 - m)))
    log(f"(1-m)^12 * P_12((1+m)/(1-m)) - H13(m) = {sp.simplify(leg_rhs - H13)}")
    h0 = int(H13.subs(m, 0))
    h1 = int(H13.subs(m, 1))
    hm1 = int(H13.subs(m, -1))
    log(f"H13(0) = {h0}")
    log(f"H13(1) = {h1} = {sp.factorint(h1)}")
    log(f"H13(-1) = {hm1} = {sp.factorint(abs(hm1))}")

    log("\n=== TASK 2: EXACT RESULTANTS / MINOR GCD PRIME SETS (MOD H_13) ===")
    alpha, beta, c, d = 13, 13, 12, 12
    H13_coeffs = to_coeffs(H13)
    ring = ModPolyRing(H13_coeffs)

    def build_Mk_red(k):
        M = build_Mk(alpha, beta, c, d, k)
        return M, [[ring.from_expr(M[r, cc]) for cc in range(4)] for r in range(M.rows)]

    M1, M1_red = build_Mk_red(1)
    M3, M3_red = build_Mk_red(3)
    M5, M5_red = build_Mk_red(5)
    M7, M7_red = build_Mk_red(7)
    M9, M9_red = build_Mk_red(9)
    M11, M11_red = build_Mk_red(11)
    M13, M13_red = build_Mk_red(13)
    log(f"Shapes: M1={M1.shape}, M3={M3.shape}, M5={M5.shape}, M7={M7.shape}, M9={M9.shape}, M11={M11.shape}, M13={M13.shape}")
    log(f"M13 row 0 mod H13: {M13_red[0]}")
    log(f"M13 row 13 mod H13: {M13_red[13]}")

    # M1[:, C, D]
    M1_CD_red = [[row[2], row[3]] for row in M1_red]
    d1 = ring.det2(M1_CD_red)
    res1 = ring.res_with_H(d1)
    t_f1 = time.time()
    fac1 = sp.factorint(res1)
    log(f"\nM_1[:,C,D] (2x2): exact Res = {res1}")
    log(f"  Fac = {fac1} ({time.time()-t_f1:.2f}s)")

    # M3 (4x4)
    d3 = ring.det4(M3_red)
    res3 = ring.res_with_H(d3)
    t_f3 = time.time()
    fac3 = sp.factorint(res3)
    log(f"\nM_3 (4x4): exact Res = {res3}")
    log(f"  Fac = {fac3} ({time.time()-t_f3:.2f}s)")

    # M5, M7, M9, M11, M13
    p5, _ = fast_minor_res_gcd_primes(M5_red, 4, "M_5", ring, H13_coeffs, n_seeds=10)
    p7, _ = fast_minor_res_gcd_primes(M7_red, 4, "M_7", ring, H13_coeffs, n_seeds=10)
    p9, _ = fast_minor_res_gcd_primes(M9_red, 4, "M_9", ring, H13_coeffs, n_seeds=10)
    p11, _ = fast_minor_res_gcd_primes(M11_red, 4, "M_11", ring, H13_coeffs, n_seeds=10)
    M13_AB_red = [[row[0], row[1]] for row in M13_red[1:13]]
    p13, _ = fast_minor_res_gcd_primes(M13_AB_red, 2, "M_13[1:13,A^c,B^c]", ring, H13_coeffs, n_seeds=10)

    log("\n=== TASK 3: FILTER ALL RESULTANT PRIMES q >= 13 WITH H_13 ROOTS IN GF(q) ===")
    all_res_primes = sorted(
        set([13])
        | set(p for p in fac1 if p >= 13)
        | set(p for p in fac3 if p >= 13)
        | set(p for p in p5 if p >= 13)
        | set(p for p in p7 if p >= 13)
        | set(p for p in p9 if p >= 13)
        | set(p for p in p11 if p >= 13)
        | set(p for p in p13 if p >= 13)
    )
    log(f"All distinct resultant primes q >= 13 ({len(all_res_primes)}): {all_res_primes}")

    def which_matrices(p):
        tags = []
        if p in fac1: tags.append("M1")
        if p in fac3: tags.append("M3")
        if p in p5: tags.append("M5")
        if p in p7: tags.append("M7")
        if p in p9: tags.append("M9")
        if p in p11: tags.append("M11")
        if p in p13: tags.append("M13")
        return tags

    surviving = []
    for p in all_res_primes:
        roots = poly_roots_mod_p(H13_coeffs, p)
        tags = which_matrices(p)
        if roots:
            log(f"  q={p} (in {tags}): {len(roots)} root(s) = {roots}")
            for r in roots:
                rk1 = matrix_rank_mod(M1_CD_red, r, p)
                rk3 = matrix_rank_mod(M3_red, r, p)
                rk5 = matrix_rank_mod(M5_red, r, p)
                rk7 = matrix_rank_mod(M7_red, r, p)
                rk9 = matrix_rank_mod(M9_red, r, p)
                rk11 = matrix_rank_mod(M11_red, r, p)
                rk13 = matrix_rank_mod(M13_AB_red, r, p)
                drop = (rk1 < 2 or rk3 < 4 or rk5 < 4 or rk7 < 4 or rk9 < 4 or rk11 < 4 or rk13 < 2)
                mark = " *** DROP ***" if drop else " (FULL)"
                log(f"    m={r}: rks=({rk1}/2, {rk3}/4, {rk5}/4, {rk7}/4, {rk9}/4, {rk11}/4, {rk13}/2){mark}")
                if drop:
                    surviving.append((p, r, (rk1, rk3, rk5, rk7, rk9, rk11, rk13)))
        else:
            log(f"  q={p} (in {tags}): NO roots in GF({p})")

    log(f"\nTotal surviving (q, m) rank-drop exceptions with q >= 13: {len(surviving)}")
    for item in surviving:
        log(f"  {item}")
    surv_15 = [item for item in surviving if item[0] >= 15]
    log(f"Total surviving (q, m) rank-drop exceptions with q >= 15: {len(surv_15)}")
    if not surv_15:
        log("THRESHOLD Q_0 = 15 (NO COVER for all primes q >= 15)")
    else:
        max_q = max(item[0] for item in surv_15)
        log(f"MAX exception prime = {max_q}")
    log(f"Total runtime: {time.time() - t_start:.2f}s")

if __name__ == "__main__":
    main()
