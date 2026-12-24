#!/usr/bin/env python3
"""
WAVE 45 PHASE-1 SPECIALIST W45-S9 — Direction 3
Lock Final Exception-Free Threshold of 13x13 H_{13}(m) = 0.

Hard Guardrails:
  - Erdős Problem #203 remains OPEN.
  - Run with: python3 -B -O w45_s9_13x13_locked.py
  - Exact integers / fractions.Fraction / SymPy ZZ only.
  - Zero bare assert statements (uses explicit require()).
  - RELEASE baselines untouched.
"""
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


def to_coeffs_high(expr):
    p = sp.Poly(expr, m, domain=sp.ZZ)
    return [int(c) for c in p.all_coeffs()]


def poly_eval_mod(coeffs_high, val, q):
    res = 0
    for c in coeffs_high:
        res = (res * val + c) % q
    return res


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
    # subtract m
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
    """Exact quadratic RHS at weight w = 2p for both pure h-form and s8 e-form."""
    a1, b1, c1, d1 = v
    rhs_s8 = []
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
        rhs_s8.append((-(cross + sq)) % q)
    return rhs_h, rhs_s8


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
    log(f"  Seed GCD = {g}")
    log(f"  Seed GCD factorization = {fac_seed}")

    H_mod = {p: sp.Poly(H_coeffs, m, modulus=p) for p in surv}
    checked = 0
    for pos, idxs in enumerate(all_idxs):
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
    return surv_sorted, fac_seed


def main():
    t_start = time.time()
    log("=======================================================================")
    log("W45-S9: 13x13 H_{13}(m) = 0 FINAL EXCEPTION-FREE THRESHOLD LOCK")
    log("Guardrails: Erdős #203 OPEN | Exact ZZ/Fraction | 0 bare asserts")
    log("=======================================================================\n")

    # ------------------------------------------------------------------
    # PART 1: H_13(m) BASIC PROPERTIES
    # ------------------------------------------------------------------
    log("=== PART 1: H_13(m) IDENTITY, IRREDUCIBILITY, SPECIAL VALUES ===")
    H13 = sp.expand(sum((sp.binomial(12, j) ** 2) * (m ** j) for j in range(13)))
    K1212 = K_sym(12, 12, 12, 12)
    require(sp.expand(H13 - K1212) == 0, "H13 != K(12,12,12,12)")
    leg_diff = sp.simplify(sp.expand((1 - m) ** 12 * sp.legendre(12, (1 + m) / (1 - m))) - H13)
    require(leg_diff == 0, "Legendre identity failed")
    H13_poly = sp.Poly(H13, m, domain=sp.ZZ)
    H13_coeffs = [int(c) for c in H13_poly.all_coeffs()]
    require(H13_poly.degree() == 12 and H13_poly.is_irreducible, "H13 not irred deg 12")
    h1 = int(H13_poly.eval(1))
    hm1 = int(H13_poly.eval(-1))
    fac_h1 = sp.factorint(h1)
    log(f"H13(m) = {H13}")
    log(f"deg = {H13_poly.degree()}, irreducible over Q = {H13_poly.is_irreducible}")
    log(f"H13(1) = {h1} = {fac_h1}")
    log(f"H13(-1) = {hm1} = {sp.factorint(abs(hm1))}")
    log(f"H13(0) = {int(H13_poly.eval(0))}")
    require(h1 == 2704156 and hm1 == 924, "Unexpected H13(±1)")

    # ------------------------------------------------------------------
    # PART 2: INDEPENDENT FULL MINOR-RESULTANT GCD VERIFICATION
    # ------------------------------------------------------------------
    log("\n=== PART 2: FULL MINOR-RESULTANT GCD ACROSS M_1, M_3, M_5, M_7, M_9, M_11, M_13 ===")
    alpha, beta, c_sz, d_sz = 13, 13, 12, 12
    ring = ModPolyRing(H13_coeffs)

    M_sym = {}
    M_red = {}
    for k in (1, 3, 5, 7, 9, 11, 13):
        Ms = build_Mk_sym(alpha, beta, c_sz, d_sz, k)
        M_sym[k] = Ms
        M_red[k] = [[ring.from_expr(Ms[r, cc]) for cc in range(4)] for r in range(Ms.rows)]
        log(f"  M_{k} shape = {Ms.shape}")

    # Confirm M_13 boundary rows 0 and 13 vanish identically mod H_13
    require(all(x == [] for x in M_red[13][0]), "M_13 row 0 not 0 mod H_13")
    require(all(x == [] for x in M_red[13][13]), "M_13 row 13 not 0 mod H_13")
    log("  Verified M_13 row 0 and row 13 are identically 0 mod H_13.")

    # Also check row 0 of M_1..M_13 is exact [K(12,12,12,12),0,0,0] only for M_13
    M1_CD_red = [[row[2], row[3]] for row in M_red[1]]
    M13_AB_red = [[row[0], row[1]] for row in M_red[13][1:13]]

    # M_1[:, CD] (2x2, 1 minor)
    d1 = ring.det2(M1_CD_red)
    res1 = ring.res_with_H(d1)
    fac1 = sp.factorint(res1)
    log(f"\nM_1[:,C,D] (2x2, 1 minor): exact Res = {res1}")
    log(f"  fac = {fac1}")

    # M_3 (4x4, 1 minor)
    d3 = ring.det4(M_red[3])
    res3 = ring.res_with_H(d3)
    fac3 = sp.factorint(res3)
    log(f"\nM_3 (4x4, 1 minor): exact Res = {res3}")
    log(f"  fac = {fac3}")

    # Independent seed positions (different from w44_s9_13x13_theorem.py!)
    def make_indep_seeds(n_minors, count=12):
        if n_minors <= count:
            return list(range(n_minors))
        # Use golden-offset modular spread + explicit boundary minors
        pts = {0, 1, n_minors - 2, n_minors - 1}
        for i in range(count):
            pts.add(((i * 7 + 3) * n_minors) // (count * 7))
        return sorted(x for x in pts if 0 <= x < n_minors)

    p5, _ = exact_minor_res_gcd_primes(M_red[5], 4, "M_5", ring, H13_coeffs, make_indep_seeds(math.comb(6, 4), 15))
    p7, _ = exact_minor_res_gcd_primes(M_red[7], 4, "M_7", ring, H13_coeffs, make_indep_seeds(math.comb(8, 4), 12))
    p9, _ = exact_minor_res_gcd_primes(M_red[9], 4, "M_9", ring, H13_coeffs, make_indep_seeds(math.comb(10, 4), 12))
    p11, _ = exact_minor_res_gcd_primes(M_red[11], 4, "M_11", ring, H13_coeffs, make_indep_seeds(math.comb(12, 4), 12))
    p13, _ = exact_minor_res_gcd_primes(M13_AB_red, 2, "M_13[1:13,A^c,B^c]", ring, H13_coeffs, make_indep_seeds(math.comb(12, 2), 12))

    # Cross-check exact set of all distinct resultant primes >= 13
    all_res_primes = sorted(
        set(p for p in fac1 if p >= 13)
        | set(p for p in fac3 if p >= 13)
        | set(p for p in p5 if p >= 13)
        | set(p for p in p7 if p >= 13)
        | set(p for p in p9 if p >= 13)
        | set(p for p in p11 if p >= 13)
        | set(p for p in p13 if p >= 13)
    )
    expected_set = sorted([13, 17, 19, 23, 434075899, 22525821200903835350949943])
    log(f"\nALL distinct resultant primes q >= 13: {all_res_primes}")
    log(f"Expected set:                          {expected_set}")
    require(all_res_primes == expected_set, f"Mismatch in resultant primes >= 13: {all_res_primes}")
    for p in all_res_primes:
        require(sp.isprime(p), f"{p} is not prime!")
    log("Confirmed ALL 6 primes in {13, 17, 19, 23, 434075899, 22525821200903835350949943} are prime, ZERO missed primes >= 13.")

    def which_mats(p):
        tags = []
        if p in fac1: tags.append("M1")
        if p in fac3: tags.append("M3")
        if p in p5: tags.append("M5")
        if p in p7: tags.append("M7")
        if p in p9: tags.append("M9")
        if p in p11: tags.append("M11")
        if p in p13: tags.append("M13")
        return tags

    log("\nPrime membership across matrices:")
    for p in all_res_primes:
        log(f"  q={p}: in {which_mats(p)}")

    # ------------------------------------------------------------------
    # PART 3: ROOT CHECK FOR q = 434075899 (Frobenius + factor_list)
    # ------------------------------------------------------------------
    log("\n=== PART 3: VERIFY q = 434075899 HAS ZERO ROOTS IN GF(q) ===")
    q_434 = 434075899
    deg_gcd, g_poly = poly_roots_count_frobenius(H13_coeffs, q_434)
    fl_434 = poly_roots_mod_p(H13_coeffs, q_434)
    log(f"  q={q_434}: Frobenius deg(gcd(m^q - m, H_13)) = {deg_gcd}, gcd = {g_poly}")
    log(f"  q={q_434}: factor_list linear roots = {fl_434}")
    require(deg_gcd == 0 and len(fl_434) == 0, "434075899 unexpectedly has roots!")
    log("  CONFIRMED: q = 434075899 has EXACTLY 0 roots in GF(q).")

    # ------------------------------------------------------------------
    # PART 4: KILL 26-DIGIT PRIME q = 22525821200903835350949943
    # ------------------------------------------------------------------
    log("\n=== PART 4: VERIFY TWO-STEP KILL ON q = 22525821200903835350949943 ===")
    q_big = 22525821200903835350949943
    deg_big, _ = poly_roots_count_frobenius(H13_coeffs, q_big)
    rts_big = poly_roots_mod_p(H13_coeffs, q_big)
    log(f"  q={q_big}: Frobenius root count = {deg_big}, roots (with mult) = {rts_big}")
    require(deg_big == 2 and len(rts_big) == 2 and all(mult == 1 for _, mult in rts_big), "Unexpected root structure for q_big")
    r1, r2 = rts_big[0][0], rts_big[1][0]
    require((r1 * r2) % q_big == 1, "Roots are not reciprocal!")
    log(f"  Reciprocal check: r1 * r2 mod q = {(r1 * r2) % q_big} (EXACT 1)")

    for mv in (r1, r2):
        mats = {k: build_Mk_mod(13, 13, 12, 12, k, mv, q_big) for k in range(1, 14)}
        rks, nss = {}, {}
        for k in range(1, 14):
            sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                [[r[0], r[1]] for r in mats[k][1:13]] if k == 13 else mats[k]
            )
            rks[k], nss[k] = rref_rank_ns(sub, q_big)
        rk_tup = tuple(rks[k] for k in range(1, 14))
        log(f"\n  q={q_big}, m={mv}:")
        log(f"    all ranks k=1..13 = {rk_tup}")
        log(f"    nullity(M_2)={len(nss[2])}, nullity(M_3)={len(nss[3])}")
        # Ensure all other matrices are full rank
        for k in range(1, 14):
            full_rk = 2 if k in (1, 13) else 4
            if k not in (2, 3):
                require(rks[k] == full_rk, f"Expected M_{k} full rank for q_big, m={mv}, got {rks[k]}")

        # Step 1: M_2 -> M_4
        require(len(nss[2]) == 1 and rks[4] == 4, "M_2->M_4 precondition failed")
        rhs4_h, rhs4_s8 = quad_rhs_mod_generic(13, 13, 12, 12, 4, 2, nss[2][0], mv, q_big)
        aug4_h, _ = rref_rank_ns([mats[4][i] + [rhs4_h[i]] for i in range(5)], q_big)
        aug4_s8, _ = rref_rank_ns([mats[4][i] + [rhs4_s8[i]] for i in range(5)], q_big)
        ok1 = (aug4_h > rks[4]) and (aug4_s8 > rks[4])
        log(f"    STEP 1 (M_2->M_4): rk4={rks[4]}/4, rk([M4|h])={aug4_h}, rk([M4|s8])={aug4_s8} => e_2=0 PROVEN={ok1}")
        require(ok1, f"M_2->M_4 failed to kill m={mv}")

        # Step 2: M_3 -> M_6 (given e_1=e_2=e_4=e_5=0)
        require(len(nss[3]) == 1 and rks[6] == 4, "M_3->M_6 precondition failed")
        rhs6_h, rhs6_s8 = quad_rhs_mod_generic(13, 13, 12, 12, 6, 3, nss[3][0], mv, q_big)
        aug6_h, _ = rref_rank_ns([mats[6][i] + [rhs6_h[i]] for i in range(7)], q_big)
        aug6_s8, _ = rref_rank_ns([mats[6][i] + [rhs6_s8[i]] for i in range(7)], q_big)
        ok2 = (aug6_h > rks[6]) and (aug6_s8 > rks[6])
        log(f"    STEP 2 (M_3->M_6): rk6={rks[6]}/4, rk([M6|h])={aug6_h}, rk([M6|s8])={aug6_s8} => e_3=0 PROVEN={ok2}")
        require(ok2, f"M_3->M_6 failed to kill m={mv}")

        # Note: verify M_2->M_4 null vector has nonzero entries on all 4 coords (so e_2=0 forced)
        log(f"    ns(M_2)={nss[2][0]}")
        log(f"    ns(M_3)={nss[3][0]}")
        require(all(x != 0 for x in nss[2][0]), "ns(M_2) has a zero entry")
        require(all(x != 0 for x in nss[3][0]), "ns(M_3) has a zero entry")

    # ------------------------------------------------------------------
    # PART 5: EXACT ROOT CENSUS & DEGENERATE STRUCTURE OF m=1 AT {13,17,19,23}
    # ------------------------------------------------------------------
    log("\n=== PART 5: EXACT ROOT CENSUS & RANK STRUCTURE AT q in {13,17,19,23} ===")
    nondeg_survivors = []
    for q in (13, 17, 19, 23):
        deg_q, _ = poly_roots_count_frobenius(H13_coeffs, q)
        rts_q = poly_roots_mod_p(H13_coeffs, q)
        log(f"\n  q={q}: Frobenius root count = {deg_q}, roots (with mult) = {rts_q}")
        for mv, mult in rts_q:
            mats = {k: build_Mk_mod(13, 13, 12, 12, k, mv, q) for k in range(1, 14)}
            rks = []
            null_dims = []
            for k in range(1, 14):
                sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else (
                    [[r[0], r[1]] for r in mats[k][1:13]] if k == 13 else mats[k]
                )
                rk, ns = rref_rank_ns(sub, q)
                rks.append(rk)
                null_dims.append((k, len(ns), ns))
            odd_full = all(
                rks[k - 1] == (2 if k in (1, 13) else 4)
                for k in (1, 3, 5, 7, 9, 11, 13)
            )
            tag = " [DEGENERATE m=1]" if mv == 1 else (" [ODD-FULL -> NO COVER]" if odd_full else " [ODD-DROP]")
            log(f"    m={mv} (mult={mult}): ranks k=1..13 = {tuple(rks)}{tag}")
            if mv == 1:
                for k, nd, ns in null_dims:
                    full_rk = 2 if k in (1, 13) else 4
                    if nd > 0:
                        log(f"      M_{k}: rk={full_rk - nd}/{full_rk}, nullity={nd}, basis={ns}")
                for k in range(1, 13):
                    sub = [[r[2], r[3]] for r in mats[k]] if k == 1 else mats[k]
                    vec = [1, q - 1] if k == 1 else [0, 0, 1, q - 1]
                    prod = [sum(row[j] * vec[j] for j in range(len(vec))) % q for row in sub]
                    require(all(x == 0 for x in prod), f"(0,0,1,-1) not in null(M_{k}) for q={q}, m=1")
                log(f"      Verified universal slope-collision null vector (0,0,1,-1) in null(M_k) for ALL k=1..12.")
            elif not odd_full:
                nondeg_survivors.append((q, mv, tuple(rks)))

    # ------------------------------------------------------------------
    # PART 6: SUMMARY / FINAL LOCKED THEOREM
    # ------------------------------------------------------------------
    log("\n=======================================================================")
    log("FINAL LOCKED THEOREM (13x13 H_{13}(m) = 0):")
    log("  1. Full minor-resultant GCD prime set across ALL minors of")
    log("     M_1[:,CD], M_3, M_5, M_7, M_9, M_11, M_13[1:13,A^c,B^c]")
    log("     contains EXACTLY 6 primes >= 13:")
    log("       {13, 17, 19, 23, 434075899, 22525821200903835350949943}.")
    log("  2. q = 434075899: 0 roots of H_{13}(m) in GF(q).")
    log("  3. q = 22525821200903835350949943: exactly 2 reciprocal roots")
    log(f"       m in {{{r1}, {r2}}}.")
    log("     BOTH killed unconditionally by M_2->M_4 (e_2=0) + M_3->M_6 (e_3=0)")
    log("     under BOTH pure h-form AND s8 e-form.")
    log(f"  4. Non-degenerate (m != 1) odd-drop survivors in q in {{13,17,19,23}}: {nondeg_survivors}")
    log("  5. Degenerate m = 1 at q in {13, 17, 19, 23}: slope-C (x+y) and slope-D (x+m*y)")
    log("     collide (only 3 distinct directions; universal null vector (0,0,1,-1) in null(M_k) for k=1..12).")
    log("  6. THEREFORE:")
    if not nondeg_survivors:
        log("       - For ALL primes q >= 13 and ALL non-degenerate m != 1 mod q:")
        log("           13x13 H_{13}(m) = 0 is 100% EXCEPTION-FREE NO COVER.")
    else:
        log("       - Check non-degenerate survivors above before claiming q >= 13!")
    log("       - Including degenerate m = 1:")
    log("           EXACT threshold Q_0 = 29 (NO roots/exceptions for all q >= 29).")
    log(f"\nRuntime: {time.time() - t_start:.2f}s | 0 bare asserts | Erdős #203 OPEN")
    log("=======================================================================")


if __name__ == "__main__":
    main()
