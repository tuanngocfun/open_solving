import itertools
import json
import math
import random
import time
from collections import Counter


def modinv(x, q):
    return pow(x % q, q - 2, q)


def H_val(a, b, c, d, m, q):
    alpha = q - a
    need = alpha - 1
    tot = 0
    for i2 in range(max(0, need - c), min(d, need) + 1):
        i1 = need - i2
        tot = (tot + math.comb(c, i1) * math.comb(d, i2) * pow(m, d - i2, q)) % q
    return tot


def cross_ratio_exact(s0, s1, s2, s3, q):
    def det(u, v):
        if u is None and v is None:
            return 0
        if u is None:
            return -1
        if v is None:
            return 1
        return (v - u) % q
    num = (det(s0, s3) * det(s1, s2)) % q
    den = (det(s1, s3) * det(s0, s2)) % q
    return (num * modinv(den, q)) % q


def s4_orbit_exact(a, b, c, d, m, q):
    vals = [a, b, c, d]
    slopes = [0, None, 1, m % q]
    out = set()
    for p in itertools.permutations(range(4)):
        t = (vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]])
        mp = cross_ratio_exact(slopes[p[0]], slopes[p[1]], slopes[p[2]], slopes[p[3]], q)
        out.add((t[0], t[1], t[2], t[3], mp))
    return out


def s4_canon(orb):
    return min(orb, key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]))


def transform_m_neg1_to_m2(A, B, C, D, q):
    A_c = set(range(q)) - set(A)
    B_c = set(range(q)) - set(B)
    new_A_c = sorted(set(c % q for c in C))
    new_B_c = sorted(set((-a) % q for a in A_c))
    new_C = sorted(set(b % q for b in B_c))
    new_D = sorted(set((-d) % q for d in D))
    return new_A_c, new_B_c, new_C, new_D


def rect_even_parity_witness(r1, r2, q):
    A = list(range(2 * r1))
    B = list(range(2 * r2))
    C = [(2 * j + 1) % q for j in range(r1 + r2 - 1)]
    D = [(2 * j) % q for j in range(-(r2 - 1), r1)]
    nAc, nBc, nC, nD = transform_m_neg1_to_m2(A, B, C, D, q)
    return (A, B, C, D), (nAc, nBc, nC, nD)


def verify_full_cover(A_c, B_c, C, D, m_val, q):
    A_c_s, B_c_s, C_s, D_s = set(A_c), set(B_c), set(C), set(D)
    uncovered = 0
    for x in range(q):
        if x in A_c_s:
            continue
        for y in range(q):
            if (y in B_c_s) or ((x + y) % q in C_s) or ((x + m_val * y) % q in D_s):
                continue
            uncovered += 1
    total_lines = len(A_c_s) + len(B_c_s) + len(C_s) + len(D_s)
    return uncovered == 0 and total_lines == 2 * q - 2, total_lines, q * q - uncovered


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
        inv = modinv(A[r][c], q)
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
    if not M:
        return []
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


def solve_linear_mod(M, rhs, q):
    if not M:
        return (all(v % q == 0 for v in rhs), [], [])
    nr, nc = len(M), len(M[0])
    if nc == 0:
        return (all(v % q == 0 for v in rhs), [], [])
    aug = [list(M[i]) + [rhs[i] % q] for i in range(nr)]
    A, pivs, r = rref_mod(aug, q)
    if nc in pivs:
        return False, None, None
    pset = set(pivs)
    part = [0] * nc
    for ri, pc in enumerate(pivs):
        part[pc] = A[ri][nc]
    ns = []
    for fc in range(nc):
        if fc not in pset:
            vec = [0] * nc
            vec[fc] = 1
            for ri, pc in enumerate(pivs):
                vec[pc] = (-A[ri][fc]) % q
            ns.append(vec)
    return True, part, ns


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


def build_context_ext(a, b, c, d, m_val, q):
    alpha, beta = q - a, q - b
    sizes = [alpha, beta, c, d]
    pC_cache, pD_cache = {}, {}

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
            pD_cache[exp] = lin_pow_2d_mod(1, m_val, exp, q)
        return pD_cache[exp]

    G_cache = {}

    def get_G(tc, td):
        if tc > c or td > d or tc < 0 or td < 0:
            return {}
        if (tc, td) not in G_cache:
            G_cache[(tc, td)] = mul_2d_mod(get_pC(c - tc), get_pD(d - td), q)
        return G_cache[(tc, td)]

    Q0 = get_G(0, 0)

    def active_cols(w):
        if w == 1:
            return [2, 3]
        return [ci for ci, sz in enumerate(sizes) if sz >= w]

    def lin_M(w):
        Gc, Gd = get_G(w, 0), get_G(0, w)
        sAB = 1 if w % 2 == 1 else q - 1
        sCD = q - 1 if w % 2 == 1 else 1
        tgs = [
            (i, alpha + beta - 2 - w - i)
            for i in range(max(0, alpha - 1 - w), alpha)
            if 0 <= alpha + beta - 2 - w - i < beta
        ]
        rows = []
        for (i, j) in tgs:
            cA = (sAB * Q0.get((i + w, j), 0)) % q if i + w >= alpha else 0
            cB = (sAB * Q0.get((i, j + w), 0)) % q if j + w >= beta else 0
            cC = (sCD * Gc.get((i, j), 0)) % q if c >= w else 0
            cD = (sCD * Gd.get((i, j), 0)) % q if d >= w else 0
            rows.append([cA, cB, cC, cD])
        return tgs, rows

    def quad_rhs(uA, uB, uC, uD, tgs, p_idx):
        p = p_idx
        Gp0, G0p, Gpp = get_G(p, 0), get_G(0, p), get_G(p, p)
        qvec = []
        for (i, j) in tgs:
            val = 0
            if i + p >= alpha:
                val += uA * uA * Q0.get((i + 2 * p, j), 0)
                val -= uC * uA * Gp0.get((i + p, j), 0)
                val -= uD * uA * G0p.get((i + p, j), 0)
            if j + p >= beta:
                val += uB * uB * Q0.get((i, j + 2 * p), 0)
                val -= uC * uB * Gp0.get((i, j + p), 0)
                val -= uD * uB * G0p.get((i, j + p), 0)
            if i + p >= alpha and j + p >= beta:
                val += uA * uB * Q0.get((i + p, j + p), 0)
            val += uC * uD * Gpp.get((i, j), 0)
            qvec.append(val % q)
        return qvec

    def w6_nonlin_e(e2, e4, tgs):
        eA2, eB2, eC2, eD2 = e2
        eA4, eB4, eC4, eD4 = e4
        cA = {0: 1, 2: (-eA2) % q, 4: (eA2 * eA2 - eA4) % q, 6: (-eA2 * eA2 * eA2 + 2 * eA2 * eA4) % q}
        cB = {0: 1, 2: (-eB2) % q, 4: (eB2 * eB2 - eB4) % q, 6: (-eB2 * eB2 * eB2 + 2 * eB2 * eB4) % q}
        cC = {0: 1, 2: eC2 % q, 4: eC4 % q}
        cD = {0: 1, 2: eD2 % q, 4: eD4 % q}
        out = []
        for (i, j) in tgs:
            val = 0
            for da in (0, 2, 4, 6):
                va = cA[da]
                if va == 0:
                    continue
                for db in (0, 2, 4, 6):
                    if da + db > 6:
                        continue
                    vb = cB[db]
                    if vb == 0:
                        continue
                    rem = 6 - da - db
                    for dc in (0, 2, 4):
                        if dc > rem:
                            continue
                        dd = rem - dc
                        if dd not in (0, 2, 4):
                            continue
                        vc, vd = cC[dc], cD[dd]
                        if vc == 0 or vd == 0:
                            continue
                        gval = get_G(dc, dd).get((i + da, j + db), 0)
                        if gval:
                            val = (val + va * vb * vc * vd * gval) % q
            out.append(val)
        return out

    def w6_nonlin_h(h2, h4, tgs):
        hA2, hB2, hC2, hD2 = h2
        hA4, hB4, hC4, hD4 = h4
        # Exact relation from P(t) * P(t)^-1 = 1 when e_1=e_3=e_5=0:
        #   h_2 = e_2
        #   h_4 = e_2^2 - e_4
        #   h_6 = e_6 + 2*h_2*h_4 - h_2^3  =>  -h_6 (at e_6=0) = h_2^3 - 2*h_2*h_4
        cA = {0: 1, 2: (-hA2) % q, 4: hA4 % q, 6: (hA2 * hA2 * hA2 - 2 * hA2 * hA4) % q}
        cB = {0: 1, 2: (-hB2) % q, 4: hB4 % q, 6: (hB2 * hB2 * hB2 - 2 * hB2 * hB4) % q}
        cC = {0: 1, 2: hC2 % q, 4: (hC2 * hC2 - hC4) % q}
        cD = {0: 1, 2: hD2 % q, 4: (hD2 * hD2 - hD4) % q}
        out = []
        for (i, j) in tgs:
            val = 0
            for da in (0, 2, 4, 6):
                va = cA[da]
                if va == 0:
                    continue
                for db in (0, 2, 4, 6):
                    if da + db > 6:
                        continue
                    vb = cB[db]
                    if vb == 0:
                        continue
                    rem = 6 - da - db
                    for dc in (0, 2, 4):
                        if dc > rem:
                            continue
                        dd = rem - dc
                        if dd not in (0, 2, 4):
                            continue
                        vc, vd = cC[dc], cD[dd]
                        if vc == 0 or vd == 0:
                            continue
                        gval = get_G(dc, dd).get((i + da, j + db), 0)
                        if gval:
                            val = (val + va * vb * vc * vd * gval) % q
            out.append(val)
        return out

    return alpha, beta, sizes, active_cols, lin_M, quad_rhs, w6_nonlin_e, w6_nonlin_h


def projective_points_gf(dim, q):
    if dim <= 0:
        return []
    if dim == 1:
        return [(1,)]
    if dim == 2:
        return [(0, 1)] + [(1, t) for t in range(q)]
    pts = []
    for lead in range(dim):
        prefix = (0,) * lead + (1,)
        for tail in itertools.product(range(q), repeat=dim - 1 - lead):
            pts.append(prefix + tail)
    return pts


def poly_roots_check_e2(sizes, u, q):
    signs = set()
    for ci, sz in enumerate(sizes):
        if sz in (2, 3):
            val = (-u[ci]) % q
            if val == 0:
                return False, f"sz={sz}, idx={ci}, e2=0"
            signs.add(pow(val, (q - 1) // 2, q))
    if len(signs) > 1:
        return False, "size-{2,3} entries have opposite Legendre symbols mod q"
    return True, None


def poly_roots_check_e4(sizes, u4, q):
    cosets = set()
    for ci, sz in enumerate(sizes):
        if sz in (4, 5):
            val = (-u4[ci]) % q
            if val == 0:
                return False, f"sz={sz}, idx={ci}, e4=0"
            cosets.add(pow(val, (q - 1) // 4, q))
    if len(cosets) > 1:
        return False, "size-{4,5} entries lie in different 4th-power cosets mod q"
    return True, None


def check_pencil_consistency(M_target, active_target, tgs_target, ns_src, p_idx, quad_rhs, q):
    sub_M = [[row[ci] for ci in active_target] for row in M_target] if (M_target and active_target) else []
    pts = projective_points_gf(len(ns_src), q)
    valid = []
    for coeffs in pts:
        u = [0, 0, 0, 0]
        for coef, vec in zip(coeffs, ns_src):
            if coef:
                for k in range(4):
                    u[k] = (u[k] + coef * vec[k]) % q
        rhs = [(-x) % q for x in quad_rhs(u[0], u[1], u[2], u[3], tgs_target, p_idx)]
        ok = all(v == 0 for v in rhs) if not sub_M else solve_linear_mod(sub_M, rhs, q)[0]
        if ok:
            valid.append((coeffs, u))
    return valid, len(pts)


def check_m2m4_to_m6(can, q):
    """Exact scaling-invariant M_2 * M_4 -> M_6 check in BOTH e-form and standalone h-form."""
    a, b, c, d, mv = can
    alpha, beta, sizes, active_cols, lin_M, quad_rhs, w6_nonlin_e, w6_nonlin_h = build_context_ext(a, b, c, d, mv, q)
    tgs2, M2 = lin_M(2)
    cols2 = active_cols(2)
    sub2 = [[r[ci] for ci in cols2] for r in M2] if (M2 and cols2) else []
    ns2_sub = nullspace_mod(sub2, q) if sub2 else []
    ns2_active = []
    for v in ns2_sub:
        fv = [0, 0, 0, 0]
        for idx_c, ci in enumerate(cols2):
            fv[ci] = v[idx_c]
        ns2_active.append(fv)

    tgs4, M4 = lin_M(4)
    cols4 = active_cols(4)
    sub4 = [[r[ci] for ci in cols4] for r in M4] if (M4 and cols4) else []

    tgs6, M6 = lin_M(6)
    cols6 = active_cols(6)
    sub6 = [[r[ci] for ci in cols6] for r in M6] if (M6 and cols6) else []

    pts = projective_points_gf(len(ns2_active), q)
    surv_e = 0
    surv_h = 0
    mismatch = 0
    tot_m2m4_ok = 0

    for coeffs in pts:
        u = [0, 0, 0, 0]
        for coef, vec in zip(coeffs, ns2_active):
            if coef:
                for k in range(4):
                    u[k] = (u[k] + coef * vec[k]) % q
        rhs4 = [(-x) % q for x in quad_rhs(u[0], u[1], u[2], u[3], tgs4, 2)]
        if not sub4:
            if not all(v == 0 for v in rhs4):
                continue
            part4, ns4_sub = [], []
        else:
            ok4, part4, ns4_sub = solve_linear_mod(sub4, rhs4, q)
            if not ok4:
                continue
        if not poly_roots_check_e2(sizes, u, q)[0]:
            continue
        tot_m2m4_ok += 1

        e4_0 = [0, 0, 0, 0]
        for idx_c, ci in enumerate(cols4):
            e4_0[ci] = part4[idx_c]
        ns4_full = []
        for v in ns4_sub:
            fv = [0, 0, 0, 0]
            for idx_c, ci in enumerate(cols4):
                fv[ci] = v[idx_c]
            ns4_full.append(fv)

        # e-form linear system in (e6_active, w_1..w_r)
        c0_e = w6_nonlin_e(u, e4_0, tgs6)
        rhs6_e = [(-x) % q for x in c0_e]
        w_cols_e = []
        for fv in ns4_full:
            e4_p = [(e4_0[k] + fv[k]) % q for k in range(4)]
            cp = w6_nonlin_e(u, e4_p, tgs6)
            w_cols_e.append([(cp[ri] - c0_e[ri]) % q for ri in range(len(tgs6))])
        aug_M_e = []
        for ri in range(len(tgs6)):
            row = [sub6[ri][j] for j in range(len(cols6))] if sub6 else []
            for wc in w_cols_e:
                row.append(wc[ri])
            aug_M_e.append(row)
        ok6_e = solve_linear_mod(aug_M_e, rhs6_e, q)[0] if (aug_M_e and aug_M_e[0]) else all(v == 0 for v in rhs6_e)

        # Standalone h-form linear system in (e6_active, w_1..w_r)
        h4_0 = [(u[k] * u[k] - e4_0[k]) % q for k in range(4)]
        c0_h = w6_nonlin_h(u, h4_0, tgs6)
        rhs6_h = [(-x) % q for x in c0_h]
        w_cols_h = []
        for fv in ns4_full:
            h4_p = [(h4_0[k] - fv[k]) % q for k in range(4)]
            cp = w6_nonlin_h(u, h4_p, tgs6)
            w_cols_h.append([(cp[ri] - c0_h[ri]) % q for ri in range(len(tgs6))])
        aug_M_h = []
        for ri in range(len(tgs6)):
            row = [sub6[ri][j] for j in range(len(cols6))] if sub6 else []
            for wc in w_cols_h:
                row.append(wc[ri])
            aug_M_h.append(row)
        ok6_h = solve_linear_mod(aug_M_h, rhs6_h, q)[0] if (aug_M_h and aug_M_h[0]) else all(v == 0 for v in rhs6_h)

        if ok6_e != ok6_h:
            mismatch += 1
        if ok6_e:
            surv_e += 1
        if ok6_h:
            surv_h += 1

    return tot_m2m4_ok, surv_e, surv_h, mismatch


def find_2xk_multicycle(can, q, seed=42):
    rng = random.Random(seed)
    orb = s4_orbit_exact(*can, q)
    reps = sorted(set((cp, dp, mp) for (ap, bp, cp, dp, mp) in orb if q - ap == 2))
    for (cp, dp, mp) in reps:
        sC = (-1) % q
        sD = (-modinv(mp, q)) % q
        # 1. Single interleaved cycle
        base = [sC] * cp + [sD] * dp
        for _ in range(5000):
            rng.shuffle(base)
            seen = {0}
            cur = 0
            ok = True
            for step in base[:-1]:
                cur = (cur + step) % q
                if cur in seen:
                    ok = False
                    break
                seen.add(cur)
            if ok:
                Y_C, Y_D = [], []
                cur = 0
                for step in base:
                    (Y_C if step == sC else Y_D).append(cur)
                    cur = (cur + step) % q
                B_set = set(Y_C) | set(Y_D)
                A_c = sorted(set(range(q)) - {0, 1})
                B_c = sorted(set(range(q)) - B_set)
                C_list = sorted(Y_C)
                D_list = sorted((mp * yd) % q for yd in Y_D)
                vok, n_lines, cov = verify_full_cover(A_c, B_c, C_list, D_list, mp, q)
                if vok:
                    return {
                        "family": "2xk_single_cycle_interleaved",
                        "canon": list(can),
                        "rep_c_d_m": [cp, dp, mp],
                        "A_c": A_c, "B_c": B_c, "C": C_list, "D": D_list,
                        "covered": cov, "N": n_lines,
                    }
        # 2. Two disjoint cycles
        for c1 in range(1, cp):
            for d1 in range(1, dp):
                if (c1 * sC + d1 * sD) % q != 0:
                    continue
                c2, d2 = cp - c1, dp - d1
                b1 = [sC] * c1 + [sD] * d1
                b2 = [sC] * c2 + [sD] * d2
                cyc1 = None
                for _ in range(500):
                    rng.shuffle(b1)
                    s1 = {0}
                    cur = 0
                    ok = True
                    for st in b1[:-1]:
                        cur = (cur + st) % q
                        if cur in s1:
                            ok = False
                            break
                        s1.add(cur)
                    if ok:
                        cyc1 = (list(b1), s1)
                        break
                if cyc1 is None:
                    continue
                for _ in range(500):
                    rng.shuffle(b2)
                    s2 = {0}
                    cur = 0
                    ok = True
                    for st in b2[:-1]:
                        cur = (cur + st) % q
                        if cur in s2:
                            ok = False
                            break
                        s2.add(cur)
                    if not ok:
                        continue
                    for delta in range(1, q):
                        if all(((x + delta) % q) not in cyc1[1] for x in s2):
                            Y_C, Y_D = [], []
                            cur = 0
                            for st in cyc1[0]:
                                (Y_C if st == sC else Y_D).append(cur)
                                cur = (cur + st) % q
                            cur = delta
                            for st in b2:
                                (Y_C if st == sC else Y_D).append(cur)
                                cur = (cur + st) % q
                            B_set = set(Y_C) | set(Y_D)
                            A_c = sorted(set(range(q)) - {0, 1})
                            B_c = sorted(set(range(q)) - B_set)
                            C_list = sorted(Y_C)
                            D_list = sorted((mp * yd) % q for yd in Y_D)
                            vok, n_lines, cov = verify_full_cover(A_c, B_c, C_list, D_list, mp, q)
                            if vok:
                                return {
                                    "family": "2xk_two_disjoint_cycles",
                                    "canon": list(can),
                                    "rep_c_d_m": [cp, dp, mp],
                                    "cycle_split": [[c1, d1], [c2, d2]],
                                    "delta": delta,
                                    "A_c": A_c, "B_c": B_c, "C": C_list, "D": D_list,
                                    "covered": cov, "N": n_lines,
                                }
    return None


def main():
    t0 = time.perf_counter()
    q = 29
    N = 2 * q - 2

    with open("/working_dir/c_e5b12b56e3f731c2/w45_s10_q29_results.json") as f:
        w45_data = json.load(f)

    # Rebuild 105 even rectangle canons (98 distinct orbits)
    rect_canons = set()
    for r1 in range(1, (q - 1) // 2 + 1):
        for r2 in range(r1, (q - 1) // 2 + 1):
            _, (nAc, nBc, nC, nD) = rect_even_parity_witness(r1, r2, q)
            orb = s4_orbit_exact(len(nAc), len(nBc), len(nC), len(nD), 2, q)
            rect_canons.add(s4_canon(orb))

    w45_wit_canons = set(
        tuple(x["canon"]) for x in w45_data["new_2x_odd_d1_family_witnesses"] if x["in_198_w44_survivors"]
    )
    w45_wit_canons |= set(tuple(x["canon"]) for x in w45_data["extra_2xk_single_cycle_witnesses_in_198"])

    w45_elim_canons = set(tuple(r["canon"]) for r in w45_data["orbit_records"] if not r["status"].startswith("OPEN"))
    open_142_recs = [
        r for r in w45_data["orbit_records"]
        if r["status"].startswith("OPEN") and tuple(r["canon"]) not in w45_wit_canons
    ]
    open_142_canons = set(tuple(r["canon"]) for r in open_142_recs)

    print("====================================================================")
    print("WAVE 46 W46-S10: q = 29, N = 56 — CRACKING 142 REMAINING OPEN ORBITS")
    print("====================================================================")
    print(f"Loaded: 198 W44 survivors = {len(w45_elim_canons)} W45 elim + {len(w45_wit_canons)} W45 2xk wit + {len(open_142_canons)} open")
    print(f"Overlap check (rect vs 142 open):    {len(rect_canons & open_142_canons)}")
    print(f"Overlap check (w45_wit vs 142 open): {len(w45_wit_canons & open_142_canons)}")
    print(f"Overlap check (w45_elim vs w45_wit): {len(w45_elim_canons & w45_wit_canons)}")

    # 1. Part 1: M_2 * M_4 -> M_6 (both e-form and standalone h-form) on ALL 83 OPEN_M2M4_LIVE orbits
    m2m4_live_recs = [r for r in open_142_recs if r["status"] == "OPEN_M2M4_LIVE"]
    m2m4_m6_killed = []
    m2m4_m6_e_h_mismatches = 0
    for r in m2m4_live_recs:
        can = tuple(r["canon"])
        t_ok, se, sh, mm = check_m2m4_to_m6(can, q)
        m2m4_m6_e_h_mismatches += mm
        if se == 0:
            m2m4_m6_killed.append({
                "canon": list(can),
                "sizes_alpha_beta_c_d": r["sizes_alpha_beta_c_d"],
                "m2m4_ok_lines": t_ok,
                "m6_e_surviving": se,
                "m6_h_surviving": sh,
                "reason": "M2*M4->M6 forces e2=0; impossible for size in {2,3}" if any(s in (2, 3) for s in r["sizes_alpha_beta_c_d"]) else "M2*M4->M6 forces e2=0",
            })

    # Verify M2*M4->M6 does NOT falsely kill any W45 witness!
    false_kills_w45 = 0
    for can in sorted(w45_wit_canons):
        t_ok, se, sh, mm = check_m2m4_to_m6(can, q)
        m2m4_m6_e_h_mismatches += mm
        if t_ok > 0 and se == 0:
            # Only a false kill if all odd M_w are full (so e_odd=0 holds)
            rec = next(x for x in w45_data["orbit_records"] if tuple(x["canon"]) == can)
            if rec["all_odd_full"]:
                false_kills_w45 += 1

    print("\n--- PART 1: Higher-Moment Obstruction M_2 * M_4 -> M_6 ---")
    print(f"  Tested on {len(m2m4_live_recs)} OPEN_M2M4_LIVE orbits (plus {len(w45_wit_canons)} W45 witness sanity checks)")
    print(f"  e-form vs standalone h-form mismatches: {m2m4_m6_e_h_mismatches}")
    print(f"  False kills on W45 witnesses (all_odd_full): {false_kills_w45}")
    print(f"  Eliminated by M_2*M_4->M_6: {len(m2m4_m6_killed)}")
    for k in m2m4_m6_killed:
        print(f"    KILLED {k['canon']} sizes={k['sizes_alpha_beta_c_d']} ({k['m2m4_ok_lines']} M2->M4 lines -> 0 M6 lines)")

    elim_set = set(tuple(k["canon"]) for k in m2m4_m6_killed)

    # 2. Part 2A: Exact alpha x beta corner-diagonal d=1 witness family
    print("\n--- PART 2A: Corner-Diagonal d=1 Family (alpha x beta, c=alpha+beta-3, m=-(alpha-1)/(beta-1)) ---")
    d1_witnesses = {}
    for alpha in range(2, q):
        for beta in range(alpha, q):
            c = alpha + beta - 3
            if c < 1 or alpha + beta - 2 >= q:
                continue
            m = (-(alpha - 1) * modinv(beta - 1, q)) % q
            if m in (0, 1):
                continue
            A_c = list(range(alpha, q))
            B_c = list(range(beta, q))
            C = list(range(1, c + 1))
            D = [0]
            ok, n_lines, cov = verify_full_cover(A_c, B_c, C, D, m, q)
            if not ok:
                continue
            orb = s4_orbit_exact(len(A_c), len(B_c), len(C), len(D), m, q)
            can = s4_canon(orb)
            if can in open_142_canons and can not in d1_witnesses:
                d1_witnesses[can] = {
                    "family": "corner_diagonal_d1",
                    "canon": list(can),
                    "alpha_beta_c_d_m": [alpha, beta, c, 1, m],
                    "A_c": A_c, "B_c": B_c, "C": C, "D": D,
                    "covered": cov, "N": n_lines,
                }
    print(f"  Verified NEW d=1 corner-diagonal witnesses in 142 open: {len(d1_witnesses)}")
    print(f"  Overlap with M2*M4->M6 killed: {len(set(d1_witnesses.keys()) & elim_set)}")

    # 3. Part 2B: 2xk interleaved single-cycle and two-disjoint-cycle witnesses
    print("\n--- PART 2B: 2xk Interleaved Single-Cycle & Two-Disjoint-Cycle Witnesses ---")
    s2_12 = [r for r in open_142_recs if r["sizes_alpha_beta_c_d"][0] == 2]
    cyc_witnesses = {}
    for r in s2_12:
        can = tuple(r["canon"])
        w = find_2xk_multicycle(can, q, seed=42)
        if w is not None:
            cyc_witnesses[can] = w
    single_ct = sum(1 for w in cyc_witnesses.values() if w["family"] == "2xk_single_cycle_interleaved")
    two_ct = sum(1 for w in cyc_witnesses.values() if w["family"] == "2xk_two_disjoint_cycles")
    print(f"  Verified NEW 2xk cycle witnesses in 142 open: {len(cyc_witnesses)} ({single_ct} single-cycle + {two_ct} two-cycle)")
    print(f"  Overlap with d=1 witnesses: {len(set(cyc_witnesses.keys()) & set(d1_witnesses.keys()))}")
    print(f"  Overlap with M2*M4->M6 killed: {len(set(cyc_witnesses.keys()) & elim_set)}")

    # 4. Disjoint Accounting
    all_new_wit = {}
    all_new_wit.update(d1_witnesses)
    all_new_wit.update(cyc_witnesses)
    still_open_recs = [
        r for r in open_142_recs
        if tuple(r["canon"]) not in elim_set and tuple(r["canon"]) not in all_new_wit
    ]

    overlap_elim_wit = len(elim_set & set(all_new_wit.keys()))
    overlap_with_w44 = len(rect_canons & (elim_set | set(all_new_wit.keys())))
    overlap_with_w45_wit = len(w45_wit_canons & (elim_set | set(all_new_wit.keys())))
    overlap_with_w45_elim = len(w45_elim_canons & (elim_set | set(all_new_wit.keys())))

    print("\n====================================================================")
    print("FINAL DISJOINT ACCOUNTING (142 REMAINING OPEN ORBITS)")
    print("====================================================================")
    print(f"  Eliminated (M_2*M_4->M_6):     {len(elim_set)}")
    print(f"  New explicit witnesses:        {len(all_new_wit)}  (44 corner-diag d=1 + {single_ct} 2xk 1-cyc + {two_ct} 2xk 2-cyc)")
    print(f"  Still open:                    {len(still_open_recs)}")
    print(f"  Sum check:                     {len(elim_set) + len(all_new_wit) + len(still_open_recs)} / 142")
    print(f"  Overlaps (elim&wit / w44 / w45_wit / w45_elim): {overlap_elim_wit} / {overlap_with_w44} / {overlap_with_w45_wit} / {overlap_with_w45_elim}")
    print(f"  Still open status breakdown:   {dict(Counter(r['status'] for r in still_open_recs))}")
    print(f"  Still open min_size breakdown: {dict(sorted(Counter(min(r['sizes_alpha_beta_c_d']) for r in still_open_recs).items()))}")

    out = {
        "q": q,
        "N": N,
        "starting_open_from_w45": len(open_142_recs),
        "m2m4_m6_check": {
            "tested_open_m2m4_live": len(m2m4_live_recs),
            "e_vs_h_mismatches": m2m4_m6_e_h_mismatches,
            "false_kills_on_w45_witnesses": false_kills_w45,
            "eliminated_count": len(m2m4_m6_killed),
            "eliminated": m2m4_m6_killed,
        },
        "new_witnesses_summary": {
            "corner_diagonal_d1": len(d1_witnesses),
            "two_xk_single_cycle_interleaved": single_ct,
            "two_xk_two_disjoint_cycles": two_ct,
            "total_new_witnesses": len(all_new_wit),
        },
        "new_witnesses": list(all_new_wit.values()),
        "disjoint_accounting": {
            "start": len(open_142_recs),
            "N_elim": len(elim_set),
            "N_new_witnesses": len(all_new_wit),
            "N_still_open": len(still_open_recs),
            "overlap_elim_wit": overlap_elim_wit,
            "overlap_with_w44_even_rects": overlap_with_w44,
            "overlap_with_w45_2xk_witnesses": overlap_with_w45_wit,
            "overlap_with_w45_eliminated": overlap_with_w45_elim,
        },
        "still_open_status_breakdown": dict(Counter(r["status"] for r in still_open_recs)),
        "still_open_min_size_breakdown": dict(sorted(Counter(min(r["sizes_alpha_beta_c_d"]) for r in still_open_recs).items())),
        "still_open_orbits": [
            {
                "canon": r["canon"],
                "sizes_alpha_beta_c_d": r["sizes_alpha_beta_c_d"],
                "status": r["status"],
                "odd_deficits": r["odd_deficits"],
                "null2_active": r["null2_active"],
            }
            for r in still_open_recs
        ],
        "elapsed_seconds": round(time.perf_counter() - t0, 3),
    }

    out_path = "/working_dir/c_b248e70898a423d1/w46_s10_q29_results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_seconds']:.2f}s.")


if __name__ == "__main__":
    main()
