import itertools
import json
import math
import time


def modinv(x, q):
    return pow(x % q, q - 2, q)


def is_qr(x, q):
    x %= q
    if x == 0:
        return False
    return pow(x, (q - 1) // 2, q) == 1


def H_val(a, b, c, d, m, q):
    """Exact coefficient [X^{alpha-1} Y^{beta-1}] (X+Y)^c (X+mY)^d mod q, alpha=q-a, beta=q-b."""
    alpha = q - a
    need = alpha - 1
    tot = 0
    for i2 in range(max(0, need - c), min(d, need) + 1):
        i1 = need - i2
        tot = (tot + math.comb(c, i1) * math.comb(d, i2) * pow(m, d - i2, q)) % q
    return tot


def cross_ratio_exact(s0, s1, s2, s3, q):
    """Exact projective cross-ratio of dual lines [1:s_i] (inf=[0:1]=None)
    such that (0, inf, 1, m) -> m:
      ((s3 - s0)(s2 - s1)) / ((s3 - s1)(s2 - s0)) mod q.
    """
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
    """Exact S_4-orbit of (a,b,c,d,m) for lines x=a ([1:0]), y=b ([0:1]), x+y=c ([1:1]), x+my=d ([1:m])."""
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
    """Returns (is_consistent, particular_sol, nullspace_basis) for M x = rhs mod q."""
    if not M:
        return (all(v % q == 0 for v in rhs), [], [])
    nr, nc = len(M), len(M[0])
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


def build_context(a, b, c, d, m_val, q):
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
        """Exact quadratic term q_{2p}(e_p) in M_{2p} e_{2p} + q_{2p}(e_p) = 0 mod q,
        assuming e_k = 0 for 1 <= k < p and e_p = (uA, uB, uC, uD).
        """
        p = p_idx
        Gp0 = get_G(p, 0)
        G0p = get_G(0, p)
        Gpp = get_G(p, p)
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

    return alpha, beta, sizes, active_cols, lin_M, quad_rhs


def projective_points_gf(dim, q):
    """All projective points in P^{dim-1}(GF(q))."""
    if dim <= 0:
        return []
    if dim == 1:
        return [(1,)]
    if dim == 2:
        pts = [(0, 1)]
        for t in range(q):
            pts.append((1, t))
        return pts
    pts = []
    for lead in range(dim):
        prefix = (0,) * lead + (1,)
        for tail in itertools.product(range(q), repeat=dim - 1 - lead):
            pts.append(prefix + tail)
    return pts


def check_pencil_consistency(M_target, active_target, tgs_target, ns_src, p_idx, quad_rhs, q):
    """Checks all projective lines in span(ns_src) for consistency of M_{2p} e_{2p} = -q_{2p}(e_p).
    Returns (valid_lines, total_lines, active_M_target_rank).
    """
    sub_M = [[row[ci] for ci in active_target] for row in M_target] if (M_target and active_target) else []
    rk_target = rref_mod(sub_M, q)[2] if sub_M else 0
    dim = len(ns_src)
    pts = projective_points_gf(dim, q)
    valid = []
    for coeffs in pts:
        u = [0, 0, 0, 0]
        for coef, vec in zip(coeffs, ns_src):
            if coef:
                for k in range(4):
                    u[k] = (u[k] + coef * vec[k]) % q
        qvec = quad_rhs(u[0], u[1], u[2], u[3], tgs_target, p_idx)
        rhs = [(-x) % q for x in qvec]
        if not sub_M:
            ok = all(v == 0 for v in rhs)
        else:
            ok, _, _ = solve_linear_mod(sub_M, rhs, q)
        if ok:
            valid.append((coeffs, u))
    return valid, len(pts), rk_target


def poly_roots_check_e2(sizes, u, q):
    """If e_1=0 and all odd e_k=0 and e_2 = t*u for some t in GF(q)*:
    for sets of size s in {2, 3}, X^s + t*u_i X^{s-2} = 0 requires -t*u_i to be a nonzero QR.
    Since t in GF(q)* is free (scaling e_2 by t, e_4 by t^2 preserves M_2->M_4),
    this holds iff all size-{2,3} entries are nonzero AND share the same Legendre symbol mod q.
    """
    signs = set()
    for ci, sz in enumerate(sizes):
        if sz in (2, 3):
            val = (-u[ci]) % q
            if val == 0:
                return False, f"sz={sz}, idx={ci}, e2=0"
            leg = pow(val, (q - 1) // 2, q)
            signs.add(leg)
    if len(signs) > 1:
        return False, "size-{2,3} entries have opposite Legendre symbols mod q"
    return True, None


def poly_roots_check_e4(sizes, u4, q):
    """If e_1=e_2=e_3=0 and all odd e_k=0 and e_4 = t*u4 for some t in GF(q)*:
    for sets of size s in {4, 5}, X^s + t*u4_i X^{s-4} = 0 requires -t*u4_i to be a nonzero 4th power.
    Since t in GF(q)* is free (scaling e_4 by t, e_8 by t^2 preserves M_4->M_8),
    this holds iff all size-{4,5} entries are nonzero AND lie in the same 4th-power coset mod q.
    """
    cosets = set()
    for ci, sz in enumerate(sizes):
        if sz in (4, 5):
            val = (-u4[ci]) % q
            if val == 0:
                return False, f"sz={sz}, idx={ci}, e4=0"
            coset = pow(val, (q - 1) // 4, q)
            cosets.add(coset)
    if len(cosets) > 1:
        return False, "size-{4,5} entries lie in different 4th-power cosets mod q"
    return True, None


def main():
    t_start = time.perf_counter()
    q = 29
    N = 2 * q - 2

    # 1. Reproduce all 105 even rectangles -> 98 distinct exact S_4-orbits
    rect_exact_map = {}
    for r1 in range(1, (q - 1) // 2 + 1):
        for r2 in range(r1, (q - 1) // 2 + 1):
            _, (nAc, nBc, nC, nD) = rect_even_parity_witness(r1, r2, q)
            orb = s4_orbit_exact(len(nAc), len(nBc), len(nC), len(nD), 2, q)
            rect_exact_map.setdefault(s4_canon(orb), []).append((2 * r1, 2 * r2))

    # 2. Reproduce all 562 strictly H-blind exact S_4-orbits
    seen_exact = set()
    hblind_exact = []
    for a in range(1, q):
        for b in range(1, a + 1):
            rem = N - a - b
            if rem < 2:
                continue
            for c in range(max(1, rem - b), min(b, rem - 1) + 1):
                d = rem - c
                if d < 1 or d > c:
                    continue
                for m in range(2, q):
                    if H_val(a, b, c, d, m, q) != 0:
                        continue
                    orb = s4_orbit_exact(a, b, c, d, m, q)
                    can = s4_canon(orb)
                    if can in seen_exact:
                        continue
                    seen_exact.add(can)
                    if all(H_val(*x, q) == 0 for x in orb):
                        hblind_exact.append(can)

    unexpl_exact = sorted(
        set(hblind_exact) - set(rect_exact_map),
        key=lambda x: (-x[0], -x[1], -x[2], -x[3], x[4]),
    )

    # 3. Reproduce W44 filter exactly to isolate the 198 survivors
    w44_killed = []
    w44_survived = []
    for can in unexpl_exact:
        a, b, c, d, mv = can
        alpha, beta, sizes, active_cols, lin_M, quad_rhs = build_context(a, b, c, d, mv, q)
        tgs2, M2 = lin_M(2)
        ns2_full = nullspace_mod(M2, q)
        tgs4, M4 = lin_M(4)
        rk4_full = rref_mod(M4, q)[2]
        all_odd_w44 = True
        for w in (1, 3, 5, 7, 9):
            _, Mw = lin_M(w)
            cols = [2, 3] if w == 1 else [ci for ci, sz in [(0, alpha), (1, beta), (2, c), (3, d)] if sz >= w]
            sub = [[r[ci] for ci in cols] for r in Mw]
            rk = rref_mod(sub, q)[2] if sub and cols else 0
            if rk < len(cols):
                all_odd_w44 = False
                break
        if all_odd_w44 and len(ns2_full) == 1:
            q4 = quad_rhs(*ns2_full[0], tgs4, 2)
            aug4 = [M4[i] + [q4[i]] for i in range(len(M4))]
            rk_aug4 = rref_mod(aug4, q)[2]
            if rk_aug4 == rk4_full + 1:
                w44_killed.append(can)
                continue
        w44_survived.append(can)

    print("====================================================================")
    print("WAVE 45 W45-S10: q = 29, N = 56 — 198 SURVIVING ORBITS PENCIL CRACK")
    print("====================================================================")
    print(f"Total strictly H-blind exact S_4-orbits: {len(hblind_exact)}")
    print(f"  Explained by 105 even rectangles:      {len(set(hblind_exact) & set(rect_exact_map))}")
    print(f"  Unexplained:                           {len(unexpl_exact)}")
    print(f"  W44 killed (odd M_w + null1 M2->M4):   {len(w44_killed)}")
    print(f"  W44 survivors to crack:                {len(w44_survived)}")

    # 4. Detailed active-column analysis of ALL 198 survivors
    stats = {
        "total_w44_survivors": len(w44_survived),
        "all_odd_full_true": 0,
        "all_odd_full_false": 0,
        "active_null2_hist": {},
        "full_null2_hist": {},
        "category_counts": {
            "a_odd_Mw_killed_extended": 0,
            "b_m2_m4_zero_valid_lines": 0,
            "b_m2_m4_all_lines_blocked_by_roots": 0,
            "b_m2_m4_forced_e2_zero_by_null0": 0,
            "c_m4_m8_killed": 0,
            "c_m3_m6_killed": 0,
            "d_open_with_odd_deficit": 0,
            "d_open_with_valid_m2_m4_lines": 0,
            "d_open_e2_zero_and_m4_m8_survives": 0,
        },
    }

    records = []
    max_odd_w = 27
    odd_ws = tuple(range(1, max_odd_w + 1, 2))

    # Track exact classification (mutually exclusive primary reason)
    elim_a_odd = 0
    elim_b_m2m4 = 0
    elim_c_m4m8 = 0
    elim_c_m3m6 = 0
    rem_open = 0

    for can in w44_survived:
        a, b, c, d, mv = can
        alpha, beta, sizes, active_cols, lin_M, quad_rhs = build_context(a, b, c, d, mv, q)

        # Check ALL odd w up to 27
        odd_deficits = {}
        odd_ns_map = {}
        for w in odd_ws:
            cols = active_cols(w)
            if not cols:
                continue
            _, Mw = lin_M(w)
            sub = [[r[ci] for ci in cols] for r in Mw] if Mw else []
            rk = rref_mod(sub, q)[2] if sub else 0
            if rk < len(cols):
                odd_deficits[w] = len(cols) - rk
                ns_sub = nullspace_mod(sub, q)
                ns_full = []
                for v in ns_sub:
                    fv = [0, 0, 0, 0]
                    for idx_c, ci in enumerate(cols):
                        fv[ci] = v[idx_c]
                    ns_full.append(fv)
                odd_ns_map[w] = ns_full

        all_odd_full = (len(odd_deficits) == 0)
        if all_odd_full:
            stats["all_odd_full_true"] += 1
        else:
            stats["all_odd_full_false"] += 1

        # Active M_2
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
        rk2_active = rref_mod(sub2, q)[2] if sub2 else 0
        null2_active = len(ns2_active)
        null2_full = len(nullspace_mod(M2, q))

        stats["active_null2_hist"][str(null2_active)] = stats["active_null2_hist"].get(str(null2_active), 0) + 1
        stats["full_null2_hist"][str(null2_full)] = stats["full_null2_hist"].get(str(null2_full), 0) + 1

        tgs4, M4 = lin_M(4)
        cols4 = active_cols(4)
        sub4 = [[r[ci] for ci in cols4] for r in M4] if (M4 and cols4) else []
        rk4_active = rref_mod(sub4, q)[2] if sub4 else 0

        rec = {
            "canon": list(can),
            "sizes_alpha_beta_c_d": sizes,
            "all_odd_full": all_odd_full,
            "odd_deficits": {str(k): v for k, v in odd_deficits.items()},
            "active_cols2": cols2,
            "rk2_active": rk2_active,
            "null2_active": null2_active,
            "null2_full": null2_full,
            "active_cols4": cols4,
            "rk4_active": rk4_active,
            "status": None,
            "reason": None,
        }

        if all_odd_full:
            # First check if any active set of size 1 has something; no, e1=0 puts it at 0.
            # Check M_2 -> M_4 pencil
            if null2_active == 0:
                e2_forced_zero = True
                valid_m2m4 = []
                total_m2m4 = 0
                valid_m2m4_roots = []
                stats["category_counts"]["b_m2_m4_forced_e2_zero_by_null0"] += 1
            else:
                valid_m2m4, total_m2m4, _ = check_pencil_consistency(
                    M4, cols4, tgs4, ns2_active, 2, quad_rhs, q
                )
                valid_m2m4_roots = [
                    (coeffs, u) for (coeffs, u) in valid_m2m4
                    if poly_roots_check_e2(sizes, u, q)[0]
                ]
                e2_forced_zero = (len(valid_m2m4_roots) == 0)

            rec["m2_m4_total_lines"] = total_m2m4
            rec["m2_m4_valid_lines"] = len(valid_m2m4)
            rec["m2_m4_valid_lines_after_roots"] = len(valid_m2m4_roots)
            rec["e2_forced_zero"] = e2_forced_zero

            if e2_forced_zero:
                # Immediately check distinct-root impossibility for sizes 2 or 3
                small_bad = [sz for sz in sizes if sz in (2, 3)]
                if small_bad:
                    elim_b_m2m4 += 1
                    rec["status"] = "ELIM_B_M2M4"
                    rec["reason"] = f"e2=0 forced; impossible for distinct set of size in {small_bad}"
                    if total_m2m4 == 0:
                        pass
                    elif len(valid_m2m4) == 0:
                        stats["category_counts"]["b_m2_m4_zero_valid_lines"] += 1
                    else:
                        stats["category_counts"]["b_m2_m4_all_lines_blocked_by_roots"] += 1
                else:
                    # e_2 = 0 forced, now run M_4 -> M_8!
                    ns4_sub = nullspace_mod(sub4, q) if sub4 else []
                    ns4_active = []
                    for v in ns4_sub:
                        fv = [0, 0, 0, 0]
                        for idx_c, ci in enumerate(cols4):
                            fv[ci] = v[idx_c]
                        ns4_active.append(fv)
                    tgs8, M8 = lin_M(8)
                    cols8 = active_cols(8)
                    if not ns4_active:
                        rec["m4_m8_total_lines"] = 0
                        rec["m4_m8_valid_lines"] = 0
                        rec["e4_forced_zero"] = True
                        small4 = [sz for sz in sizes if sz in (4, 5)]
                        if small4:
                            elim_c_m4m8 += 1
                            stats["category_counts"]["c_m4_m8_killed"] += 1
                            rec["status"] = "ELIM_C_M4M8"
                            rec["reason"] = f"e2=e4=0 forced; impossible for set size in {small4}"
                        else:
                            rem_open += 1
                            stats["category_counts"]["d_open_e2_zero_and_m4_m8_survives"] += 1
                            rec["status"] = "OPEN_E2_E4_ZERO"
                            rec["reason"] = "e2=0, e4=0 forced; higher weights needed"
                    elif len(ns4_active) <= 2:
                        valid_m4m8, total_m4m8, _ = check_pencil_consistency(
                            M8, cols8, tgs8, ns4_active, 4, quad_rhs, q
                        )
                        valid_m4m8_roots = [
                            (coeffs, u) for (coeffs, u) in valid_m4m8
                            if poly_roots_check_e4(sizes, u, q)[0]
                        ]
                        rec["m4_m8_total_lines"] = total_m4m8
                        rec["m4_m8_valid_lines"] = len(valid_m4m8)
                        rec["m4_m8_valid_lines_after_roots"] = len(valid_m4m8_roots)
                        rec["e4_forced_zero"] = (len(valid_m4m8_roots) == 0)
                        if len(valid_m4m8_roots) == 0:
                            small4 = [sz for sz in sizes if sz in (4, 5)]
                            if small4:
                                elim_c_m4m8 += 1
                                stats["category_counts"]["c_m4_m8_killed"] += 1
                                rec["status"] = "ELIM_C_M4M8"
                                rec["reason"] = f"e2=0 forced, M4->M8 forces e4=0; impossible for size in {small4}"
                            else:
                                elim_b_m2m4 += 1
                                rec["status"] = "ELIM_B_M2M4_AND_C_E4_ZERO"
                                rec["reason"] = "e2=0 and e4=0 both forced"
                        else:
                            rem_open += 1
                            stats["category_counts"]["d_open_e2_zero_and_m4_m8_survives"] += 1
                            rec["status"] = "OPEN_E2_ZERO_M4M8_LIVE"
                            rec["reason"] = f"e2=0 forced, but {len(valid_m4m8_roots)}/{total_m4m8} M4->M8 lines survive"
                    else:
                        rem_open += 1
                        stats["category_counts"]["d_open_e2_zero_and_m4_m8_survives"] += 1
                        rec["status"] = "OPEN_E2_ZERO_HIGH_NULL4"
                        rec["reason"] = f"e2=0 forced, null4_active={len(ns4_active)}"
            else:
                rem_open += 1
                stats["category_counts"]["d_open_with_valid_m2_m4_lines"] += 1
                rec["status"] = "OPEN_M2M4_LIVE"
                rec["reason"] = f"{len(valid_m2m4_roots)}/{total_m2m4} M2->M4 projective lines survive"
                rec["sample_valid_e2_lines"] = [
                    {"coeffs": list(coeffs), "e2": u}
                    for (coeffs, u) in valid_m2m4_roots[:5]
                ]
        else:
            # Some odd M_w has a deficit!
            # Check M_3 -> M_6 specifically if w=1 is full and w=3 is the FIRST odd deficit
            # (and M_2 is forced to 0? Or just record M_3 -> M_6 assuming e_1=e_2=0).
            if 1 not in odd_deficits and 3 in odd_deficits and null2_active == 0:
                tgs6, M6 = lin_M(6)
                cols6 = active_cols(6)
                valid_m3m6, total_m3m6, _ = check_pencil_consistency(
                    M6, cols6, tgs6, odd_ns_map[3], 3, quad_rhs, q
                )
                rec["m3_m6_total_lines"] = total_m3m6
                rec["m3_m6_valid_lines"] = len(valid_m3m6)
                if len(valid_m3m6) == 0:
                    elim_c_m3m6 += 1
                    stats["category_counts"]["c_m3_m6_killed"] += 1
                    rec["status"] = "ELIM_C_M3M6"
                    rec["reason"] = "M1 full, M2 full, M3->M6 forces e3=0"
                    records.append(rec)
                    continue
            rem_open += 1
            stats["category_counts"]["d_open_with_odd_deficit"] += 1
            rec["status"] = "OPEN_ODD_DEFICIT"
            rec["reason"] = f"odd M_w deficits at {sorted(odd_deficits.keys())}"

        records.append(rec)

    print("\n--- Summary of active-column structure of the 198 W44 survivors ---")
    print(f"  all_odd_full (w=1,3,...,27) True:  {stats['all_odd_full_true']}")
    print(f"  all_odd_full (w=1,3,...,27) False: {stats['all_odd_full_false']}")
    print(f"  active nullity(M_2) histogram:     {stats['active_null2_hist']}")
    print(f"  full   nullity(M_2) histogram:     {stats['full_null2_hist']}")
    print("\n--- Exact Elimination Counts across ALL 198 survivors ---")
    print(f"  (a) odd M_w extended (w=11..27):   {elim_a_odd}")
    print(f"  (b) M_2 -> M_4 pencil (+roots):    {elim_b_m2m4}")
    print(f"  (c) M_4 -> M_8 / M_3 -> M_6:       {elim_c_m4m8} (M4->M8) + {elim_c_m3m6} (M3->M6)")
    print(f"  (d) Remaining OPEN:                {rem_open}")
    print("\nDetailed category breakdown:")
    for k, v in stats["category_counts"].items():
        print(f"  {k}: {v}")

    # 5. Check explicit small-grid covers!
    # Look at all orbits in w44_survived with min(alpha, beta, c, d) <= 4
    print("\n====================================================================")
    print("EXPLICIT COVER SEARCH ON SMALL-SIZE SURVIVORS (beyond 105 even rects)")
    print("====================================================================")
    # First check our discovered family: alpha=2, beta=k (even x odd/even), c=2, d=1, m = -1/2 mod q (or equivalent)
    # Wait: for ANY q=29, alpha=2, beta=2t+1 (so c+d = alpha+beta-2 = 2t+1, with c=2t, d=1):
    # A={0,1}, B={0,1,...,2t}, C={1,2,...,2t} covers (0,y) for y=1..2t and (1,y) for y=0..2t-1,
    # leaving ONLY (0,0) and (1,2t)!
    # A SINGLE line x + m*y = 0 passes through (0,0) and (1,2t) iff 1 + m*(2t) = 0 mod q, i.e. m = -1/(2t) mod q!
    new_family_witnesses = []
    for t in range(1, (q - 1) // 2):
        beta_t = 2 * t + 1
        if beta_t >= q:
            break
        alpha_t = 2
        c_t = 2 * t
        d_t = 1
        m_t = (-modinv(2 * t, q)) % q
        if m_t in (0, 1):
            continue
        A = {0, 1}
        B = set(range(beta_t))
        C = list(range(1, beta_t))
        D = [0]
        A_c = sorted(set(range(q)) - A)
        B_c = sorted(set(range(q)) - B)
        ok, n_lines, cov = verify_full_cover(A_c, B_c, C, D, m_t, q)
        if ok:
            orb = s4_orbit_exact(len(A_c), len(B_c), len(C), len(D), m_t, q)
            can = s4_canon(orb)
            in_rects = can in rect_exact_map
            in_surv = can in set(w44_survived)
            new_family_witnesses.append({
                "t": t,
                "alpha_beta_c_d_m": [alpha_t, beta_t, c_t, d_t, m_t],
                "canon": list(can),
                "covered": cov,
                "N": n_lines,
                "in_105_even_rects": in_rects,
                "in_198_w44_survivors": in_surv,
            })
            print(
                f"  t={t:2d}: 2x{beta_t:2d}, c={c_t:2d}, d=1, m={m_t:2d} -> "
                f"canon={can}, {cov}/841, in_rects={in_rects}, in_198={in_surv}"
            )

    print(f"Total verified NEW 2 x (2t+1) family witnesses (d=1, m=-1/(2t) mod 29): {len(new_family_witnesses)}")
    new_in_198 = sum(1 for x in new_family_witnesses if x["in_198_w44_survivors"])
    print(f"  Of which are IN the 198 W44 survivors: {new_in_198}")

    # Generalized 2 x k for ANY k >= 3, ANY d = 1..k-2:
    # A={0,1}, B={0..k-1}, c = k - d, d lines of slope -m.
    # For any even/odd partition! Actually, C = {1..c} leaves (0,0) and (0,c+1..k-1) and (1,c..k-1).
    # What about spacing C by 2? That leaves 2*(k-c)... Even simpler:
    # In the 2 x k grid, if c = k - d, a single C-line covers (0,y) and (1,y-1).
    # So c lines of slope -1 cover a chain of length c, leaving d points in row 0 and d points in row 1!
    # We just need those d pairs to lie on d parallel lines of slope -m!
    # Pair (0, y0) with (1, y0 + s) for a constant step s: then m = -1/s mod q!
    # For ANY r in range(1, k): let row-0 uncovered be U0 = {0,1,...,d-1}, row-1 uncovered be U1 = {k-d,...,k-1}?
    # Even simpler: C = {r : 0..k-1} \ {u} covers all except (0, u) and (1, u-1) for each missing c!
    # Wait: if we leave out d consecutive pairs? No, two missing values u_1, u_2 give (0, u_1), (1, u_1-1) which has slope -1, NOT -m!
    # To get slope -m, take:
    #   alpha = 2, beta = k, A = {0,1}, B = {0,...,k-1}
    #   Leave d points in row 0 at 0, 1, ..., d-1 and d points in row 1 at k-d, ..., k-1,
    #   Wait: then in between, row 0 has {d, ..., k-1} (size k-d = c) and row 1 has {0, ..., k-d-1} (size k-d = c)!
    #   Those two sets are matched by C-lines x + y = r iff (d + j) + (k - d - 1 - j)? No, x+y is constant:
    #   (0, d + j) matches (1, d + j - 1) -> needs row-1 indices {d-1, ..., k-2}.
    #   So take row-0 uncovered = {0, 1, ..., d-1} (size d) and row-1 uncovered = {k-d, k-d+1, ..., k-1} (size d)?
    #   No, match (0, j) with (1, j + s) using D-lines of slope -1/s:
    #   Row 0 uncovered: U0, Row 1 uncovered: U0 + s.
    #   Row 0 covered: B \ U0, Row 1 covered: B \ (U0 + s) = (B \ U0) - 1!
    #   That holds iff U0 = {0, ..., d-1} and U0 + s = {k-d, ..., k-1} -> s = k - d!
    #   Wait: then Row 0 covered = {d, ..., k-1} -> C = {d, ..., k-1} covers (0, d..k-1) AND (1, d-1..k-2).
    #   That leaves (1, k-1) and (1, 0..d-2)! Not right.
    #   Instead, shift: let C = {d+1, ..., k-1} (size k-d-1): no, c = k-d has size k-d.
    #   For C to cover (0, B \ U0) and (1, B \ (U0+s)): we need (B \ U0) = (B \ (U0+s)) + 1 (mod q).
    #   With U0 = {0, 1, ..., d-1}, B \ U0 = {d, ..., k-1} (interval of length k-d).
    #   So we need B \ (U0+s) = {d-1, ..., k-2} (interval of length k-d).
    #   That holds if B = {0, ..., k-1} and U0 + s = {0, ..., d-2, k-1} -> impossible unless s=0 or d=1!
    #   What if U0 is a union of arithmetic progressions or B is NOT an interval?
    #   Try ANY shift by 1: let A = {0, 1}, B = {0, 1, ..., k-1} with U0 = {0, 2, 4, ..., 2d-2} (nope).
    #   WAIT: just take C = {1, 2, ..., c} with c = k - d, covering (0, 1..c) and (1, 0..c-1)!
    #   Then row-0 uncovered = {0, c+1, ..., k-1} (size d).
    #   Row-1 uncovered = {c, c+1, ..., k-1} (size d).
    #   For (0, u) and (1, v) to lie on d lines of slope -m, we need {v - u} = constant s!
    #   Here v - u for {0, c+1, ..., k-1} -> {c, c+1, ..., k-1} is a constant ONLY when d=1 (s=c=k-1) or when we pick a shift s!
    #   Check ALL s in 1..k-1 using a fast check in Python for the 2 x k survivors!
    print("\nChecking 2 x k (c >= d >= 1) explicit witnesses with C = union of chains:")
    extra_2xk = []
    seen_extra = set(tuple(x["canon"]) for x in new_family_witnesses)
    for can in w44_survived:
        a, b, c, d, mv = can
        alpha, beta = q - a, q - b
        # Check if any permutation of (alpha, beta, c, d) has a size == 2
        if 2 not in (alpha, beta, c, d):
            continue
        # Test the exact orbit representative where alpha == 2
        orb = s4_orbit_exact(a, b, c, d, mv, q)
        for (ap, bp, cp, dp, mp) in orb:
            if q - ap != 2:
                continue
            alp, bet = 2, q - bp
            # We need to partition bet points in row 0 into cp points (covered by C) + dp points (covered by D)
            # and bet points in row 1 into cp points (at y-1 for C) + dp points (at y-inv(m) for D).
            # That is: on the Cayley graph on GF(q) with directed edge y -> y + (m^{-1} - 1),
            # Actually: (0, y) and (1, y-1) are on same C-line; (0, y) and (1, y - m^{-1}) are on same D-line!
            # So the bipartite matching between row 0 (B) and row 1 (B) with edges (y, y-1) [color C] and (y, y-inv(m)) [color D]
            # is a union of alternating paths/cycles of step delta = 1 - m^{-1}!
            if cp + dp == bet:
                s_step = (modinv(mp, q) - 1) % q
                # Start a chain at 0 of length bet: B = {0, s_step, 2*s_step, ...}? Wait:
                # Row 0 covered by C: Y_C, row 1 covered by C: Y_C - 1.
                # Row 0 covered by D: Y_D, row 1 covered by D: Y_D - m^{-1}.
                # Disjointness gives: B = Y_C \cup Y_D = (Y_C - 1) \cup (Y_D - m^{-1})!
                # That means the bijection phi: B -> B given by phi(y) = y - 1 on Y_C and y - m^{-1} on Y_D
                # is a permutation of B!
                # Simplest case: a single cycle of length bet!
                # i.e. start at 0, take cp steps of -1 and dp steps of -m^{-1} that sum to 0 mod q!
                if ((-cp - dp * modinv(mp, q)) % q) == 0:
                    # Construct explicit sequence!
                    y = 0
                    Y_C = []
                    Y_D = []
                    for _ in range(cp):
                        Y_C.append(y)
                        y = (y - 1) % q
                    for _ in range(dp):
                        Y_D.append(y)
                        y = (y - modinv(mp, q)) % q
                    B_set = set(Y_C) | set(Y_D)
                    if len(B_set) == bet:
                        A_c = sorted(set(range(q)) - {0, 1})
                        B_c = sorted(set(range(q)) - B_set)
                        C_list = sorted(Y_C)
                        D_list = sorted((mp * yd) % q for yd in Y_D)
                        ok, n_lines, cov = verify_full_cover(A_c, B_c, C_list, D_list, mp, q)
                        if ok and can not in seen_extra:
                            seen_extra.add(can)
                            extra_2xk.append({
                                "canon": list(can),
                                "perm": [ap, bp, cp, dp, mp],
                                "alpha_beta_c_d": [alp, bet, cp, dp],
                                "covered": cov,
                                "N": n_lines,
                            })
                            break
        if can in seen_extra:
            continue

    print(f"Additional explicit 2xk single-cycle witnesses found inside the 198 survivors: {len(extra_2xk)}")
    for w in extra_2xk[:15]:
        print(f"  canon={w['canon']} via perm={w['perm']} (2x{w['alpha_beta_c_d'][1]}, c={w['alpha_beta_c_d'][2]}, d={w['alpha_beta_c_d'][3]}) -> {w['covered']}/841")

    # Save JSON results
    out = {
        "q": q,
        "N": N,
        "total_strictly_hblind_orbits": len(hblind_exact),
        "even_rect_105_distinct_orbits": len(set(hblind_exact) & set(rect_exact_map)),
        "w44_unexplained": len(unexpl_exact),
        "w44_killed": len(w44_killed),
        "w44_survivors": len(w44_survived),
        "w45_summary": {
            "elim_a_odd_Mw_extended": elim_a_odd,
            "elim_b_m2_m4_pencil_and_roots": elim_b_m2m4,
            "elim_c_m4_m8": elim_c_m4m8,
            "elim_c_m3_m6": elim_c_m3m6,
            "remaining_open": rem_open,
        },
        "stats": stats,
        "new_2x_odd_d1_family_witnesses": new_family_witnesses,
        "extra_2xk_single_cycle_witnesses_in_198": extra_2xk,
        "elapsed_seconds": round(time.perf_counter() - t_start, 3),
        "orbit_records": records,
    }
    out_path = "/working_dir/c_e5b12b56e3f731c2/w45_s10_q29_results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_seconds']:.2f}s.")


if __name__ == "__main__":
    main()
