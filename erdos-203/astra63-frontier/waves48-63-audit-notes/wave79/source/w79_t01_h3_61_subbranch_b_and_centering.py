#!/usr/bin/env python3
"""Wave 79 Track 1: H3 all-61 centered Sub-branch B audit and centering obstruction.

1. Independently reproduces centered Sub-branch B (v_1 = v_2 = v_3 = 0) elimination
   across all 61 canonical beta = 11 shapes (both m != -1 and m = -1) at all proper
   primes q > max(shape).
2. Audits the centering hypothesis (v_1 = 0) across all 61 canonical shapes via
   exact Res(K_0, det(M_{1,CD})) after stripping trivial m = 0 factors, checking
   all prime factors q > max(shape), slope m = -1, and small proper primes q in
   {13, 17, 19}.
"""
import ast
import json
import os
import time
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, lcm
from pathlib import Path
from sympy import Matrix, Poly, Symbol, ZZ, factor_list, factorint, isprime
from sympy.polys.densearith import dup_add, dup_mul, dup_neg, dup_sub
from sympy.polys.euclidtools import dup_resultant

SMALL_PRIMES_LE_19 = (2, 3, 5, 7, 11, 13, 17, 19)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def ast_audit_self(path):
    src = Path(path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    return floats, asserts, divs


def strip_le_19(n):
    n = abs(int(n))
    if n == 0:
        return 0
    for p in SMALL_PRIMES_LE_19:
        while n % p == 0:
            n //= p
    return n


def strip_le(n, limit):
    n = abs(int(n))
    if n == 0:
        return 0
    for p in SMALL_PRIMES_LE_19:
        if p > limit:
            break
        while n % p == 0:
            n //= p
    return n


def trial_prime(n):
    if n == 2:
        return True
    if n < 2 or n % 2 == 0:
        return False
    limit = isqrt(n)
    d = 3
    while d <= limit:
        if n % d == 0:
            return False
        d += 2
    return True


def coef(s, t, u, v):
    if min(s, t, u, v) < 0 or s + t != u + v:
        return []
    z = [comb(s, v - j) * comb(t, j) if 0 <= v - j <= s else 0 for j in range(t, -1, -1)]
    while z and z[0] == 0:
        z.pop(0)
    return z


def strip_trailing_zeros(poly):
    out = list(poly)
    while out and out[-1] == 0:
        out.pop()
    return out


def ev_neg1(poly):
    y = 0
    for x in poly:
        y = x - y
    return y


def ev_mod(poly, x, q):
    y = 0
    for c in poly:
        y = (y * x + c) % q
    return y


def matrix_zz(shape, w):
    a, b, c, d = shape
    act = [j for j, n in enumerate(shape) if n >= w]
    rows = []
    for u in range(a):
        v = c + d - w - u
        if not (0 <= v < b):
            continue
        row = [
            dup_neg(coef(c, d, u + w, v), ZZ) if u + w >= a else [],
            dup_neg(coef(c, d, u, v + w), ZZ) if v + w >= b else [],
            coef(c - w, d, u, v),
            coef(c, d - w, u, v),
        ]
        rows.append([row[j] for j in act])
    return rows, act


def determinant_zz(rows):
    n = len(rows)
    z = []
    for perm in permutations(range(n)):
        s = [1]
        for i, j in enumerate(perm):
            s = dup_mul(s, rows[i][j], ZZ)
            if not s:
                break
        if s:
            inv = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
            if inv % 2:
                s = dup_neg(s, ZZ)
            z = dup_add(z, s, ZZ)
    return z


def rem_zz(n, p):
    d = len(p) - 1
    v = [0] * (max(n, d - 1) + 1)
    v[n] = 1
    for k in range(n, d - 1, -1):
        x = v[k]
        if x:
            for j in range(1, d + 1):
                v[k - j] -= x * p[j]
            v[k] = 0
    return v[:d]


def calc_exact(t, m, w, E):
    a, b, c, d = t
    A, B, C, D = [[int(x) for x in e] + [0] * (n + 1 - len(e)) for e, n in zip(E, t)]
    R = [rem_zz(i, A) for i in range(c + d + 1)]
    S = [rem_zz(i, B) for i in range(c + d + 1)]
    T = c + d - w
    pair = [(i, T - i) for i in range(a) if 0 <= T - i < b]
    out = [0] * len(pair)
    for j, u in enumerate(C):
        if not u:
            continue
        for k, v in enumerate(D):
            if not v or j + k > w:
                continue
            h = c - j
            l = d - k
            for i in range(h + 1):
                for n in range(l + 1):
                    z = u * v * comb(h, i) * comb(l, n) * (m ** n)
                    X = h - i + l - n
                    Y = i + n
                    for p_idx, (xx, yy) in enumerate(pair):
                        out[p_idx] += z * R[X][xx] * S[Y][yy]
    return out


def minor_gcd_strip19(M, n):
    g = 0
    for r_inds in combinations(range(M.rows), n):
        for c_inds in combinations(range(M.cols), n):
            g = gcd(g, abs(int(M.extract(r_inds, c_inds).det())))
            if strip_le_19(g) == 1:
                return 1
    return strip_le_19(g)


def load_w67_oracles(repo_dir):
    p = Path(repo_dir).joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave67",
        "review",
        "derived-h3",
        "check_large_q_remainders.py",
    )
    require(p.is_file(), f"missing Wave 67 oracle: {p}")
    tree = ast.parse(p.read_text(encoding="utf-8"))
    tree.body = [n for n in tree.body if isinstance(n, (ast.ImportFrom, ast.FunctionDef))]
    scope = {}
    exec(compile(tree, str(p), "exec"), scope)
    return scope["calc"], scope["solve"], scope["get_M"], scope["extend"]


def roots_count(pol, q):
    return sum(ev_mod(pol, x, q) == 0 for x in range(q))


def run_centered_trial(calc, solve, extend, shape, q, m, w0, mats, lead, small):
    act = mats[w0][1]
    v = [0] * 4
    for j, k in enumerate(act):
        v[k] = lead[j]
    state = extend([[1] + [0] * min(w0 - 1, n) for n in shape], w0, v, shape)
    require(not any(calc(shape, m, q, w0, state)), "leading kernel verification failed")
    states = [state]
    for w in range(w0 + 1, max(shape) + 1):
        mat, act_w = mats[w]
        next_states = []
        for s in states:
            part, basis = solve(mat, [(-r) % q for r in calc(shape, m, q, w, s)], q)
            if part is None:
                continue
            for coeff in product(range(q), repeat=len(basis)):
                vw = [0] * 4
                for j, k in enumerate(act_w):
                    vw[k] = (part[j] + sum(x * y[j] for x, y in zip(coeff, basis))) % q
                e = extend(s, w, vw, shape)
                require(not any(calc(shape, m, q, w, e)), "incorrect solved state")
                if small and any(len(pol) == n + 1 and roots_count(pol, q) != n for pol, n in zip(e, shape)):
                    continue
                next_states.append(e)
        states = next_states
        if not states:
            return w, 0
        require(len(states) <= 100000, "finite state cap exceeded")
    return None, len(states)


def main():
    t0 = time.monotonic_ns()
    repo_dir = os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79")
    calc, solve, get_M, extend = load_w67_oracles(repo_dir)
    m_sym = Symbol("m")

    shapes = [
        (a, 11, a + 9 - d, d)
        for a in range(3, 12)
        for d in range(2, (a + 9) // 2 + 1)
    ]
    require(len(shapes) == 61, f"expected 61 shapes, got {len(shapes)}")

    # 1. Centered Sub-branch B: slopes != -1 across all 61 shapes
    all_k0_counts = {"total": 0, "unit": 0, "generic": 0, "nonunit": 0}
    all_k0_exceptions = []
    for shape in shapes:
        kz = coef(shape[2], shape[3], shape[0] - 1, 10)
        fzlist = factor_list(Poly.from_list(kz, m_sym, domain=ZZ))[1]
        for f, _mult in fzlist:
            fz = [int(x) for x in f.all_coeffs()]
            if f.degree() == 1 and any(f.eval(x) == 0 for x in (0, 1, -1)):
                continue
            for w in range(4, max(shape) + 1):
                mat, act = matrix_zz(shape, w)
                g = 0
                for inds in combinations(range(len(mat)), len(act)):
                    det = determinant_zz([mat[i] for i in inds])
                    if det:
                        g = gcd(g, abs(int(dup_resultant(det, fz, ZZ))))
                    if strip_le_19(g) == 1:
                        break
                g = strip_le_19(g)
                all_k0_counts["total"] += 1
                if g == 1:
                    all_k0_counts["unit"] += 1
                elif g == 0:
                    all_k0_counts["generic"] += 1
                    all_k0_exceptions.append({"shape": list(shape), "f": fz, "w": w, "residual": 0})
                else:
                    all_k0_counts["nonunit"] += 1
                    all_k0_exceptions.append({"shape": list(shape), "f": fz, "w": w, "residual": g})

    require(all_k0_counts["generic"] == 0, "unexpected generic rank drop for m != -1")

    large_roots_checked = []
    large_quadratic_nonsquare = 0
    for exc in all_k0_exceptions:
        shape = tuple(exc["shape"])
        w = exc["w"]
        fz = exc["f"]
        res_val = exc["residual"]
        mod_factors = factorint(res_val)
        for q in sorted(mod_factors):
            q = int(q)
            require(trial_prime(q), f"exception modulus not prime: {q}")
            ff = Poly.from_list(fz, m_sym, modulus=q)
            mat, act = matrix_zz(shape, w)
            g_poly = ff
            for inds in combinations(range(len(mat)), len(act)):
                det = determinant_zz([mat[i] for i in inds])
                if det:
                    g_poly = g_poly.gcd(Poly.from_list(det, m_sym, modulus=q))
                if g_poly.degree() <= 0:
                    break
            roots = []
            if g_poly.degree() > 0:
                for pf, _pm in g_poly.factor_list()[1]:
                    if pf.degree() == 1:
                        pa, pb = (int(v) for v in pf.all_coeffs())
                        roots.append((-pb * pow(pa, -1, q)) % q)
                if not roots:
                    require(g_poly.degree() == 2, f"unexpected higher-degree gcd mod {q}")
                    a1, b1, c1 = (int(v) for v in g_poly.all_coeffs())
                    disc = (b1 * b1 - 4 * a1 * c1) % q
                    require(pow(disc, (q - 1) // 2, q) == q - 1, f"quadratic discriminant square mod {q}")
                    large_quadratic_nonsquare += 1
            for m_val in roots:
                mats = {ww: get_M(shape, m_val, q, ww) for ww in range(4, max(shape) + 1)}
                ns = {ww: solve(mm, [0] * len(mm), q)[1] for ww, (mm, _act) in mats.items()}
                nul = {ww: len(bb) for ww, bb in ns.items()}
                require(nul[w] == 1 and sum(nul.values()) == 1, f"non-unique nullity at {(shape, q, m_val)}")
                obs_w, surv = run_centered_trial(calc, solve, extend, shape, q, m_val, w, mats, ns[w][0], False)
                require(obs_w == 2 * w and surv == 0, f"failed to eliminate {(shape, q, m_val)} at 2w")
                large_roots_checked.append({
                    "shape": list(shape),
                    "q": q,
                    "m": m_val,
                    "w0": w,
                    "obstruction_weight": obs_w,
                })

    # 2. Centered Sub-branch B: slope m = -1 across all 61 shapes
    neg1_counts = {"total": 0, "unit": 0, "generic": 0, "nonunit": 0}
    neg1_generic = []
    neg1_finite = []
    for shape in shapes:
        k0_m1 = ev_neg1(coef(shape[2], shape[3], shape[0] - 1, 10))
        for w in range(4, max(shape) + 1):
            mat, act = matrix_zz(shape, w)
            g = abs(k0_m1)
            for inds in combinations(range(len(mat)), len(act)):
                det_m1 = ev_neg1(determinant_zz([mat[i] for i in inds]))
                g = gcd(g, abs(det_m1))
                if strip_le_19(g) == 1:
                    break
            g = strip_le_19(g)
            neg1_counts["total"] += 1
            if g == 1:
                neg1_counts["unit"] += 1
            elif g == 0:
                neg1_counts["generic"] += 1
                neg1_generic.append((shape, w))
            else:
                neg1_counts["nonunit"] += 1
                neg1_finite.append((shape, w, g))

    neg1_generic_checked = []
    for shape, w0 in neg1_generic:
        require(w0 == 4, f"unexpected generic m=-1 weight {w0} for {shape}")
        ma4, _act4 = matrix_zz(shape, 4)
        M4 = Matrix([[ev_neg1(f) for f in row] for row in ma4])
        r4 = M4.rank()
        ns4 = M4.nullspace()
        require(len(ns4) == 1, f"expected nullity 1 for generic m=-1 {shape}")
        g4 = minor_gcd_strip19(M4, r4)
        require(g4 == 1, f"rank guard failed for {shape}")
        vec = ns4[0]
        den = lcm(*(int(x.q) for x in vec))
        vv = [int(x * den) for x in vec]
        cnt = gcd(*map(abs, vv))
        vv = [x // cnt for x in vv]
        E = [[1, 0, 0, 0, x] for x in vv]
        ma8, _act8 = matrix_zz(shape, 8)
        M8 = Matrix([[ev_neg1(f) for f in row] for row in ma8])
        rhs8 = calc_exact(shape, -1, 8, E)
        aug8 = M8.row_join(Matrix(rhs8))
        g8 = minor_gcd_strip19(aug8, M8.cols + 1)
        require(g8 == 1, f"generic m=-1 W8 obstruction not unit for {shape}: {g8}")
        neg1_generic_checked.append({"shape": list(shape), "rank4": int(r4), "generic_lead": vv, "aug8_gcd_stripped": 1})

    neg1_finite_checked = []
    for shape, w0, res_val in neg1_finite:
        for q in sorted(factorint(res_val)):
            q = int(q)
            require(trial_prime(q), f"m=-1 exception not prime: {q}")
            m_val = q - 1
            mats = {ww: get_M(shape, m_val, q, ww) for ww in range(4, max(shape) + 1)}
            ns = {ww: solve(mm, [0] * len(mm), q)[1] for ww, (mm, _act) in mats.items()}
            nul = {ww: len(bb) for ww, bb in ns.items()}
            require(nul[w0] == 1 and sum(v for k, v in nul.items() if k >= w0) == 1, "m=-1 finite non-unique nullity")
            obs_w, surv = run_centered_trial(calc, solve, extend, shape, q, m_val, w0, mats, ns[w0][0], False)
            require(obs_w == 2 * w0 and surv == 0, f"m=-1 finite not eliminated at 2*w0: {(shape, q, w0)}")
            neg1_finite_checked.append({"shape": list(shape), "q": q, "m": m_val, "w0": w0, "obstruction_weight": obs_w})

    # 3. Small proper primes q in {13, 17, 19} (q > max(shape)) for centered Sub-branch B
    small_non_neg1_points = 0
    small_non_neg1_tested = 0
    small_neg1_points = 0
    small_neg1_tested = 0
    small_survivors = 0
    for shape in shapes:
        pol = coef(shape[2], shape[3], shape[0] - 1, 10)
        for q in (13, 17, 19):
            if q <= max(shape):
                continue
            for m_val in range(2, q):
                if ev_mod(pol, m_val, q) != 0:
                    continue
                mats = {ww: get_M(shape, m_val, q, ww) for ww in range(4, max(shape) + 1)}
                ns = {ww: solve(mm, [0] * len(mm), q)[1] for ww, (mm, _act) in mats.items()}
                if not any(ns.values()):
                    continue
                is_neg1 = (m_val == q - 1)
                if is_neg1:
                    small_neg1_points += 1
                else:
                    small_non_neg1_points += 1
                for w0, basis in ns.items():
                    if not basis:
                        continue
                    require(q ** len(basis) <= 100000, "small-prime initial state cap exceeded")
                    for coeff in product(range(q), repeat=len(basis)):
                        if not any(coeff):
                            continue
                        lead = [sum(x * y[j] for x, y in zip(coeff, basis)) % q for j in range(len(basis[0]))]
                        _obs_w, surv = run_centered_trial(calc, solve, extend, shape, q, m_val, w0, mats, lead, True)
                        small_survivors += surv
                        if is_neg1:
                            small_neg1_tested += 1
                        else:
                            small_non_neg1_tested += 1

    require(small_survivors == 0, f"small proper prime centered survivors: {small_survivors}")

    # 4. NEW Wave 79: Centering obstruction audit (v_1 != 0) across all 61 canonical shapes
    centering_zero_det = []
    centering_zero_res_raw = 0
    centering_zero_res_after_strip_m = []
    centering_shapes_with_stripped_res_gt1 = 0
    centering_res_primes_gt_max = set()
    centering_m1_slope_only_count = 0
    centering_neg1_survivors = []
    centering_proper_survivors = []
    centering_small_q_survivors = []
    centering_lc_common_primes = set()

    for shape in shapes:
        a, b, c, d = shape
        mx = max(shape)
        k0 = coef(c, d, a - 1, b - 1)
        m00 = coef(c - 1, d, a - 1, b - 2)
        m01 = coef(c, d - 1, a - 1, b - 2)
        m10 = coef(c - 1, d, a - 2, b - 1)
        m11 = coef(c, d - 1, a - 2, b - 1)
        det = dup_sub(dup_mul(m00, m11, ZZ), dup_mul(m01, m10, ZZ), ZZ)
        if not det:
            centering_zero_det.append(list(shape))
            continue

        raw_res = abs(int(dup_resultant(k0, det, ZZ)))
        if raw_res == 0:
            centering_zero_res_raw += 1
            fk0_zz = Poly.from_list(k0, m_sym, domain=ZZ)
            fdet_zz = Poly.from_list(det, m_sym, domain=ZZ)
            g_zz = fk0_zz.gcd(fdet_zz)
            g_zz_stripped_m = strip_trailing_zeros([int(v) for v in g_zz.all_coeffs()])
            require(len(g_zz_stripped_m) == 1, f"non-monomial common ZZ factor for {shape}: {g_zz}")

        k0_s = strip_trailing_zeros(k0)
        det_s = strip_trailing_zeros(det)
        res_s = abs(int(dup_resultant(k0_s, det_s, ZZ)))
        if res_s == 0:
            centering_zero_res_after_strip_m.append(list(shape))
            continue

        # Slope m = -1 explicit check
        g_m1 = strip_le(gcd(abs(ev_neg1(k0)), abs(ev_neg1(det))), mx)
        if g_m1 != 1:
            centering_neg1_survivors.append({"shape": list(shape), "stripped_gcd": int(g_m1)})

        sr = strip_le(res_s, mx)
        if sr > 1:
            centering_shapes_with_stripped_res_gt1 += 1
            facs = factorint(sr)
            for q in sorted(facs):
                q = int(q)
                require(trial_prime(q), f"centering resultant factor not prime: {q}")
                require(q > mx, f"unexpected small prime {q} <= {mx}")
                centering_res_primes_gt_max.add(q)
                fk0_q = Poly.from_list(k0_s, m_sym, modulus=q)
                fdet_q = Poly.from_list(det_s, m_sym, modulus=q)
                if fk0_q.degree() < len(k0_s) - 1 and fdet_q.degree() < len(det_s) - 1:
                    centering_lc_common_primes.add(q)
                gq = fk0_q.gcd(fdet_q)
                if gq.degree() > 0:
                    factors_q = gq.factor_list()[1]
                    only_m_minus_1 = True
                    non_trivial = []
                    for pf, _pm in factors_q:
                        if pf.degree() == 1:
                            pa, pb = (int(v) for v in pf.all_coeffs())
                            r = (-pb * pow(pa, -1, q)) % q
                            if r != 1:
                                only_m_minus_1 = False
                                non_trivial.append(r)
                        else:
                            only_m_minus_1 = False
                            non_trivial.append([int(v) for v in pf.all_coeffs()])
                    if only_m_minus_1:
                        centering_m1_slope_only_count += 1
                    else:
                        centering_proper_survivors.append({
                            "shape": list(shape),
                            "q": q,
                            "non_trivial": non_trivial,
                        })

        # Exhaustive small proper-prime cross-check for m in {2, ..., q-1}
        for q in (13, 17, 19):
            if q <= mx:
                continue
            for m_val in range(2, q):
                if ev_mod(k0, m_val, q) == 0 and ev_mod(det, m_val, q) == 0:
                    centering_small_q_survivors.append({
                        "shape": list(shape),
                        "q": q,
                        "m": m_val,
                    })

    floats, asserts, divs = ast_audit_self(__file__)
    ast_ok = (floats == 0 and asserts == 0 and divs == 0)
    require(ast_ok, f"AST audit failed: floats={floats}, asserts={asserts}, divs={divs}")

    centered_ok = (
        len(shapes) == 61
        and all_k0_counts["generic"] == 0
        and len(large_roots_checked) == 5
        and large_quadratic_nonsquare == 1
        and len(neg1_generic_checked) == 3
        and len(neg1_finite_checked) == 1
        and small_survivors == 0
    )
    centering_ok = (
        len(centering_zero_det) == 0
        and len(centering_zero_res_after_strip_m) == 0
        and len(centering_neg1_survivors) == 0
        and len(centering_proper_survivors) == 0
        and len(centering_small_q_survivors) == 0
        and len(centering_lc_common_primes) == 0
    )
    require(centered_ok, "centered Sub-branch B check failed")
    require(centering_ok, "centering obstruction audit found unexpected survivor")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    result = {
        "track": "T01",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "shapes_checked": len(shapes),
        "centered_eliminated": len(shapes),
        "elapsed_ms": elapsed_ms,
        "checks": {
            "ast_0_0_0": ast_ok,
            "all_61_centered_subbranch_b_eliminated": centered_ok,
            "all_61_centering_obstruction_audited": centering_ok,
            "centered_m_not_neg1_all_572_resolved": all_k0_counts["total"] == 572,
            "centered_m_neg1_all_572_resolved": neg1_counts["total"] == 572,
            "small_proper_primes_0_survivors": small_survivors == 0,
            "centering_zero_proper_prime_exceptions": len(centering_proper_survivors) == 0,
            "centering_zero_neg1_exceptions": len(centering_neg1_survivors) == 0,
        },
        "centered_summary": {
            "non_neg1_counts": all_k0_counts,
            "non_neg1_large_roots_eliminated": large_roots_checked,
            "non_neg1_quadratic_nonsquare_count": large_quadratic_nonsquare,
            "neg1_counts": neg1_counts,
            "neg1_generic_w8_eliminated": neg1_generic_checked,
            "neg1_finite_eliminated": neg1_finite_checked,
            "small_non_neg1_rank_drop_points": small_non_neg1_points,
            "small_non_neg1_leading_choices_tested": small_non_neg1_tested,
            "small_neg1_rank_drop_points": small_neg1_points,
            "small_neg1_leading_choices_tested": small_neg1_tested,
            "small_survivors": small_survivors,
        },
        "centering_summary": {
            "zero_det_shapes": centering_zero_det,
            "raw_zero_resultant_pure_m_shapes": centering_zero_res_raw,
            "zero_resultant_after_stripping_m": centering_zero_res_after_strip_m,
            "shapes_with_stripped_res_gt_1": centering_shapes_with_stripped_res_gt1,
            "res_primes_gt_max_shape": sorted(centering_res_primes_gt_max),
            "shape_prime_pairs_only_m_eq_1": centering_m1_slope_only_count,
            "neg1_survivors": centering_neg1_survivors,
            "proper_prime_v1_nonzero_survivors": centering_proper_survivors,
            "small_q_crosscheck_survivors": centering_small_q_survivors,
            "lc_common_primes": sorted(centering_lc_common_primes),
        },
        "ast_counts": {"floats": floats, "asserts": asserts, "divs": divs},
    }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
