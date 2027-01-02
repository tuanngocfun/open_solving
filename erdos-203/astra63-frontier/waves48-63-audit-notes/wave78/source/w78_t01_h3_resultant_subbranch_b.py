#!/usr/bin/env python3
"""Wave 78 Track 1: GCD-Resultant Elimination Extended to Sub-branch B
(v_2 = v_3 = 0) Across All 48 Outside-K_0 Factors.

1. Reproduces the Wave 77 GCD-resultant intersection on all 48 outside-K_0
   factors for v_2 = 0, v_3 != 0 (confirming 47 intersections are 1,
   row 46 is 23^2 = 529 with no simultaneous K_0 = f = 0 root at q = 23,
   all 48 factors are primitive, and all LC primes are <= 13).
2. Extends the exact same GCD-resultant intersection method (without factoring
   hundred-bit residuals) to Sub-branch B (v_2 = v_3 = 0) across all 48
   outside-K_0 factors and ALL weights w = 4..max(shape) (440 (row, w) pairs).
   Uses the exact get_M-matched M_w matrix (verified against Wave 67's
   independent polynomial-remainder oracle get_M).
3. Scans all small proper primes q <= 19 (q in {13, 17, 19} with q > max(shape))
   and directly tests every small proper common root K_0 = f = 0 in Sub-branch B
   (v_2 = v_3 = 0) up to w <= max(shape) (noting elimination weight <= 8).

Honors ERDOS_REPO_DIR (default /tmp/repo_w78).
Fail-closed. AST 0/0/0: 0 float literals, 0 assert, 0 ast.Div.
Emits EXACTLY ONE JSON object line on stdout.
"""

import ast
import importlib.util
import json
import os
import sys
import time
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path

from sympy import QQ, ZZ
from sympy.polys.densearith import dup_add, dup_mul, dup_neg, dup_rem
from sympy.polys.euclidtools import dup_resultant

SMALL_STRIP_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)
EXPECTED_LC_PRIMES = [2, 3, 5, 7, 11, 13]
EXPECTED_OUTSIDE_K0_COUNT = 48
EXPECTED_W77_RESIDUAL_GT1 = 45
EXPECTED_SMALL_ROOT_COUNT = 7
EXPECTED_Q23_ROOT_COUNT = 2
EXPECTED_ROW46_INTERSECTION = 529


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED: {msg}")


def self_ast_audit(script_path):
    src = Path(script_path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(script_path))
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
    require(
        floats == 0 and asserts == 0 and divs == 0,
        f"AST audit failed: floats={floats}, asserts={asserts}, divs={divs}",
    )
    return {"floats": floats, "asserts": asserts, "divs": divs}


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_ast_helpers(path):
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    tree.body = [
        n
        for n in tree.body
        if isinstance(n, (ast.Expr, ast.ImportFrom, ast.FunctionDef))
    ]
    env = {}
    exec(compile(tree, str(path), "exec"), env)
    return env


def strip_small_primes(n):
    if n == 0:
        return 0
    rem = abs(n)
    for q in SMALL_STRIP_PRIMES:
        while rem % q == 0:
            rem //= q
    return rem


def k0_poly_coeffs(shape):
    _, b, c, d = shape
    v0 = b - 1
    kz = [
        comb(c, v0 - j) * comb(d, j) if 0 <= v0 - j <= c else 0
        for j in range(d, -1, -1)
    ]
    while kz and not kz[0]:
        kz.pop(0)
    return kz


def k0_eval_mod(shape, m, q):
    _, b, c, d = shape
    v0 = b - 1
    total = 0
    for j in range(d + 1):
        if 0 <= v0 - j <= c:
            total = (total + comb(c, v0 - j) * comb(d, j) * pow(m, j, q)) % q
    return total


def eval_poly_mod(coeffs, x, q):
    acc = 0
    for c in coeffs:
        acc = (acc * x + c) % q
    return acc


def roots_count(coeffs, q):
    n = 0
    for x in range(q):
        if eval_poly_mod(coeffs, x, q) == 0:
            n += 1
    return n


def verify_mw_matches_oracle(get_m):
    """Verify exact match of conditional M_w formula against Wave 67 get_M."""
    def k_mod(u, v, s, t, m, q):
        if min(u, v, s, t) < 0 or u + v != s + t:
            return 0
        total = 0
        for i in range(t + 1):
            if 0 <= v - i <= s:
                total = (total + comb(s, v - i) * comb(t, i) * pow(m, i, q)) % q
        return total

    test_shapes = (
        (3, 11, 7, 5),
        (3, 11, 10, 2),
        (4, 11, 10, 3),
        (5, 11, 7, 7),
        (10, 11, 12, 7),
    )
    q = 101
    m = 37
    checked = 0
    for shape in test_shapes:
        a, b, c, d = shape
        for ww in range(1, max(shape) + 1):
            m_ref, act_ref = get_m(shape, m, q, ww)
            tdeg = c + d - ww
            pairs = [(i, tdeg - i) for i in range(a) if 0 <= tdeg - i < b]
            act = [i for i, n in enumerate(shape) if n >= ww]
            require(act == act_ref, f"active cols mismatch {shape} w={ww}")
            m_ours = []
            for x, y in pairs:
                row = (
                    (-k_mod(x + ww, y, c, d, m, q)) % q if x + ww >= a else 0,
                    (-k_mod(x, y + ww, c, d, m, q)) % q if y + ww >= b else 0,
                    k_mod(x, y, c - ww, d, m, q) % q,
                    k_mod(x, y, c, d - ww, m, q) % q,
                )
                m_ours.append(tuple(row[j] for j in act))
            require(m_ours == m_ref, f"M_w matrix mismatch {shape} w={ww}")
            checked += 1
    return checked


def compute_w77_v3_nonzero_row(shape, fz, fp, k0f):
    """Exact Wave 77 GCD-resultant check for v_2 = 0, v_3 != 0."""
    a, b, c, d = shape

    def reduce(p):
        return tuple(dup_rem(list(p), fp, QQ))

    def add(p, q):
        return tuple(dup_add(list(p), list(q), QQ))

    def neg(p):
        return tuple(dup_neg(list(p), QQ))

    def mul(p, q):
        return reduce(dup_mul(list(p), list(q), QQ))

    @lru_cache(None)
    def k(u, v, s, t):
        if min(u, v, s, t) < 0 or u + v != s + t:
            return ()
        cs = [
            QQ(comb(s, v - i) * comb(t, i)) if 0 <= v - i <= s else QQ.zero
            for i in range(t, -1, -1)
        ]
        while cs and not cs[0]:
            cs.pop(0)
        return reduce(cs)

    def matrix(ww):
        out = []
        for t in range(ww + 1):
            x = a - 1 - ww + t
            y = b - 1 - t
            out.append(
                (
                    k(x + ww, y, c, d),
                    k(x, y + ww, c, d),
                    k(x, y, c - ww, d),
                    k(x, y, c, d - ww),
                )
            )
        return tuple(out)

    def det_factory(mat):
        @lru_cache(None)
        def det(rr, cc):
            if not rr:
                return (QQ.one,)
            out = ()
            for j, i in enumerate(cc):
                pv = mat[rr[0]][i]
                if pv:
                    y = mul(pv, det(rr[1:], cc[:j] + cc[j + 1 :]))
                    out = add(out, y if j % 2 == 0 else neg(y))
            return out

        return det

    m3 = matrix(3)
    det3 = det_factory(m3)
    vec = None
    for rr in combinations(range(4), 3):
        cand = tuple(
            neg(det3(rr, tuple(i for i in range(4) if i != j)))
            if j % 2
            else det3(rr, tuple(i for i in range(4) if i != j))
            for j in range(4)
        )
        if any(cand):
            vec = cand
            break
    require(vec is not None, f"M3 rank < 3 on {shape}")

    for row in m3:
        acc = ()
        for x, y in zip(row, vec):
            acc = add(acc, mul(x, y))
        require(not acc, f"M3 kernel check failed on {shape}")

    m6 = matrix(6)
    rhs = []
    for t in range(7):
        x = a - 7 + t
        y = b - 1 - t
        z = ()
        for j, l in combinations(range(4), 2):
            ds = [0, 0, 0, 0]
            ds[j] = 3
            ds[l] = 3
            z = add(
                z,
                mul(mul(vec[j], vec[l]), k(x + ds[0], y + ds[1], c - ds[2], d - ds[3])),
            )
        for j, n in enumerate((a, b)):
            if n < 6:
                z = add(z, mul(mul(vec[j], vec[j]), m6[t][j]))
        rhs.append(neg(z))

    active = [i for i, n in enumerate(shape) if n >= 6]
    ncols = len(active) + 1
    aug = tuple(tuple(row[j] for j in active) + (r,) for row, r in zip(m6, rhs))
    det6 = det_factory(aug)

    g = 0
    for rr in combinations(range(7), ncols):
        dd = det6(rr, tuple(range(ncols)))
        if not dd:
            continue
        den = lcm(*(int(z.denominator) for z in dd))
        zz = [int(z.numerator) * (den // int(z.denominator)) for z in dd]
        g = gcd(g, abs(int(dup_resultant(zz, fz, ZZ))))
        if g == 1:
            break
    require(g > 0, f"all augmented W6 minors vanished on {shape}")
    res = strip_small_primes(g)
    inter = gcd(res, k0f)
    return res, inter


def compute_exact_mw_res_gcd(shape, fz, fp, ww):
    """Exact GCD of resultants of all full-column minors of M_w with f."""
    a, b, c, d = shape
    active = [i for i, n in enumerate(shape) if n >= ww]
    ncols = len(active)
    tdeg = c + d - ww
    pairs = [(i, tdeg - i) for i in range(a) if 0 <= tdeg - i < b]
    require(ncols >= 1 and len(pairs) >= ncols, f"degenerate M_{ww} on {shape}")

    def reduce(p):
        return tuple(dup_rem(list(p), fp, QQ))

    def add(p, q):
        return tuple(dup_add(list(p), list(q), QQ))

    def neg(p):
        return tuple(dup_neg(list(p), QQ))

    def mul(p, q):
        return reduce(dup_mul(list(p), list(q), QQ))

    @lru_cache(None)
    def k(u, v, s, t):
        if min(u, v, s, t) < 0 or u + v != s + t:
            return ()
        cs = [
            QQ(comb(s, v - i) * comb(t, i)) if 0 <= v - i <= s else QQ.zero
            for i in range(t, -1, -1)
        ]
        while cs and not cs[0]:
            cs.pop(0)
        return reduce(cs)

    mat = []
    for x, y in pairs:
        row = (
            neg(k(x + ww, y, c, d)) if x + ww >= a else (),
            neg(k(x, y + ww, c, d)) if y + ww >= b else (),
            k(x, y, c - ww, d),
            k(x, y, c, d - ww),
        )
        mat.append(tuple(row[j] for j in active))
    mat = tuple(mat)

    @lru_cache(None)
    def det(rr, cc):
        if not rr:
            return (QQ.one,)
        out = ()
        for j, i in enumerate(cc):
            pv = mat[rr[0]][i]
            if pv:
                y = mul(pv, det(rr[1:], cc[:j] + cc[j + 1 :]))
                out = add(out, y if j % 2 == 0 else neg(y))
        return out

    g = 0
    for rr in combinations(range(len(pairs)), ncols):
        dd = det(rr, tuple(range(ncols)))
        if not dd:
            continue
        den = lcm(*(int(z.denominator) for z in dd))
        zz = [int(z.numerator) * (den // int(z.denominator)) for z in dd]
        g = gcd(g, abs(int(dup_resultant(zz, fz, ZZ))))
        if g == 1:
            break
    return g, len(pairs), ncols


def test_subbranch_b_finite(w67, tup, q, m):
    """Exhaustive ordinary-polynomial elimination for v_2 = v_3 = 0 at (tup, q, m)."""
    calc = w67["calc"]
    solve = w67["solve"]
    get_m = w67["get_M"]
    extend = w67["extend"]

    e0 = [[1, 0, 0, 0] for _ in tup]
    require(not any(calc(tup, m, q, 0, e0)), "K0 failed")
    require(not any(calc(tup, m, q, 1, e0)), "v1=0 failed")
    require(not any(calc(tup, m, q, 2, e0)), "v2=0 failed")
    require(not any(calc(tup, m, q, 3, e0)), "v3=0 failed")

    # Test smallest nonzero weight w0 in 4..max(tup)
    w_elim = 0
    for w0 in range(4, max(tup) + 1):
        mw, aw = get_m(tup, m, q, w0)
        part, basis = solve(mw, [0] * len(mw), q)
        if not basis:
            continue
        # Nonzero kernel exists at w0: exhaustively test all nonzero kernel vectors
        require(q ** len(basis) <= 100000, f"kernel too large at w0={w0}")
        for scales in product(range(q), repeat=len(basis)):
            if not any(scales):
                continue
            v = [0, 0, 0, 0]
            for j, i in enumerate(aw):
                v[i] = sum(sc * vec[j] for sc, vec in zip(scales, basis)) % q
            st = extend([[1] + [0] * min(n, w0 - 1) for n in tup], w0, v, tup)
            require(not any(calc(tup, m, q, w0, st)), "w0 state mismatch")
            states = [st]
            elim_at = None
            for w in range(w0 + 1, max(tup) + 1):
                mw2, aw2 = get_m(tup, m, q, w)
                nxt = []
                for es in states:
                    res = calc(tup, m, q, w, es)
                    pw, bbw = solve(mw2, [-r % q for r in res], q)
                    if pw is None:
                        continue
                    for sc2 in product(range(q), repeat=len(bbw)):
                        vv = [0, 0, 0, 0]
                        for j, i in enumerate(aw2):
                            vv[i] = (
                                pw[j] + sum(s * bv[j] for s, bv in zip(sc2, bbw))
                            ) % q
                        en = extend(es, w, vv, tup)
                        if any(
                            len(ep) == deg + 1 and roots_count(ep, q) != deg
                            for ep, deg in zip(en, tup)
                        ):
                            continue
                        nxt.append(en)
                states = nxt
                if not states:
                    elim_at = w
                    break
            require(elim_at is not None, f"surviving state at {tup} q={q} m={m} w0={w0}")
            if elim_at > w_elim:
                w_elim = elim_at
    return w_elim


def main():
    t0 = time.monotonic_ns()
    ast_stats = self_ast_audit(__file__)
    repo = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))
    base = repo.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    w65_path = base.joinpath("wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py")
    w67_path = base.joinpath("wave67", "review", "derived-h3", "check_large_q_remainders.py")
    require(w65_path.exists(), f"Missing W65 module: {w65_path}")
    require(w67_path.exists(), f"Missing W67 oracle: {w67_path}")

    w65 = load_module("w65", w65_path)
    w67 = load_ast_helpers(w67_path)

    oracle_pairs_checked = verify_mw_matches_oracle(w67["get_M"])

    cases = w65.enumerate_h3_outside_k0()
    require(
        len(cases) == EXPECTED_OUTSIDE_K0_COUNT,
        f"Expected {EXPECTED_OUTSIDE_K0_COUNT} outside-K0 factors, got {len(cases)}",
    )

    lc_primes = set()
    w77_residual_gt1 = 0
    w77_unit_intersections = 0
    w77_row46_intersection = None
    small_roots = []
    q23_roots = []
    subbranch_b_pairs = 0
    subbranch_b_eliminated_pairs = 0
    subbranch_b_exceptions = []
    subbranch_b_rows_eliminated = 0
    subbranch_b_by_w = {}

    for idx, (shape, f, _) in enumerate(cases, 1):
        fz = [int(c) for c in f.all_coeffs()]
        fp = [QQ(c) for c in fz]
        require(gcd(*(abs(x) for x in fz)) == 1, f"row {idx} factor not primitive")

        lc = abs(fz[0])
        lc_rem = lc
        for q in SMALL_STRIP_PRIMES:
            if lc_rem % q == 0:
                lc_primes.add(q)
            while lc_rem % q == 0:
                lc_rem //= q
        require(lc_rem == 1, f"row {idx} has LC prime > 19: {lc_rem}")

        kz = k0_poly_coeffs(shape)
        k0f = abs(int(dup_resultant(kz, fz, ZZ)))
        require(k0f > 0, f"row {idx} has common QQ root with K0")

        # 1. Reproduce Wave 77 v_2 = 0, v_3 != 0 intersection
        res_w77, inter_w77 = compute_w77_v3_nonzero_row(shape, fz, fp, k0f)
        if res_w77 > 1:
            w77_residual_gt1 += 1
        if idx == 46:
            w77_row46_intersection = inter_w77
            require(
                inter_w77 == EXPECTED_ROW46_INTERSECTION,
                f"row 46 intersection={inter_w77}, expected {EXPECTED_ROW46_INTERSECTION}",
            )
        else:
            require(inter_w77 == 1, f"row {idx} unexpected W77 intersection={inter_w77}")
            w77_unit_intersections += 1

        # 2. Direct small proper prime scan q in {13, 17, 19, 23}
        for q in (13, 17, 19, 23):
            if q <= max(shape):
                continue
            for m in range(2, q):
                if k0_eval_mod(shape, m, q) == 0 and eval_poly_mod(fz, m, q) == 0:
                    if q == 23:
                        q23_roots.append((idx, list(shape), q, m))
                        require(idx != 46, "unexpected q=23 root at row 46")
                    else:
                        small_roots.append((idx, list(shape), q, m))

        # 3. NEW Wave 78 Sub-branch B (v_2 = v_3 = 0): M_w intersection for all w=4..max(shape)
        row_ok = True
        for ww in range(4, max(shape) + 1):
            gw, nrows, ncols = compute_exact_mw_res_gcd(shape, fz, fp, ww)
            gw_s = strip_small_primes(gw)
            iw = gcd(k0f, gw_s)
            subbranch_b_pairs += 1
            subbranch_b_by_w[str(ww)] = subbranch_b_by_w.get(str(ww), 0) + 1
            if iw == 1:
                subbranch_b_eliminated_pairs += 1
            else:
                row_ok = False
                subbranch_b_exceptions.append(
                    {
                        "row": idx,
                        "shape": list(shape),
                        "w": ww,
                        "nrows": nrows,
                        "ncols": ncols,
                        "intersection": str(iw),
                    }
                )
        if row_ok:
            subbranch_b_rows_eliminated += 1

    # 4. Finite check of Sub-branch B (v_2 = v_3 = 0) at small proper q <= 19 common roots
    small_root_results = []
    for idx, shape_list, q, m in small_roots:
        w_elim = test_subbranch_b_finite(w67, tuple(shape_list), q, m)
        small_root_results.append(
            {
                "row": idx,
                "shape": shape_list,
                "q": q,
                "m": m,
                "max_elim_weight": w_elim,
                "eliminated_le_8": w_elim <= 8,
            }
        )

    require(sorted(lc_primes) == EXPECTED_LC_PRIMES, f"LC primes={sorted(lc_primes)}")
    require(w77_residual_gt1 == EXPECTED_W77_RESIDUAL_GT1, f"W77 res>1={w77_residual_gt1}")
    require(w77_unit_intersections == 47, f"W77 units={w77_unit_intersections}")
    require(len(small_roots) == EXPECTED_SMALL_ROOT_COUNT, f"small_roots={len(small_roots)}")
    require(len(q23_roots) == EXPECTED_Q23_ROOT_COUNT, f"q23_roots={len(q23_roots)}")
    require(subbranch_b_rows_eliminated == 48, f"subB rows={subbranch_b_rows_eliminated}")
    require(not subbranch_b_exceptions, f"subB exceptions={subbranch_b_exceptions}")
    require(
        all(r["eliminated_le_8"] for r in small_root_results),
        "some small proper root not eliminated at w<=8",
    )

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    payload = {
        "track": "T01",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": {
            "ast_0_0_0": True,
            "oracle_mw_match": True,
            "all_48_primitive": True,
            "lc_primes_le_13": True,
            "w77_reproduction_47_units_row46_529": True,
            "w77_row46_no_q23_common_root": True,
            "w78_subbranch_b_all_48_eliminated_gt_19": True,
            "w78_subbranch_b_all_440_row_w_pairs_unit": True,
            "small_proper_q_le_19_all_7_eliminated_le_8": True,
        },
        "ast": ast_stats,
        "elapsed_ms": elapsed_ms,
        "oracle_pairs_checked": oracle_pairs_checked,
        "outside_k0_factors": len(cases),
        "lc_primes": sorted(lc_primes),
        "w77_v3_nonzero": {
            "residuals_gt_1": w77_residual_gt1,
            "unit_intersections": w77_unit_intersections,
            "row46_intersection": w77_row46_intersection,
            "q23_common_roots": q23_roots,
        },
        "w78_subbranch_b": {
            "rows_eliminated_for_q_gt_19": subbranch_b_rows_eliminated,
            "total_row_w_pairs": subbranch_b_pairs,
            "eliminated_row_w_pairs": subbranch_b_eliminated_pairs,
            "exceptions_q_gt_19": subbranch_b_exceptions,
            "counts_by_weight": subbranch_b_by_w,
        },
        "small_proper_q_le_19": {
            "common_root_count": len(small_roots),
            "results": small_root_results,
        },
    }
    print(json.dumps(payload, sort_keys=True))


if __name__ == "__main__":
    main()
