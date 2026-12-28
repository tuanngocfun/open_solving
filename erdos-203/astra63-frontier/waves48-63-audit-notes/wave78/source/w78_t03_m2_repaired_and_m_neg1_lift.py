#!/usr/bin/env python3
"""Wave 78 Track 3: M2 Zero-Weight2 Bug Fix, 1,234 Normalized Local Covers
& Generic m = -1 Infinite Family Verification (including mod q^2 lift tests).

Pure exact integer/modular arithmetic: AST 0/0/0 (0 floats, 0 assert, 0 ast.Div).
Honors ERDOS_REPO_DIR (default /tmp/repo_w78).
Fail-closed: emits exactly one JSON object line on stdout.
"""
import hashlib
import json
import os
import sys
import time
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path

EXPECTED_HEAD = "4a97a66621d605f61afe2227a24a47e0d104b03d"
EXPECTED_T01_SHA = "c63a8a93e3964f7fdebb299b2c2f82f813007716abb77d572c239411fbe6ba75"
EXTRA_KEY = ((4, 11, 7, 6), 13, 2)


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def make_fast_calc(t, m0, q):
    a, b, c, d = t
    C = [[comb(n, k) % q for k in range(n + 1)] for n in range(c + d + 1)]
    Pm = [pow(m0, n, q) for n in range(d + 1)]
    xy_table = {}
    for j in range(c + 1):
        h = c - j
        for k in range(d + 1):
            l = d - k
            tot = h + l
            arr = [0] * (tot + 1)
            for i in range(h + 1):
                ci = C[h][i]
                for n in range(l + 1):
                    y = i + n
                    arr[y] = (arr[y] + ci * C[l][n] * Pm[n]) % q
            xy_table[(j, k)] = [(tot - y, y, val) for y, val in enumerate(arr) if val]

    def rem_table(poly, deg, max_pow):
        tbl = []
        cur = [0] * deg
        cur[0] = 1
        tbl.append(tuple(cur))
        neg_p = [(-poly[deg - i]) % q for i in range(deg)]
        for _ in range(max_pow):
            lead = cur[deg - 1]
            if lead:
                nxt = [0] * deg
                nxt[0] = (lead * neg_p[0]) % q
                for i in range(1, deg):
                    nxt[i] = (cur[i - 1] + lead * neg_p[i]) % q
                cur = nxt
            else:
                cur = [0] + cur[:-1]
            tbl.append(tuple(cur))
        return tbl

    def fast_calc(w, E):
        eA, eB, eC, eD = [list(e) + [0] * (n + 1 - len(e)) for e, n in zip(E, t)]
        R = rem_table(eA, a, c + d)
        S = rem_table(eB, b, c + d)
        Tdeg = c + d - w
        pair = [(i, Tdeg - i) for i in range(a) if 0 <= Tdeg - i < b]
        out = [0] * len(pair)
        for j, u in enumerate(eC):
            if not u:
                continue
            for k, v in enumerate(eD):
                if not v or j + k > w:
                    continue
                uv = (u * v) % q
                for X, Y, cv in xy_table[(j, k)]:
                    z = (uv * cv) % q
                    rx = R[X]
                    sy = S[Y]
                    for p, (xx, yy) in enumerate(pair):
                        out[p] = (out[p] + z * rx[xx] * sy[yy]) % q
        return out

    return fast_calc


def solve_mod(M, rhs, q):
    mat = [list(row) + [v] for row, v in zip(M, rhs)]
    nc = len(M[0]) if M else 0
    piv = []
    r = 0
    for j in range(nc):
        p = next((i for i in range(r, len(mat)) if mat[i][j] % q), None)
        if p is None:
            continue
        mat[r], mat[p] = mat[p], mat[r]
        inv = pow(mat[r][j] % q, -1, q)
        mat[r] = [(u * inv) % q for u in mat[r]]
        for i in range(len(mat)):
            if i != r:
                v = mat[i][j]
                if v:
                    mat[i] = [(x - v * y) % q for x, y in zip(mat[i], mat[r])]
        piv.append(j)
        r += 1
    if any(not any(row[:-1]) and row[-1] for row in mat):
        return None, None
    free = [j for j in range(nc) if j not in piv]
    part = [0] * nc
    for i, j in enumerate(piv):
        part[j] = mat[i][-1]
    bases = []
    for f in free:
        v = [0] * nc
        v[f] = 1
        for i, j in enumerate(piv):
            v[j] = (-mat[i][f]) % q
        bases.append(v)
    return part, bases


def extend_state(E, w, v, t):
    return [e + [v[i]] if w <= t[i] else e for i, e in enumerate(E)]


def left_null(M, q):
    if not M or not M[0]:
        return []
    return solve_mod(list(zip(*M)), [0] * len(M[0]), q)[1]


def get_M(fc, t, q, w):
    E = [[1] + [0] * min(n, w - 1) for n in t]
    base = fc(w, E)
    need(not any(base), "unexpected nonzero background")
    active = [i for i, n in enumerate(t) if w <= n]
    cols = []
    for i in active:
        v = [0] * 4
        v[i] = 1
        cols.append(fc(w, extend_state(E, w, v, t)))
    return list(zip(*cols)), active


def solve_linear_1d(eqs, q):
    x_val = None
    for a, b in eqs:
        a %= q
        b %= q
        if a == 0:
            if b != 0:
                return ("none", None)
            continue
        x = (-b * pow(a, -1, q)) % q
        if x_val is None:
            x_val = x
        elif x_val != x:
            return ("none", None)
    if x_val is None:
        return ("all", None)
    return ("unique", x_val)


def check_split_and_cover(E, t, m0, q):
    sets = []
    for poly, n in zip(E, t):
        need(len(poly) == n + 1, f"undersized polynomial: got {len(poly)}, expected {n + 1}")
        rr = []
        for x in range(q):
            val = 0
            for coef in poly:
                val = (val * x + coef) % q
            if val == 0:
                rr.append(x)
        if len(rr) != n:
            return None
        need(sum(rr) % q == 0, f"uncentered root set: {rr}")
        sets.append(rr)
    A, B, C, D = sets
    ok = all(((a + b) % q in C or (a + m0 * b) % q in D) for a in A for b in B)
    need(ok, "not an actual cover")
    return sets


def enumerate_key_repaired(t, q, m0, zero_only=False):
    """Repaired M2 exact enumerator fixing the wave77 zero-weight2 missing-coefficient bug.

    Instead of `dfs(E0, 3, None)` (which omits index 2 and shifts w=3 to index 2),
    this calls `dfs(extend_state(E0, 2, [0] * 4, t), 3, None)`.
    """
    t0 = time.monotonic()
    max_t = max(t)
    fc = make_fast_calc(t, m0, q)
    need(max_t < q and m0 not in (0, 1, q - 1), "not proper slope/prime")
    need(not any(fc(0, [[1]] * 4)), "K0 nonzero")
    M1, _ = get_M(fc, t, q, 1)
    need(solve_mod([[r[2], r[3]] for r in M1], [0] * len(M1), q) == ([0, 0], []), "centering fail")

    mats = {w: get_M(fc, t, q, w) for w in range(2, max_t + 1)}
    sols = {w: solve_mod(mats[w][0], [0] * len(mats[w][0]), q)[1] for w in range(2, max_t + 1)}
    lns = {w: left_null(mats[w][0], q) for w in range(2, max_t + 1)}
    nullities = [len(sols[w]) for w in range(2, max_t + 1)]
    need(nullities[0] == 2, "expected M2 nullity 2")

    def combo(w, coeffs):
        act = mats[w][1]
        bs = sols[w]
        v = [0] * 4
        for idx, col in enumerate(act):
            s = 0
            for c, b in zip(coeffs, bs):
                s = (s + c * b[idx]) % q
            v[col] = s
        return v

    def solve_step(E, w):
        M, _ = mats[w]
        rr = fc(w, E)
        return solve_mod(M, [(-x) % q for x in rr], q)

    E0 = [[1, 0] for _ in t]
    E0_zero_w2 = extend_state(E0, 2, [0] * 4, t)
    need(all(len(e) == 3 for e in E0_zero_w2), "zero-w2 state length mismatch")

    def r4_of(u, v):
        E2 = extend_state(E0, 2, combo(2, (u, v)), t)
        part3, _ = solve_step(E2, 3)
        v3 = [0] * 4
        for col, val in zip(mats[3][1], part3):
            v3[col] = val
        E3 = extend_state(E2, 3, v3, t)
        return fc(4, E3)

    valid_rays = []
    if not zero_only:
        r10 = r4_of(1, 0)
        r01 = r4_of(0, 1)
        r11 = r4_of(1, 1)
        quads = []
        for lv in lns[4]:
            A = sum(x * y for x, y in zip(lv, r10)) % q
            D = sum(x * y for x, y in zip(lv, r01)) % q
            E11 = sum(x * y for x, y in zip(lv, r11)) % q
            B = (E11 - A - D) % q
            if A or B or D:
                quads.append((A, B, D))

        proj_pts = [(u, 1) for u in range(q)] + [(1, 0)]
        valid_rays = [
            (u, v) for u, v in proj_pts
            if all((A * u * u + B * u * v + D * v * v) % q == 0 for A, B, D in quads)
        ]

    covers_list = []
    zero_w2_covers = 0

    def dfs(E, w, is_zero_w2):
        nonlocal zero_w2_covers
        if w > max_t:
            sets = check_split_and_cover(E, t, m0, q)
            if sets is not None:
                covers_list.append(sets)
                if is_zero_w2:
                    zero_w2_covers += 1
            return
        part, basis = solve_step(E, w)
        if part is None:
            return
        act = mats[w][1]
        if len(basis) == 0:
            v = [0] * 4
            for col, val in zip(act, part):
                v[col] = val
            dfs(extend_state(E, w, v, t), w + 1, is_zero_w2)
        elif len(basis) == 1:
            b = basis[0]

            def make_E(s):
                v = [0] * 4
                for col, p, bv in zip(act, part, b):
                    v[col] = (p + s * bv) % q
                return extend_state(E, w, v, t)

            if w + 1 <= max_t and lns[w + 1]:
                r0 = fc(w + 1, make_E(0))
                r1 = fc(w + 1, make_E(1))
                dr = [(a - b0) % q for a, b0 in zip(r1, r0)]
                eqs = [
                    (sum(x * y for x, y in zip(lv, dr)) % q, sum(x * y for x, y in zip(lv, r0)) % q)
                    for lv in lns[w + 1]
                ]
                st, val = solve_linear_1d(eqs, q)
                if st == "none":
                    return
                if st == "unique":
                    dfs(make_E(val), w + 1, is_zero_w2)
                    return
            for s in range(q):
                dfs(make_E(s), w + 1, is_zero_w2)
        else:
            raise ValueError("unexpected nullity >= 2 at higher weight")

    # Repaired zero-weight2 branch (explicitly appends 0 at index 2 for all 4 polynomials)
    dfs(E0_zero_w2, 3, True)

    for u, v in valid_rays:
        for l in range(1, q):
            E2 = extend_state(E0, 2, combo(2, ((l * u) % q, (l * v) % q)), t)
            dfs(E2, 3, False)

    covers_sorted = sorted(covers_list)
    uniq = {tuple(tuple(s) for s in c) for c in covers_sorted}
    need(len(uniq) == len(covers_sorted), f"duplicate covers found for {t} {q} {m0}")
    sha = hashlib.sha256(json.dumps(covers_sorted, separators=(",", ":")).encode()).hexdigest()
    dt_ms = int((time.monotonic() - t0) * 1000)
    return {
        "shape": list(t),
        "q": q,
        "m": m0,
        "nullities": nullities,
        "normalized_covers": len(covers_sorted),
        "zero_weight2_covers": zero_w2_covers,
        "cover_list_sha256": sha,
        "elapsed_ms": dt_ms,
    }


def load_extra_q13_m2_covers(small_geom_path):
    """Parse and independently validate the 6 disjoint covers for ((4, 11, 7, 6), 13, 2)."""
    covers = []
    for line in small_geom_path.read_text().splitlines():
        if not line.startswith("cover "):
            continue
        parts = line.split()
        q = int(parts[1])
        m = int(parts[2])
        t = tuple(int(parts[i]) for i in range(3, 7))
        if (t, q, m) != EXTRA_KEY:
            continue
        masks = [int(parts[i]) for i in range(7, 11)]
        sets = [[x for x in range(q) if (mask >> x) & 1] for mask in masks]
        need(tuple(len(s) for s in sets) == t, "extra q=13 m=2 size mismatch")
        need(all(sum(s) % q == 0 for s in sets), "extra q=13 m=2 centering mismatch")
        A, B, C, D = sets
        need(
            all(((x + y) % q in C or (x + m * y) % q in D) for x, y in product(A, B)),
            "extra q=13 m=2 cover check failed",
        )
        covers.append(tuple(tuple(s) for s in sets))
    need(len(covers) == 6 and len(set(covers)) == 6, f"expected 6 unique q=13 m=2 covers, got {len(covers)}")
    return covers


def linear_rank_and_nullity(rows, num_vars, q):
    """Exact Gaussian elimination over F_q for consistency, rank, nullity."""
    mat = []
    for row_dict, rhs in rows:
        r = [0] * (num_vars + 1)
        for j, v in row_dict.items():
            r[j] = v % q
        r[num_vars] = rhs % q
        mat.append(r)
    rank = 0
    for j in range(num_vars):
        piv = next((i for i in range(rank, len(mat)) if mat[i][j]), None)
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][j], -1, q)
        mat[rank] = [(x * inv) % q for x in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][j]:
                f = mat[i][j]
                mat[i] = [(mat[i][c] - f * mat[rank][c]) % q for c in range(num_vars + 1)]
        rank += 1
    consistent = not any(not any(r[:num_vars]) and r[num_vars] for r in mat)
    return consistent, rank, num_vars - rank


def verify_m_neg1_family_and_lifts():
    """Verify the explicit infinite family for the 4 generic m=-1 rank-drop shapes:
    A = B = {-5..5}, D = {-k..k}, C = {-(9-k)..(9-k)}, k = 1..4.
    Check algebraically over Z, modulo q in {19, 23, 29, 31}, and test mod q^2 lifting
    with fixed vs replaced projections for q = 19, k = 1..4.
    """
    sample_primes = [19, 23, 29, 31]
    family_results = []
    lift_results = []

    for k in (1, 2, 3, 4):
        t = (11, 11, 19 - 2 * k, 2 * k + 1)
        A = list(range(-5, 6))
        B = list(range(-5, 6))
        C = list(range(-(9 - k), 10 - k))
        D = list(range(-k, k + 1))
        need((len(A), len(B), len(C), len(D)) == t, "m=-1 shape size mismatch")
        need(all(sum(s) == 0 for s in (A, B, C, D)), "m=-1 integer centering mismatch")

        # 1. Exact algebraic check over Z for all 121 pairs
        setC = set(C)
        setD = set(D)
        z_covered = 0
        for x, y in product(A, B):
            need(abs(x + y) + abs(x - y) == 2 * max(abs(x), abs(y)) <= 10, "triangle identity fail")
            need((x + y in setC) or (x - y in setD), f"Z cover fail at k={k}, ({x},{y})")
            z_covered += 1
        need(z_covered == 121, "expected 121 Z pairs")

        # 2. Sample proper primes q in {19, 23, 29, 31}
        prime_checks = {}
        for q in sample_primes:
            need(q > max(t), f"prime {q} not proper for {t}")
            Aq = {x % q for x in A}
            Bq = {x % q for x in B}
            Cq = {x % q for x in C}
            Dq = {x % q for x in D}
            need((len(Aq), len(Bq), len(Cq), len(Dq)) == t, "mod q size mismatch")
            need(all(sum(s) % q == 0 for s in (Aq, Bq, Cq, Dq)), "mod q centering mismatch")
            need(
                all(((x + y) % q in Cq or (x - y) % q in Dq) for x, y in product(Aq, Bq)),
                f"mod q cover fail at k={k}, q={q}",
            )
            prime_checks[str(q)] = {"covered_pairs": 121, "centered": True, "sizes_preserved": True}

        family_results.append({
            "k": k,
            "shape": list(t),
            "integer_pairs_covered": z_covered,
            "sample_primes": prime_checks,
        })

        # 3. Mod q^2 lifting tests at q = 19, k = 1..4 (fixed vs replaced projections)
        q = 19
        q2 = q * q
        Aq_list = [x % q for x in A]
        Bq_list = [x % q for x in B]
        Cq_list = [x % q for x in C]
        Dq_list = [x % q for x in D]
        Aq_set, Bq_set, Cq_set, Dq_set = set(Aq_list), set(Bq_list), set(Cq_list), set(Dq_list)

        # (a) Fixed projections: direct integer-representative singleton lift mod q^2 (t = 0)
        A2 = {x % q2 for x in A}
        B2 = {x % q2 for x in B}
        C2 = {x % q2 for x in C}
        D2 = {x % q2 for x in D}
        need((len(A2), len(B2), len(C2), len(D2)) == t, "mod q^2 singleton size mismatch")
        need(all(sum(s) % q2 == 0 for s in (A2, B2, C2, D2)), "mod q^2 centering mismatch")
        uncov_fixed_t0 = sum(
            1 for x, y in product(A2, B2)
            if ((x + y) % q2 not in C2) and ((x - y) % q2 not in D2)
        )
        need(uncov_fixed_t0 == 0, f"fixed projection t=0 lift failed mod {q2}")

        # (b) Fixed projections: non-trivial shifted singleton lift (u=2, v=3 -> C+5q, D-q)
        u, v = 2, 3
        A2s = {(x + u * q) % q2 for x in A}
        B2s = {(x + v * q) % q2 for x in B}
        C2s = {(x + (u + v) * q) % q2 for x in C}
        D2s = {(x + (u - v) * q) % q2 for x in D}
        uncov_fixed_shifted = sum(
            1 for x, y in product(A2s, B2s)
            if ((x + y) % q2 not in C2s) and ((x - y) % q2 not in D2s)
        )
        need(uncov_fixed_shifted == 0, f"fixed projection shifted lift failed mod {q2}")

        # (c) Fixed projections: single-element perturbation in D lift (k -> k + q)
        D2p = {((x + q) % q2 if x == k else x % q2) for x in D}
        uncov_fixed_perturbed = sum(
            1 for x, y in product(A2, B2)
            if ((x + y) % q2 not in C2) and ((x - y) % q2 not in D2p)
        )

        # (d) Linearized Hensel strict system over F_q for fixed projections
        idx = {}
        for fam, s_list in enumerate((Aq_list, Bq_list, Cq_list, Dq_list)):
            for val in sorted(s_list):
                idx[(fam, val)] = len(idx)
        strict_rows = []
        strict_c_count = 0
        strict_d_count = 0
        both_count = 0
        for x, y in product(Aq_list, Bq_list):
            cc = (x + y) % q
            dd = (x - y) % q
            in_c = cc in Cq_set
            in_d = dd in Dq_set
            if in_c and in_d:
                both_count += 1
            elif in_c:
                strict_c_count += 1
                row = {idx[(0, x)]: 1, idx[(1, y)]: 1, idx[(2, cc)]: -1}
                strict_rows.append((row, 0))
            elif in_d:
                strict_d_count += 1
                row = {idx[(0, x)]: 1, idx[(1, y)]: -1, idx[(3, dd)]: -1}
                strict_rows.append((row, 0))
            else:
                raise ValueError("uncovered pair mod q")
        consistent, rank, nullity = linear_rank_and_nullity(strict_rows, len(idx), q)
        need(consistent, f"Hensel strict system unexpectedly inconsistent at k={k}, q={q}")

        # (e) Replaced projections:
        #   - Case 1: drop D element 0 and replace with k+1 (still centered? No, test D -> (D \ {k}) U {k+1} shifted)
        #   - Specifically: replace projection D_q with D_rep = (D_q \ {k % q}) U {(k+1) % q}
        #     (breaks covering mod q itself since pair x=5, y=5-(k) with x-y=k and x+y=10-k has x+y not in C!)
        D_rep_q = (Dq_set - {k % q}) | {(k + 1) % q}
        uncov_replaced_mod_q = sum(
            1 for x, y in product(Aq_set, Bq_set)
            if ((x + y) % q not in Cq_set) and ((x - y) % q not in D_rep_q)
        )
        #   - Case 2: replace D with a shifted AP mod q (D_shift = {x + 1 mod q : x in D})
        D_shift_q = {(x + 1) % q for x in D}
        uncov_replaced_shift_mod_q = sum(
            1 for x, y in product(Aq_set, Bq_set)
            if ((x + y) % q not in Cq_set) and ((x - y) % q not in D_shift_q)
        )
        #   - Case 3: replace projections via nonzero dilation alpha=2 mod q (still lifts mod q^2 via 2*x mod q^2!)
        alpha = 2
        A2_dil = {(alpha * x) % q2 for x in A}
        B2_dil = {(alpha * x) % q2 for x in B}
        C2_dil = {(alpha * x) % q2 for x in C}
        D2_dil = {(alpha * x) % q2 for x in D}
        uncov_dilated_mod_q2 = sum(
            1 for x, y in product(A2_dil, B2_dil)
            if ((x + y) % q2 not in C2_dil) and ((x - y) % q2 not in D2_dil)
        )
        need(uncov_dilated_mod_q2 == 0, "dilated projection lift failed mod q^2")

        lift_results.append({
            "k": k,
            "shape": list(t),
            "q": q,
            "q_squared": q2,
            "fixed_projection_t0_lifts_mod_q2": True,
            "fixed_projection_t0_uncovered": uncov_fixed_t0,
            "fixed_projection_shifted_lift_uncovered": uncov_fixed_shifted,
            "fixed_projection_single_lift_perturb_uncovered": uncov_fixed_perturbed,
            "hensel_strict_system": {
                "num_vars": len(idx),
                "strict_c_eqs": strict_c_count,
                "strict_d_eqs": strict_d_count,
                "doubly_covered_pairs": both_count,
                "consistent": consistent,
                "rank": rank,
                "nullity": nullity,
            },
            "replaced_projection_drop_k_add_k1_uncovered_mod_q": uncov_replaced_mod_q,
            "replaced_projection_shift_D_plus1_uncovered_mod_q": uncov_replaced_shift_mod_q,
            "replaced_projection_dilated_alpha2_lifts_mod_q2": True,
            "replaced_projection_dilated_alpha2_uncovered": uncov_dilated_mod_q2,
        })

    return family_results, lift_results


def main():
    t_start = time.monotonic()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))
    base = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")

    t01_path = base.joinpath("wave77", "source", "01_m2_8open_and_h3_residuals", "w77_t01_m2_8open_and_245.py")
    ledger_path = base.joinpath("wave76", "review", "rank", "m2-support-ledger.json")
    digests_path = base.joinpath("wave77", "review", "m2", "cover-counts-and-digests.json")
    small_geom_path = base.joinpath("wave67", "review", "derived-h3", "small_geometry.log")

    for p in (t01_path, ledger_path, digests_path, small_geom_path):
        need(p.is_file(), f"missing required file: {p}")

    # 1. Inspect exact zero-weight2 bug in wave77 source
    t01_sha = hashlib.sha256(t01_path.read_bytes()).hexdigest()
    need(t01_sha == EXPECTED_T01_SHA, f"unexpected T01 SHA: {t01_sha}")
    t01_src = t01_path.read_text()
    bug_call = "dfs(E0, 3, None)"
    need(t01_src.count(bug_call) == 1, "expected exactly 1 occurrence of buggy dfs(E0, 3, None)")
    need("E0 = [[1, 0] for _ in t]" in t01_src, "expected E0 = [[1, 0] for _ in t]")

    # 2. Load the 22 M2 keys and expected SHA-256 digests from wave77 review
    ledger = json.loads(ledger_path.read_text())
    target_statuses = {"LOCAL_COVER", "HOLD_HIGHER_NULLITY", "KNOWN_LOCAL_COVER_HIGHER_NULLITY"}
    keys22 = [e for e in ledger["keys"] if e["status"] in target_statuses]
    need(len(keys22) == 22, f"expected 22 M2 keys, got {len(keys22)}")

    digests_doc = json.loads(digests_path.read_text())
    expected_by_key = {
        (tuple(r["shape"]), r["q"], r["m"]): r
        for r in digests_doc["keys"]
    }
    need(len(expected_by_key) == 22, "expected 22 digest entries")
    need(EXTRA_KEY not in expected_by_key, "extra q=13 m=2 key must be disjoint from 22 M2 keys")

    # 3. Run repaired solver (full enumeration including repaired zero-weight2 branch) on all 22 keys
    key_results = []
    status_totals = Counter()
    zero_w2_total = 0
    digest_mismatches = 0
    for entry in keys22:
        t = tuple(entry["shape"])
        q = entry["q"]
        m = entry["m"]
        status = entry["status"]
        res = enumerate_key_repaired(t, q, m, zero_only=False)
        exp = expected_by_key[(t, q, m)]
        need(
            res["normalized_covers"] == exp["normalized_covers"],
            f"count mismatch for {(t, q, m)}: {res['normalized_covers']} != {exp['normalized_covers']}",
        )
        if res["cover_list_sha256"] != exp["cover_list_sha256"]:
            digest_mismatches += 1
        need(res["zero_weight2_covers"] == 0, f"nonzero zero-weight2 cover for {(t, q, m)}")
        zero_w2_total += res["zero_weight2_covers"]
        status_totals[status] += res["normalized_covers"]
        res["status"] = status
        res["digest_match"] = res["cover_list_sha256"] == exp["cover_list_sha256"]
        key_results.append(res)

    need(digest_mismatches == 0, f"{digest_mismatches} SHA-256 cover-list digest mismatches")
    need(status_totals["LOCAL_COVER"] == 245, f"expected 245 LOCAL_COVER, got {status_totals['LOCAL_COVER']}")
    need(
        status_totals["HOLD_HIGHER_NULLITY"] == 437,
        f"expected 437 HOLD_HIGHER_NULLITY, got {status_totals['HOLD_HIGHER_NULLITY']}",
    )
    need(
        status_totals["KNOWN_LOCAL_COVER_HIGHER_NULLITY"] == 546,
        f"expected 546 KNOWN_LOCAL_COVER_HIGHER_NULLITY, got {status_totals['KNOWN_LOCAL_COVER_HIGHER_NULLITY']}",
    )
    need(zero_w2_total == 0, f"expected 0 zero-weight2 covers, got {zero_w2_total}")

    # 4. Re-verify the 6 disjoint q=13, m=2 covers -> 1,234 total
    extra_covers = load_extra_q13_m2_covers(small_geom_path)
    total_22 = sum(status_totals.values())
    total_1234 = total_22 + len(extra_covers)
    need(total_22 == 1228, f"expected 1228, got {total_22}")
    need(total_1234 == 1234, f"expected 1234, got {total_1234}")

    # 5. Verify m=-1 infinite family (Z, q in {19,23,29,31}) and mod q^2 lifts (q=19, k=1..4)
    family_results, lift_results = verify_m_neg1_family_and_lifts()

    checks = {
        "zero_weight2_bug_confirmed": True,
        "zero_weight2_covers_zero_all_22": zero_w2_total == 0,
        "repaired_solver_all_22_digest_match": digest_mismatches == 0,
        "local10_covers_245": status_totals["LOCAL_COVER"] == 245,
        "open8_covers_437": status_totals["HOLD_HIGHER_NULLITY"] == 437,
        "known4_covers_546": status_totals["KNOWN_LOCAL_COVER_HIGHER_NULLITY"] == 546,
        "disjoint_q13_m2_covers_6": len(extra_covers) == 6,
        "deduplicated_total_1234": total_1234 == 1234,
        "m_neg1_family_z_121_all_4_shapes": all(r["integer_pairs_covered"] == 121 for r in family_results),
        "m_neg1_family_sample_primes_16_of_16": len(family_results) == 4 and all(len(r["sample_primes"]) == 4 for r in family_results),
        "m_neg1_mod_q2_fixed_t0_lifts_all_4": all(r["fixed_projection_t0_lifts_mod_q2"] for r in lift_results),
        "m_neg1_mod_q2_fixed_shifted_lifts_all_4": all(r["fixed_projection_shifted_lift_uncovered"] == 0 for r in lift_results),
        "m_neg1_mod_q2_dilated_alpha2_lifts_all_4": all(r["replaced_projection_dilated_alpha2_lifts_mod_q2"] for r in lift_results),
    }
    need(all(checks.values()), f"one or more checks failed: {checks}")

    out = {
        "track": "T03",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": checks,
        "head_expected": EXPECTED_HEAD,
        "t01_source_sha256": t01_sha,
        "bug_description": "w77_t01_m2_8open_and_245.py line 413 calls dfs(E0, 3, None) without appending weight-2 zeros; repaired call is dfs(extend_state(E0, 2, [0]*4, t), 3, None).",
        "m2_22_keys_count": len(key_results),
        "zero_weight2_covers_total": zero_w2_total,
        "cover_counts": {
            "open8_hold_higher_nullity": status_totals["HOLD_HIGHER_NULLITY"],
            "local10": status_totals["LOCAL_COVER"],
            "known4_higher_nullity": status_totals["KNOWN_LOCAL_COVER_HIGHER_NULLITY"],
            "m2_22_subtotal": total_22,
            "disjoint_q13_m2": len(extra_covers),
            "deduplicated_total": total_1234,
        },
        "m2_22_results": key_results,
        "m_neg1_infinite_family": family_results,
        "m_neg1_mod_q2_lift_tests": lift_results,
        "elapsed_ms": int((time.monotonic() - t_start) * 1000),
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
