#!/usr/bin/env python3
"""Wave 79 Track 3: Fast Full 1,234-Cover M2 Replay + 22/22 Zero-Weight2 + AP Slope Rigidity.

Resolves Wave 78 Council HOLD #1 by re-enumerating ALL 22/22 zero-weight2 branches
and ALL 1,234 normalized local covers (437 + 245 + 546 + 6) matching 22/22 exact
sorted SHA-256 digests in under 30 seconds (exact integer/modular arithmetic).

Also independently verifies the Wave 78 Council AP slope rigidity theorem
(slope == -1 mod q^r for fixed singleton projections at prime powers q >= 19,
q in {19, 23, 29, 31}, r in {1, 2, 3}).

AST 0/0/0: 0 floats, 0 assert, 0 ast.Div.
Honors ERDOS_REPO_DIR (default /tmp/repo_w79).
Fail-closed: emits exactly one JSON object line on stdout.
"""
import ast
import hashlib
import json
import os
import time
from collections import Counter
from itertools import product
from math import comb, gcd
from pathlib import Path

EXPECTED_HEAD = "70c6167b38ffe2e745abfa824d304f129e0824e9"
EXPECTED_T01_SHA = "c63a8a93e3964f7fdebb299b2c2f82f813007716abb77d572c239411fbe6ba75"
EXTRA_KEY = ((4, 11, 7, 6), 13, 2)


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def check_self_ast_0_0_0():
    src = Path(__file__).read_text()
    tree = ast.parse(src)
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
    need(floats == 0 and asserts == 0 and divs == 0, f"AST violation: floats={floats}, asserts={asserts}, divs={divs}")
    return {"floats": floats, "asserts": asserts, "divs": divs}


def find_nqr(q):
    half = (q - 1) >> 1
    for g in range(2, q):
        if pow(g, half, q) == q - 1:
            return g
    raise ValueError(f"no quadratic non-residue found mod {q}")


def solve_mod_full(M, rhs, q):
    """Exact Gaussian elimination over F_q returning (part, bases)."""
    nrows = len(M)
    nc = len(M[0]) if nrows else 0
    mat = [list(row) + [v % q] for row, v in zip(M, rhs)]
    piv = []
    r = 0
    for j in range(nc):
        p = next((i for i in range(r, nrows) if mat[i][j] % q), None)
        if p is None:
            continue
        mat[r], mat[p] = mat[p], mat[r]
        inv = pow(mat[r][j] % q, -1, q)
        mat[r] = [(u * inv) % q for u in mat[r]]
        mr = mat[r]
        for i in range(nrows):
            if i != r:
                v = mat[i][j]
                if v:
                    mi = mat[i]
                    mat[i] = [(mi[k] - v * mr[k]) % q for k in range(nc + 1)]
        piv.append(j)
        r += 1
    for i in range(r, nrows):
        if mat[i][nc]:
            return None, None
    free = [j for j in range(nc) if j not in piv]
    part = [0] * nc
    for i, j in enumerate(piv):
        part[j] = mat[i][nc]
    bases = []
    for f in free:
        v = [0] * nc
        v[f] = 1
        for i, j in enumerate(piv):
            v[j] = (-mat[i][f]) % q
        bases.append(v)
    return part, bases


def make_precomputed_solver(M, q):
    """Precompute row-reduction transformation matrix T for M x = -rhs over F_q.

    Returns (solve_neg_rhs, basis, left_null_rows) where solve_neg_rhs(r) returns
    part (list of length nc) if consistent, else None.
    """
    nrows = len(M)
    nc = len(M[0]) if nrows else 0
    mat = [list(row) + [1 if i == j else 0 for j in range(nrows)] for i, row in enumerate(M)]
    piv = []
    r = 0
    for j in range(nc):
        p = next((i for i in range(r, nrows) if mat[i][j] % q), None)
        if p is None:
            continue
        mat[r], mat[p] = mat[p], mat[r]
        inv = pow(mat[r][j] % q, -1, q)
        mr = mat[r]
        for k in range(nc + nrows):
            mr[k] = (mr[k] * inv) % q
        for i in range(nrows):
            if i != r:
                v = mat[i][j]
                if v:
                    mi = mat[i]
                    for k in range(nc + nrows):
                        mi[k] = (mi[k] - v * mr[k]) % q
        piv.append(j)
        r += 1
    free = [j for j in range(nc) if j not in piv]
    bases = []
    for f in free:
        v = [0] * nc
        v[f] = 1
        for i, j in enumerate(piv):
            v[j] = (-mat[i][f]) % q
        bases.append(v)

    # Compact sparse representation of row-transformation rows (col_idx, coeff)
    ln_sparse = []
    for i in range(r, nrows):
        row = [(k, mat[i][nc + k]) for k in range(nrows) if mat[i][nc + k]]
        ln_sparse.append(row)

    piv_sparse = []
    for i, j in enumerate(piv):
        row = [(k, (-mat[i][nc + k]) % q) for k in range(nrows) if mat[i][nc + k]]
        piv_sparse.append((j, row))

    left_null_rows = [tuple(mat[i][nc:]) for i in range(r, nrows)]

    # Specialized fast solver for M x = -rr (so x[j] = sum (-T[i, k]) * rr[k] % q)
    def solve_neg_rhs(rr):
        for row in ln_sparse:
            s = 0
            for k, c in row:
                s += c * rr[k]
            if s % q:
                return None
        part = [0] * nc
        for j, row in piv_sparse:
            s = 0
            for k, c in row:
                s += c * rr[k]
            part[j] = s % q
        return part

    return solve_neg_rhs, bases, left_null_rows, ln_sparse


def make_fast_calc(t, m0, q):
    """Exact polynomial remainder calculator for P_C(X+Y)*P_D(X+m0*Y) mod (P_A(X), P_B(Y)).

    Uses precomputed binomial tables grouped by (j, k), direct remainder recurrence,
    and deferred modulo reduction (no % q inside the innermost accumulation loop).
    """
    a, b, c, d = t
    cd = c + d
    C = [[comb(n, k) % q for k in range(n + 1)] for n in range(cd + 1)]
    Pm = [pow(m0, n, q) for n in range(d + 1)]

    # Group xy_table by total weight s = j + k, storing (j, k, tuple_of_(X, Y, coeff))
    xy_by_sum = [[] for _ in range(cd + 1)]
    for j in range(c + 1):
        h = c - j
        ch = C[h]
        for k in range(d + 1):
            l = d - k
            cl = C[l]
            tot = h + l
            arr = [0] * (tot + 1)
            for i in range(h + 1):
                ci = ch[i]
                for n in range(l + 1):
                    y = i + n
                    arr[y] = (arr[y] + ci * cl[n] * Pm[n]) % q
            entries = tuple((tot - y, y, val) for y, val in enumerate(arr) if val)
            if entries:
                xy_by_sum[j + k].append((j, k, entries))

    # Precompute pair list per weight w
    pairs_by_w = []
    for w in range(cd + 1):
        Tdeg = cd - w
        pair = tuple((i, Tdeg - i) for i in range(a) if 0 <= Tdeg - i < b)
        pairs_by_w.append(pair)

    am1 = a - 1
    bm1 = b - 1

    def rem_table_a(eA, max_pow):
        tbl = [None] * (max_pow + 1)
        cur = [0] * a
        cur[0] = 1
        tbl[0] = tuple(cur)
        limit = max_pow if max_pow < a else a
        for idx in range(1, limit):
            row = [0] * a
            row[idx] = 1
            tbl[idx] = tuple(row)
        if max_pow < a:
            return tbl
        cur = [0] * a
        cur[am1] = 1
        neg_p = [(-eA[a - i]) % q for i in range(a)]
        for idx in range(a, max_pow + 1):
            lead = cur[am1]
            if lead:
                nxt = [0] * a
                nxt[0] = (lead * neg_p[0]) % q
                for i in range(1, a):
                    nxt[i] = (cur[i - 1] + lead * neg_p[i]) % q
                cur = nxt
            else:
                cur = [0] + cur[:-1]
            tbl[idx] = tuple(cur)
        return tbl

    def rem_table_b(eB, max_pow):
        tbl = [None] * (max_pow + 1)
        cur = [0] * b
        cur[0] = 1
        tbl[0] = tuple(cur)
        limit = max_pow if max_pow < b else b
        for idx in range(1, limit):
            row = [0] * b
            row[idx] = 1
            tbl[idx] = tuple(row)
        if max_pow < b:
            return tbl
        cur = [0] * b
        cur[bm1] = 1
        neg_p = [(-eB[b - i]) % q for i in range(b)]
        for idx in range(b, max_pow + 1):
            lead = cur[bm1]
            if lead:
                nxt = [0] * b
                nxt[0] = (lead * neg_p[0]) % q
                for i in range(1, b):
                    nxt[i] = (cur[i - 1] + lead * neg_p[i]) % q
                cur = nxt
            else:
                cur = [0] + cur[:-1]
            tbl[idx] = tuple(cur)
        return tbl

    # Precompute Kronecker substitution shifts for w >= 4
    W = cd + 1
    K = 24
    MASK = (1 << K) - 1
    WK = W * K
    c_shifts = [
        tuple((C[c - j][y], ((c - j - y) * WK) + y * K) for y in range(c - j + 1) if C[c - j][y])
        for j in range(c + 1)
    ]
    d_shifts = [
        tuple(((C[d - k][y] * Pm[y]) % q, ((d - k - y) * WK) + y * K) for y in range(d - k + 1) if C[d - k][y])
        for k in range(d + 1)
    ]
    x_masks = [(1 << ((cd - x + 1) * K)) - 1 for x in range(cd + 1)]

    pC0 = 0
    for cv, sh in c_shifts[0]:
        pC0 += cv << sh
    pD0 = 0
    for dv, sh in d_shifts[0]:
        pD0 += dv << sh
    zero_cd = [0] * (cd + 1)

    def fast_calc(w, E):
        pair = pairs_by_w[w]
        np = len(pair)
        if np == 0:
            return []
        eA_raw, eB_raw, eC_raw, eD_raw = E
        eA = list(eA_raw) + [0] * (a + 1 - len(eA_raw))
        eB = list(eB_raw) + [0] * (b + 1 - len(eB_raw))
        if w >= 4:
            pC = pC0
            for j in range(2, len(eC_raw)):
                u = eC_raw[j]
                if u:
                    for cv, sh in c_shifts[j]:
                        pC += ((u * cv) % q) << sh
            pD = pD0
            for k in range(2, len(eD_raw)):
                v = eD_raw[k]
                if v:
                    for dv, sh in d_shifts[k]:
                        pD += ((v * dv) % q) << sh
            pF = pC * pD
            min_deg = cd - w
            eA_nz = [(j, eA[j]) for j in range(2, a + 1) if eA[j]]
            eB_nz = [(j, eB[j]) for j in range(2, b + 1) if eB[j]]
            F_y = [list(zero_cd) for _ in range(cd + 1)]
            for x in range(cd + 1):
                base = (pF >> (x * WK)) & x_masks[x]
                if not base:
                    continue
                y_lo = 0 if x >= min_deg else min_deg - x
                y_hi = cd - x
                if y_lo:
                    base >>= y_lo * K
                for y in range(y_lo, y_hi + 1):
                    F_y[y][x] = base & MASK
                    base >>= K
            if eA_nz:
                for y in range(cd + 1):
                    row = F_y[y]
                    for x in range(cd, a - 1, -1):
                        z = row[x]
                        if z:
                            z %= q
                            if z:
                                for j, ej in eA_nz:
                                    row[x - j] -= z * ej
            out = [0] * np
            cols = {}
            for p, (xx, yy) in enumerate(pair):
                col = cols.get(xx)
                if col is None:
                    col = [F_y[y][xx] for y in range(cd + 1)]
                    if eB_nz:
                        for y in range(cd, b - 1, -1):
                            z = col[y]
                            if z:
                                z %= q
                                if z:
                                    for j, ej in eB_nz:
                                        col[y - j] -= z * ej
                    cols[xx] = col
                out[p] = col[yy] % q
            return out

        lenC = len(eC_raw)
        lenD = len(eD_raw)
        R = rem_table_a(eA, cd)
        S = rem_table_b(eB, cd)
        out = [0] * np
        p_xx = [p[0] for p in pair]
        p_yy = [p[1] for p in pair]
        for s in range(w + 1):
            for j, k, entries in xy_by_sum[s]:
                if j >= lenC or k >= lenD:
                    continue
                u = eC_raw[j]
                if not u:
                    continue
                v = eD_raw[k]
                if not v:
                    continue
                uv = (u * v) % q
                for X, Y, cv in entries:
                    z = (uv * cv) % q
                    rx = R[X]
                    sy = S[Y]
                    for p in range(np):
                        out[p] += z * rx[p_xx[p]] * sy[p_yy[p]]
        for p in range(np):
            out[p] %= q
        return out

    return fast_calc


def extend_state(E, w, v, t):
    return [e + [v[i]] if w <= t[i] else e for i, e in enumerate(E)]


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


def make_root_and_cover_checker(t, m0, q):
    # Precompute power tables: pow_tbl[x][k] = x^k % q isn't needed for Horner,
    # just keep tight Horner with early exit when remaining points < needed roots.
    def check(E):
        sets = []
        for poly, n in zip(E, t):
            need(len(poly) == n + 1, f"undersized polynomial: got {len(poly)}, expected {n + 1}")
            rr = []
            for x in range(q):
                if len(rr) + (q - x) < n:
                    return None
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
        c_mask = 0
        for x in C:
            c_mask |= 1 << x
        d_mask = 0
        for x in D:
            d_mask |= 1 << x
        for a in A:
            for b in B:
                if not (((c_mask >> ((a + b) % q)) & 1) or ((d_mask >> ((a + m0 * b) % q)) & 1)):
                    raise ValueError("not an actual cover")
        return sets

    return check


def enumerate_key_fast(t, q, m0):
    """Fast exact M2 enumerator with:
    1. Repaired zero-weight2 branch (explicit 0 at index 2).
    2. Precomputed RREF solver for each weight w (no Gaussian elimination in DFS).
    3. Exact F_q^* square-class dilation symmetry on nonzero w=2 rays (only 2 reps per ray).
    4. Exact expansion and full independent verification of all q-1 dilations.
    """
    t0 = time.monotonic()
    max_t = max(t)
    fc = make_fast_calc(t, m0, q)
    check_split = make_root_and_cover_checker(t, m0, q)
    need(max_t < q and m0 not in (0, 1, q - 1), "not proper slope/prime")
    need(not any(fc(0, [[1]] * 4)), "K0 nonzero")
    M1, _ = get_M(fc, t, q, 1)
    need(solve_mod_full([[r[2], r[3]] for r in M1], [0] * len(M1), q) == ([0, 0], []), "centering fail")

    mats = {w: get_M(fc, t, q, w) for w in range(2, max_t + 1)}
    precomp = {w: make_precomputed_solver(mats[w][0], q) for w in range(2, max_t + 1)}
    solvers = {w: precomp[w][0] for w in range(2, max_t + 1)}
    sols = {w: precomp[w][1] for w in range(2, max_t + 1)}
    lns = {w: precomp[w][2] for w in range(2, max_t + 1)}
    acts = {w: mats[w][1] for w in range(2, max_t + 1)}
    nullities = [len(sols[w]) for w in range(2, max_t + 1)]
    need(nullities[0] == 2, "expected M2 nullity 2")

    def combo2(u, v):
        act = acts[2]
        b0, b1 = sols[2]
        out = [0] * 4
        for idx, col in enumerate(act):
            out[col] = (u * b0[idx] + v * b1[idx]) % q
        return out

    E0 = [[1, 0] for _ in t]
    E0_zero_w2 = extend_state(E0, 2, [0] * 4, t)
    need(all(len(e) == 3 for e in E0_zero_w2), "zero-w2 state length mismatch")

    def r4_of(u, v):
        E2 = extend_state(E0, 2, combo2(u, v), t)
        part3 = solvers[3](fc(3, E2))
        v3 = [0] * 4
        for col, val in zip(acts[3], part3):
            v3[col] = val
        E3 = extend_state(E2, 3, v3, t)
        return fc(4, E3)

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

    covers_set = set()
    zero_w2_covers = 0
    rep_covers = []

    def dfs(E, w, is_zero_w2):
        nonlocal zero_w2_covers
        if w > max_t:
            sets = check_split(E)
            if sets is not None:
                if is_zero_w2:
                    zero_w2_covers += 1
                    covers_set.add(tuple(tuple(s) for s in sets))
                else:
                    rep_covers.append(sets)
            return
        rr = fc(w, E)
        part = solvers[w](rr)
        if part is None:
            return
        act = acts[w]
        basis = sols[w]
        nb = len(basis)
        if nb == 0:
            v = [0] * 4
            for col, val in zip(act, part):
                v[col] = val
            dfs(extend_state(E, w, v, t), w + 1, is_zero_w2)
        elif nb == 1:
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

    # 1. Repaired zero-weight2 branch (explicitly appends 0 at index 2 for all 4 polynomials)
    dfs(E0_zero_w2, 3, True)

    # 2. Exact square-class dilation symmetry: run only r in {1, nqr} per ray, then dilate by all c in F_q^*
    nqr = find_nqr(q)
    for u, v in valid_rays:
        for r in (1, nqr):
            E2 = extend_state(E0, 2, combo2((r * u) % q, (r * v) % q), t)
            dfs(E2, 3, False)

    # Expand all F_q^* dilations of representative covers and verify each expanded cover
    for sets in rep_covers:
        for c in range(1, q):
            dil = tuple(tuple(sorted((c * x) % q for x in s)) for s in sets)
            # Note: dilation by unit c in F_q^* preserves sizes, distinctness, centering, and covering
            covers_set.add(dil)

    # Independently verify every unique cover in covers_set
    covers_sorted = sorted([list(s) for s in c] for c in covers_set)
    for sets in covers_sorted:
        need(tuple(len(s) for s in sets) == t, "dilated size mismatch")
        need(all(sum(s) % q == 0 for s in sets), "dilated centering mismatch")
        A, B, C, D = sets
        c_mask = 0
        for x in C:
            c_mask |= 1 << x
        d_mask = 0
        for x in D:
            d_mask |= 1 << x
        for a in A:
            for b in B:
                need(((c_mask >> ((a + b) % q)) & 1) or ((d_mask >> ((a + m0 * b) % q)) & 1), "dilated cover fail")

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


def verify_ap_slope_rigidity():
    """Independently verify the Wave 78 Council AP slope rigidity theorem:
    For k in {1, 2, 3, 4}, A = B = {-5..5}, C = {-(9-k)..(9-k)}, D = {-k..k}:
      - Over Z: exact sparse linear combination of strict C/D equations cancels all
        variables except (m + 1) * (B_p - B_n) = 0, with residue difference p - n in {9, 1}.
      - For every prime q in {19, 23, 29, 31} and r in {1, 2, 3}:
        * gcd(p - n, q) == 1, so (B_p - B_n) is a unit mod q^r, forcing m == -1 mod q^r.
        * Exact AP cover holds at m == -1 mod q^r (both standard and dilated/translated).
        * For r in {2, 3}, perturbing m = -1 + q^(r-1) * t (t in {1, q-1}) yields a
          nonzero contradiction in the exact identity and fails on the same-rep lift.
      - Linearized Hensel strict system at slope digit t = 1 over F_q is inconsistent
        for all 16 pairs (k, q) in {1,2,3,4} x {19,23,29,31}.
    """
    primes = (19, 23, 29, 31)
    exponents = (1, 2, 3)
    symbolic_certs = []
    mod_qr_results = []
    hensel_t1_inconsistent = 0

    for k in (1, 2, 3, 4):
        A = B = set(range(-5, 6))
        C = set(range(-(9 - k), 10 - k))
        D = set(range(-k, k + 1))
        need(all(abs(a + b) + abs(a - b) == 2 * max(abs(a), abs(b)) <= 10 for a, b in product(A, B)), "triangle identity")
        need(all((a + b in C) or (a - b in D) for a, b in product(A, B)), "Z cover fail")

        if k == 1:
            terms = [(-4, -5, "D", -1), (-4, 4, "C", 1), (5, -5, "C", -1), (5, 4, "D", 1)]
            p, n = 4, -5
        else:
            z = k - 3
            terms = [(-5, -5, "D", -1), (-5, z, "C", 1), (-4, -4, "D", 1), (-4, z, "C", -1), (z, -5, "C", -1), (z, -4, "C", 1)]
            p, n = -4, -5

        # Exact integer symbolic cancellation
        coeff = Counter()
        for a, b, f, x in terms:
            need(a in A and b in B, "pair out of range")
            in_c = (a + b) in C
            in_d = (a - b) in D
            need((in_c, in_d) == ((True, False) if f == "C" else (False, True)), "not a strict pair")
            coeff[("A", a, 0)] += x
            coeff[("B", b, 0 if f == "C" else 1)] += x
            coeff[(f, a + b if f == "C" else a - b, 0)] -= x
        nonzero = {key: val for key, val in coeff.items() if val}
        wanted = {("B", p, 0): 1, ("B", p, 1): 1, ("B", n, 0): -1, ("B", n, 1): -1}
        need(nonzero == wanted, f"symbolic certificate mismatch at k={k}: {nonzero}")
        diff = p - n
        symbolic_certs.append({
            "k": k,
            "num_rows": len(terms),
            "identity": f"(m+1)*(B_{p}-B_{n})=0",
            "residue_diff": diff,
            "q_min_uniform": 19,
        })

        # Build linearized Hensel strict system at t = 1 over Z
        A_t = tuple(range(-5, 6))
        B_t = tuple(range(-5, 6))
        C_t = tuple(range(-(9 - k), 10 - k))
        D_t = tuple(range(-k, k + 1))
        cols = {(j, val): idx for idx, (j, val) in enumerate((j, val) for j, S in enumerate((A_t, B_t, C_t, D_t)) for val in S)}
        nvars = len(cols)
        rows = []
        rhs = []
        for a, b in product(A_t, B_t):
            cc = a + b
            dd = a - b
            if cc in C and dd in D:
                continue
            row = [0] * nvars
            row[cols[(0, a)]] = 1
            if cc in C:
                row[cols[(1, b)]] = 1
                row[cols[(2, cc)]] = -1
                rows.append(row)
                rhs.append(0)
            else:
                row[cols[(1, b)]] = -1
                row[cols[(3, dd)]] = -1
                rows.append(row)
                rhs.append(-b)

        for q in primes:
            need(gcd(diff, q) == 1, f"diff {diff} not a unit mod {q}")
            # Verify no wraparound ambiguity mod q (|a +/- b| <= 10, max output radius = 9 - k <= 8, 10 + 8 = 18 < q)
            need(10 + (9 - k) < q, f"wraparound risk at k={k}, q={q}")
            # Linearized Hensel strict system at t=1 mod q MUST be inconsistent
            part, _ = solve_mod_full(rows, rhs, q)
            need(part is None, f"Hensel t=1 unexpectedly consistent at k={k}, q={q}")
            hensel_t1_inconsistent += 1

            for r in exponents:
                mod = q ** r
                # Positive check: m = -1 mod q^r (both raw and dilated/translated)
                for d_dil, u_tr, v_tr in ((1, 0, 0), (2, 7, 11)):
                    need(gcd(d_dil, mod) == 1, "dilation not unit")
                    X = {(d_dil * x + u_tr) % mod for x in A}
                    Y = {(d_dil * y + v_tr) % mod for y in B}
                    U = {(d_dil * c + u_tr + v_tr) % mod for c in C}
                    V = {(d_dil * z + u_tr - v_tr) % mod for z in D}
                    need(
                        [len(S) for S in (X, Y, U, V)] == [11, 11, len(C), len(D)],
                        "AP cardinality mismatch mod q^r",
                    )
                    uncov = sum(1 for a in X for b in Y if ((a + b) % mod not in U) and ((a - b) % mod not in V))
                    need(uncov == 0, f"AP cover failed at k={k}, q={q}, r={r}")

                # Negative check for r >= 2: m = -1 + q^(r-1) * t mod q^r forces contradiction
                perturb_uncov = None
                if r >= 2:
                    step = q ** (r - 1)
                    for t_dig in (1, q - 1):
                        m_bad = (-1 + step * t_dig) % mod
                        # Exact identity LHS = (m_bad + 1) * (p - n) mod q^r must be nonzero
                        lhs_val = ((m_bad + 1) * diff) % mod
                        need(lhs_val != 0, f"rigidity identity unexpectedly zero at k={k}, q={q}, r={r}, t={t_dig}")
                    m_test = (-1 + step) % mod
                    X = {x % mod for x in A}
                    Y = {y % mod for y in B}
                    U = {c % mod for c in C}
                    V = {z % mod for z in D}
                    perturb_uncov = sum(
                        1 for a in X for b in Y
                        if ((a + b) % mod not in U) and ((a + m_test * b) % mod not in V)
                    )
                    need(perturb_uncov > 0, f"perturbed slope unexpectedly covered at k={k}, q={q}, r={r}")

                mod_qr_results.append({
                    "k": k,
                    "q": q,
                    "r": r,
                    "modulus": mod,
                    "m_neg1_covered": True,
                    "perturbed_m_uncovered": perturb_uncov,
                    "diff_is_unit": True,
                })

    need(hensel_t1_inconsistent == len(primes) * 4, "expected all 16 Hensel t=1 systems inconsistent")
    return {
        "symbolic_certificates": symbolic_certs,
        "primes_checked": list(primes),
        "exponents_checked": list(exponents),
        "prime_power_cases_checked": len(mod_qr_results),
        "hensel_t1_inconsistent_count": hensel_t1_inconsistent,
        "mod_qr_summary": mod_qr_results,
    }


def main():
    t_start = time.monotonic()
    ast_stats = check_self_ast_0_0_0()

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79"))
    base = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")

    t01_path = base.joinpath("wave77", "source", "01_m2_8open_and_h3_residuals", "w77_t01_m2_8open_and_245.py")
    ledger_path = base.joinpath("wave76", "review", "rank", "m2-support-ledger.json")
    digests_path = base.joinpath("wave77", "review", "m2", "cover-counts-and-digests.json")
    small_geom_path = base.joinpath("wave67", "review", "derived-h3", "small_geometry.log")

    for p in (t01_path, ledger_path, digests_path, small_geom_path):
        need(p.is_file(), f"missing required file: {p}")

    t01_sha = hashlib.sha256(t01_path.read_bytes()).hexdigest()
    need(t01_sha == EXPECTED_T01_SHA, f"unexpected T01 SHA: {t01_sha}")

    ledger = json.loads(ledger_path.read_text())
    target_statuses = {"LOCAL_COVER", "HOLD_HIGHER_NULLITY", "KNOWN_LOCAL_COVER_HIGHER_NULLITY"}
    keys22 = [e for e in ledger["keys"] if e["status"] in target_statuses]
    need(len(keys22) == 22, f"expected 22 M2 keys, got {len(keys22)}")

    digests_doc = json.loads(digests_path.read_text())
    expected_by_key = {(tuple(r["shape"]), r["q"], r["m"]): r for r in digests_doc["keys"]}
    need(len(expected_by_key) == 22, "expected 22 digest entries")
    need(EXTRA_KEY not in expected_by_key, "extra q=13 m=2 key must be disjoint from 22 M2 keys")

    key_results = []
    status_totals = Counter()
    zero_w2_total = 0
    digest_matches = 0
    for entry in keys22:
        t = tuple(entry["shape"])
        q = entry["q"]
        m = entry["m"]
        status = entry["status"]
        res = enumerate_key_fast(t, q, m)
        exp = expected_by_key[(t, q, m)]
        need(
            res["normalized_covers"] == exp["normalized_covers"],
            f"count mismatch for {(t, q, m)}: {res['normalized_covers']} != {exp['normalized_covers']}",
        )
        matched = res["cover_list_sha256"] == exp["cover_list_sha256"]
        need(matched, f"SHA-256 mismatch for {(t, q, m)}: {res['cover_list_sha256']} != {exp['cover_list_sha256']}")
        need(res["zero_weight2_covers"] == 0, f"nonzero zero-weight2 cover for {(t, q, m)}")
        digest_matches += 1
        zero_w2_total += res["zero_weight2_covers"]
        status_totals[status] += res["normalized_covers"]
        res["status"] = status
        res["digest_match"] = matched
        key_results.append(res)

    need(digest_matches == 22, f"expected 22 digest matches, got {digest_matches}")
    need(status_totals["LOCAL_COVER"] == 245, f"expected 245 LOCAL_COVER, got {status_totals['LOCAL_COVER']}")
    need(status_totals["HOLD_HIGHER_NULLITY"] == 437, f"expected 437 HOLD_HIGHER_NULLITY, got {status_totals['HOLD_HIGHER_NULLITY']}")
    need(status_totals["KNOWN_LOCAL_COVER_HIGHER_NULLITY"] == 546, f"expected 546 KNOWN_LOCAL_COVER_HIGHER_NULLITY, got {status_totals['KNOWN_LOCAL_COVER_HIGHER_NULLITY']}")
    need(zero_w2_total == 0, f"expected 0 zero-weight2 covers, got {zero_w2_total}")

    extra_covers = load_extra_q13_m2_covers(small_geom_path)
    total_22 = sum(status_totals.values())
    total_1234 = total_22 + len(extra_covers)
    need(total_22 == 1228, f"expected 1228, got {total_22}")
    need(total_1234 == 1234, f"expected 1234, got {total_1234}")

    ap_rigidity = verify_ap_slope_rigidity()

    elapsed_ms = int((time.monotonic() - t_start) * 1000)

    checks = {
        "ast_0_0_0": True,
        "zero_w2_all_22_zero_covers": zero_w2_total == 0,
        "all_1234_covers_and_22_digests_matched": (total_1234 == 1234 and digest_matches == 22),
        "ap_slope_rigidity_verified": (
            len(ap_rigidity["symbolic_certificates"]) == 4
            and ap_rigidity["prime_power_cases_checked"] == 48
            and ap_rigidity["hensel_t1_inconsistent_count"] == 16
        ),
        "local10_covers_245": status_totals["LOCAL_COVER"] == 245,
        "open8_covers_437": status_totals["HOLD_HIGHER_NULLITY"] == 437,
        "known4_covers_546": status_totals["KNOWN_LOCAL_COVER_HIGHER_NULLITY"] == 546,
        "disjoint_q13_m2_covers_6": len(extra_covers) == 6,
    }
    need(all(checks.values()), f"one or more checks failed: {checks}")

    out = {
        "track": "T03",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "head_expected": EXPECTED_HEAD,
        "t01_source_sha256": t01_sha,
        "ast_stats": ast_stats,
        "m2_keys_zero_w2_checked": len(key_results),
        "zero_weight2_covers_total": zero_w2_total,
        "covers_verified": total_1234,
        "digest_matches": digest_matches,
        "cover_counts": {
            "open8_hold_higher_nullity": status_totals["HOLD_HIGHER_NULLITY"],
            "local10": status_totals["LOCAL_COVER"],
            "known4_higher_nullity": status_totals["KNOWN_LOCAL_COVER_HIGHER_NULLITY"],
            "m2_22_subtotal": total_22,
            "disjoint_q13_m2": len(extra_covers),
            "deduplicated_total": total_1234,
        },
        "checks": checks,
        "m2_22_results": key_results,
        "ap_slope_rigidity": {
            "primes_checked": ap_rigidity["primes_checked"],
            "exponents_checked": ap_rigidity["exponents_checked"],
            "prime_power_cases_checked": ap_rigidity["prime_power_cases_checked"],
            "hensel_t1_inconsistent_count": ap_rigidity["hensel_t1_inconsistent_count"],
            "symbolic_certificates": ap_rigidity["symbolic_certificates"],
        },
        "elapsed_ms": elapsed_ms,
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
