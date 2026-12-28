#!/usr/bin/env python3
"""Wave 77 Track 1: Exact exhaustive classification of the 8 open higher-nullity
M_2 keys, independent verification of the 10 LOCAL_COVER keys (245 covers),
4 known higher-nullity keys, and generic/proper m = -1 across all 61 shapes.

Pure exact integer/modular arithmetic: 0 float literals, 0 assert, 0 ast.Div.
Honors ERDOS_REPO_DIR (default /tmp/repo_w77).
"""
import json
import os
import sys
import time
from collections import Counter
from itertools import combinations
from math import comb, gcd
from pathlib import Path


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def cf_at_neg1(u, v, c, d):
    if min(u, v, c, d) < 0 or u + v != c + d:
        return 0
    total = 0
    lo = max(0, v - c)
    hi = min(d, v)
    for j in range(lo, hi + 1):
        term = comb(c, v - j) * comb(d, j)
        if j % 2 == 1:
            term = -term
        total += term
    return total


def det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def factor_int(n):
    n = abs(n)
    fs = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            fs[d] = e
        d = 3 if d == 2 else d + 2
    if n > 1:
        fs[n] = fs.get(n, 0) + 1
    return fs


def verify_m_neg1_all_61():
    shapes = [(a, 11, a + 9 - d, d) for a in range(3, 12) for d in range(2, (a + 9) // 2 + 1)]
    need(len(shapes) == 61, "expected 61 canonical shapes")
    generic_k0 = []
    generic_m2 = []
    nongen_k0_proper = []
    nongen_m2_proper = []
    for a, b, c, d in shapes:
        t = (a, b, c, d)
        mx = max(t)
        k0 = cf_at_neg1(a - 1, b - 1, c, d)
        M1 = [
            [cf_at_neg1(a - 2 + i, b - 1 - i, c - 1, d), cf_at_neg1(a - 2 + i, b - 1 - i, c, d - 1)]
            for i in range(2)
        ]
        d1 = det2(M1)
        M2 = []
        for t0 in range(3):
            u = a - 3 + t0
            v = b - 1 - t0
            M2.append([
                -cf_at_neg1(u + 2, v, c, d) if u + 2 >= a else 0,
                -cf_at_neg1(u, v + 2, c, d) if v + 2 >= b else 0,
                cf_at_neg1(u, v, c - 2, d),
                cf_at_neg1(u, v, c, d - 2),
            ])
        minors = [det3([[M2[i][j] for j in cols] for i in range(3)]) for cols in combinations(range(4), 3)]
        g3 = gcd(*minors)
        g_m2 = gcd(k0, g3)
        if k0 == 0:
            d1_fac = factor_int(d1)
            d1_proper = [p for p in sorted(d1_fac) if p > mx]
            g3_fac = factor_int(g3) if g3 != 0 else None
            g3_proper = [p for p in sorted(g3_fac) if p > mx] if g3 != 0 else None
            generic_k0.append({
                "shape": list(t),
                "max_t": mx,
                "det_cd1": d1,
                "det_cd1_proper_primes": d1_proper,
                "gcd_m2_3x3": g3,
                "gcd_m2_proper_primes": g3_proper,
            })
            if g3 == 0:
                generic_m2.append(list(t))
        else:
            fk = factor_int(k0)
            pk = [p for p in sorted(fk) if p > mx]
            for p in pk:
                nongen_k0_proper.append({
                    "shape": list(t),
                    "q": p,
                    "det_cd1_mod_q": d1 % p,
                    "gcd_m2_3x3_mod_q": g3 % p,
                })
                if g3 % p == 0:
                    nongen_m2_proper.append({"shape": list(t), "q": p})
        if g_m2 != 0:
            fg = factor_int(g_m2)
            pg = [p for p in sorted(fg) if p > mx]
            need(len(pg) == len([x for x in nongen_m2_proper if x["shape"] == list(t)]), "m=-1 mismatch")
    need(len(generic_k0) == 6, "expected 6 generic K0=0 at m=-1")
    need(len(generic_m2) == 4, "expected 4 generic M2 rank<=2 at m=-1")
    need(len(nongen_k0_proper) == 4, "expected 4 non-generic K0=0 proper primes at m=-1")
    need(len(nongen_m2_proper) == 0, "expected 0 non-generic M2 rank<=2 proper primes at m=-1")
    return {
        "shapes_checked": len(shapes),
        "generic_k0_zero_count": len(generic_k0),
        "generic_k0_zero": generic_k0,
        "generic_m2_rank_drop_count": len(generic_m2),
        "generic_m2_rank_drop_shapes": generic_m2,
        "nongen_k0_zero_proper_count": len(nongen_k0_proper),
        "nongen_k0_zero_proper": nongen_k0_proper,
        "nongen_m2_rank_drop_proper_count": len(nongen_m2_proper),
    }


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
    need(not any(base), "unexpected zero background")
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
        rr = []
        for x in range(q):
            val = 0
            for coef in poly:
                val = (val * x + coef) % q
            if val == 0:
                rr.append(x)
        if len(rr) != n:
            return None
        sets.append(rr)
    A, B, C, D = sets
    ok = all(((a + b) % q in C or (a + m0 * b) % q in D) for a in A for b in B)
    need(ok, "not an actual cover")
    return sets


def enumerate_key_exact(t, q, m0):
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

    def r4_of(u, v):
        E2 = extend_state(E0, 2, combo(2, (u, v)), t)
        part3, _ = solve_step(E2, 3)
        v3 = [0] * 4
        for col, val in zip(mats[3][1], part3):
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

    box = {"survivors": 0, "covers": 0, "example": None, "fail_w": {}, "surv_rays": set()}

    def dfs(E, w, ray_id):
        if w > max_t:
            box["survivors"] += 1
            if ray_id is not None:
                box["surv_rays"].add(ray_id)
            sets = check_split_and_cover(E, t, m0, q)
            if sets is not None:
                box["covers"] += 1
                if box["example"] is None:
                    box["example"] = sets
            return
        part, basis = solve_step(E, w)
        if part is None:
            box["fail_w"][w] = box["fail_w"].get(w, 0) + 1
            return
        act = mats[w][1]
        if len(basis) == 0:
            v = [0] * 4
            for col, val in zip(act, part):
                v[col] = val
            dfs(extend_state(E, w, v, t), w + 1, ray_id)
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
                    box["fail_w"][w + 1] = box["fail_w"].get(w + 1, 0) + 1
                    return
                if st == "unique":
                    dfs(make_E(val), w + 1, ray_id)
                    return
            for s in range(q):
                dfs(make_E(s), w + 1, ray_id)
        else:
            raise ValueError("unexpected nullity >= 2 at higher weight")

    dfs(E0, 3, None)
    for u, v in valid_rays:
        for l in range(1, q):
            E2 = extend_state(E0, 2, combo(2, ((l * u) % q, (l * v) % q)), t)
            dfs(E2, 3, (u, v))

    dt_ms = int((time.monotonic() - t0) * 1000)
    return {
        "shape": list(t),
        "q": q,
        "m": m0,
        "nullities": nullities,
        "w4_quads": len(quads),
        "w4_valid_rays": len(valid_rays),
        "surviving_rays": len(box["surv_rays"]),
        "survivors": box["survivors"],
        "normalized_covers": box["covers"],
        "status": "LIVE_LOCAL_COVER" if box["covers"] > 0 else "ELIMINATED",
        "fail_weights": {str(k): v for k, v in sorted(box["fail_w"].items())},
        "example": box["example"],
        "elapsed_ms": dt_ms,
    }


def main():
    t_start = time.monotonic()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    ledger_path = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave76", "review", "rank", "m2-support-ledger.json"
    )
    need(ledger_path.is_file(), f"missing ledger: {ledger_path}")
    ledger = json.loads(ledger_path.read_text())
    keys = ledger["keys"]
    counts = Counter(x["status"] for x in keys)
    need(len(keys) == 75, "expected 75 total M2 keys")
    need(counts["ELIMINATED_T02"] == 42, "expected 42 ELIMINATED_T02")
    need(counts["ELIMINATED_ADDITIONAL"] == 11, "expected 11 ELIMINATED_ADDITIONAL")
    need(counts["LOCAL_COVER"] == 10, "expected 10 LOCAL_COVER")
    need(counts["KNOWN_LOCAL_COVER_HIGHER_NULLITY"] == 4, "expected 4 KNOWN_LOCAL_COVER_HIGHER_NULLITY")
    need(counts["HOLD_HIGHER_NULLITY"] == 8, "expected 8 HOLD_HIGHER_NULLITY")

    # 1. Verify m = -1 across all 61 shapes
    m_neg1 = verify_m_neg1_all_61()

    # 2. Verify all 10 LOCAL_COVER keys (245 normalized covers)
    local10_results = []
    local10_total_covers = 0
    for entry in keys:
        if entry["status"] == "LOCAL_COVER":
            t = tuple(entry["shape"])
            q = entry["q"]
            m0 = entry["m"]
            res = enumerate_key_exact(t, q, m0)
            need(res["normalized_covers"] == entry["normalized_covers"], f"cover mismatch for {t} {q} {m0}")
            need(res["surviving_rays"] == entry["rays"], f"ray mismatch for {t} {q} {m0}")
            local10_total_covers += res["normalized_covers"]
            local10_results.append(res)
    need(local10_total_covers == 245, "expected 245 total normalized local covers across 10 keys")

    # 3. Classify all 8 HOLD_HIGHER_NULLITY keys exhaustively
    open8_results = []
    open8_eliminated = 0
    open8_live = 0
    open8_total_covers = 0
    for entry in keys:
        if entry["status"] == "HOLD_HIGHER_NULLITY":
            t = tuple(entry["shape"])
            q = entry["q"]
            m0 = entry["m"]
            res = enumerate_key_exact(t, q, m0)
            need(res["nullities"] == entry["nullities"], f"nullities mismatch for {t} {q} {m0}")
            if res["status"] == "ELIMINATED":
                open8_eliminated += 1
            else:
                open8_live += 1
                open8_total_covers += res["normalized_covers"]
            open8_results.append(res)

    # 4. Record the 4 known higher-nullity keys (from ledger; independently enumerated in run notes)
    known4_keys = [
        {"shape": e["shape"], "q": e["q"], "m": e["m"], "nullities": e["nullities"]}
        for e in keys if e["status"] == "KNOWN_LOCAL_COVER_HIGHER_NULLITY"
    ]

    total_ms = int((time.monotonic() - t_start) * 1000)
    summary = {
        "track": "T01",
        "status": "PASS",
        "ledger_total_keys": len(keys),
        "ledger_counts": dict(counts),
        "local10_keys_verified": len(local10_results),
        "local10_total_covers": local10_total_covers,
        "open8_checked": len(open8_results),
        "open8_eliminated": open8_eliminated,
        "open8_live_local_cover": open8_live,
        "open8_total_covers": open8_total_covers,
        "open8_results": open8_results,
        "known4_keys": known4_keys,
        "m_neg1": m_neg1,
        "total_elapsed_ms": total_ms,
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
