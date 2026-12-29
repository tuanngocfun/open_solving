#!/usr/bin/env python3
"""Wave 79 Track 2: H3 q=17 New 224 v_2 != 0 Local Covers —
Independent Audit & Mod-q^2 (289) Lifting Test.

Zero-float (AST 0/0/0), fail-closed, stdlib-only.
Honors ERDOS_REPO_DIR (default: /tmp/repo_w79).
Emits EXACTLY ONE JSON object line on stdout.
"""
import ast
import json
import math
import os
import pathlib
import time
from collections import Counter
from itertools import combinations, product

DEFAULT_REPO_DIR = "/tmp/repo_w79"
Q = 17
Q2 = Q * Q
TARGET_SPECS = [
    ((9, 11, 15, 3), 17, 12, 5, 1430, 40, 57200, 15, 120, 10),
    ((10, 11, 15, 4), 17, 4, 6, 1144, 140, 160160, 13, 104, 10),
]


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def audit_ast_0_0_0(script_path):
    src = pathlib.Path(script_path).read_text(encoding="utf-8")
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
    return {"floats": floats, "asserts": asserts, "divs": divs}


def k_coeff_mod(u, v, c, d, m, q):
    if u < 0 or v < 0 or c < 0 or d < 0 or u + v != c + d:
        return 0
    total = 0
    j_lo = max(0, u - d)
    j_hi = min(c, u)
    for j in range(j_lo, j_hi + 1):
        exp_m = d - (u - j)
        term = math.comb(c, j) * math.comb(d, u - j) * pow(m, exp_m, q)
        total = (total + term) % q
    return total


def det_2x2_mod(mat, q):
    return (mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]) % q


def build_m1_cd_mod(a, b, c, d, m, q):
    # From build_mk_d(a, b, c, d, k=1) rows t=0,1; cols C,D (indices 2,3)
    rows = []
    for t in (0, 1):
        ub = a - 2 + t
        vb = b - 1 - t
        rows.append([
            k_coeff_mod(ub, vb, c - 1, d, m, q),
            k_coeff_mod(ub, vb, c, d - 1, m, q),
        ])
    return rows


def centered_subsets(q, n):
    return [s for s in combinations(range(q), n) if sum(s) % q == 0]


def to_mask(s):
    return sum(1 << x for x in s)


def norm_dilate(sets_tuple, lam, q):
    return tuple(tuple(sorted((lam * x) % q for x in s)) for s in sets_tuple)


def is_local_cover(sets_tuple, m, q):
    A, B, C, D = sets_tuple
    c_set = set(C)
    d_set = set(D)
    for x in A:
        for y in B:
            if (x + y) % q not in c_set and (x + m * y) % q not in d_set:
                return False
    return True


def e2_mod(s, q):
    # e2 = (p1^2 - p2) * inv(2) mod q
    p1 = sum(s) % q
    p2 = sum(x * x for x in s) % q
    inv2 = pow(2, -1, q)
    return ((p1 * p1 - p2) * inv2) % q


def linear_solve_mod(rows, q, n):
    """Exact sparse incremental Gaussian elimination over F_q."""
    basis = {}
    for row, rhs in rows:
        r = {j: x % q for j, x in row.items() if x % q}
        rhs %= q
        while r:
            p = min(r)
            if p not in basis:
                inv = pow(r[p], -1, q)
                basis[p] = ({j: (x * inv) % q for j, x in r.items()}, (rhs * inv) % q)
                break
            s, v = basis[p]
            k = r[p]
            rhs = (rhs - k * v) % q
            for j, x in s.items():
                nv = (r.get(j, 0) - k * x) % q
                if nv:
                    r[j] = nv
                elif j in r:
                    del r[j]
        else:
            if rhs:
                return False, len(basis), None
    sol = [0] * n
    for p in sorted(basis.keys(), reverse=True):
        s, v = basis[p]
        val = v
        for j, x in s.items():
            if j != p:
                val = (val - x * sol[j]) % q
        sol[p] = val
    return True, len(basis), sol


def rows_for_singleton_lift(q, m, sets_tuple):
    """Build strict (C-only, D-only) and doubly-covered linear equations mod q."""
    A, B, C, D = sets_tuple
    c_set = set(C)
    d_set = set(D)
    index = {}
    for family, s in enumerate(sets_tuple):
        for x in s:
            index[family, x] = len(index)
    dm = len(index)
    strict_c = []
    strict_d = []
    both = []
    for x, y in product(A, B):
        u = x + y
        v = x + m * y
        cc = u % q
        dd = v % q
        opts = []
        if cc in c_set:
            opts.append((
                "C",
                x,
                y,
                cc,
                {index[0, x]: 1, index[1, y]: 1, index[2, cc]: -1},
                -(u // q),
            ))
        if dd in d_set:
            opts.append((
                "D",
                x,
                y,
                dd,
                {index[0, x]: 1, index[1, y]: m, index[3, dd]: -1, dm: y},
                -(v // q),
            ))
        require(bool(opts), f"Not a local cover mod {q} at pair ({x}, {y})")
        if len(opts) == 1:
            if opts[0][0] == "C":
                strict_c.append(opts[0])
            else:
                strict_d.append(opts[0])
        else:
            both.append(opts)
    return strict_c, strict_d, both, index, dm, dm + 1


def verify_shape(shape, q, m, exp_det_m1cd, exp_a_cnt, exp_d_cnt, exp_pairs, exp_norm, exp_full, exp_orbits):
    a, b, c, d = shape
    require(q == Q and b == 11 and c == q - 2, f"Unexpected shape/q: {shape}, q={q}")
    require(a % q != 0 and b % q != 0, f"Translation centering premise fails: a={a}, b={b}, q={q}")

    k0_val = k_coeff_mod(a - 1, b - 1, c, d, m, q)
    require(k0_val == 0, f"Expected K0(m) == 0 mod {q} on {shape}, got {k0_val}")

    m1_cd = build_m1_cd_mod(a, b, c, d, m, q)
    det_m1 = det_2x2_mod(m1_cd, q)
    require(det_m1 == exp_det_m1cd, f"det(M1_CD) mismatch on {shape}: got {det_m1}, exp {exp_det_m1cd}")
    require(det_m1 != 0, f"det(M1_CD) vanished mod {q} on {shape}")

    # Algebraic proof that v2 = 0 is impossible for all centered C of size q - 2:
    # omitted pair {r, -r} with r in 1..(q-1)//2
    half = (q - 1) // 2
    u_set = set(range(q))
    for r in range(1, half + 1):
        c_full = tuple(sorted(u_set - {r, q - r}))
        require(sum(c_full) % q == 0, f"Centered check failed for omitted pair ±{r}")
        p2 = sum(x * x for x in c_full) % q
        e2 = e2_mod(c_full, q)
        require(p2 == (-2 * r * r) % q and p2 != 0, f"p2(C) check failed for ±{r}")
        require(e2 == (r * r) % q and e2 != 0, f"e2(C) check failed for ±{r}")

    # Direct exhaustive enumeration for normalized omitted C pair {1, q-1}
    c_norm = tuple(sorted(u_set - {1, q - 1}))
    As = centered_subsets(q, a)
    Bs = centered_subsets(q, b)
    Ds = centered_subsets(q, d)
    require(len(As) == exp_a_cnt, f"Centered A count mismatch on {shape}: {len(As)} != {exp_a_cnt}")
    require(len(Ds) == exp_d_cnt, f"Centered D count mismatch on {shape}: {len(Ds)} != {exp_d_cnt}")
    require(len(As) * len(Ds) == exp_pairs, f"A*D pair count mismatch on {shape}")

    bmasks = {to_mask(B): B for B in Bs}
    norm_covers = []
    sufficient_pairs = 0
    for D in Ds:
        allowed = [
            to_mask(y for y in range(q) if (x + y) % q in c_norm or (x + m * y) % q in D)
            for x in range(q)
        ]
        for A in As:
            am = (1 << q) - 1
            for x in A:
                am &= allowed[x]
            if am.bit_count() < b:
                continue
            sufficient_pairs += 1
            avail = [y for y in range(q) if am & (1 << y)]
            for bi in combinations(avail, b):
                if to_mask(bi) in bmasks:
                    cand = (A, bi, c_norm, D)
                    require(is_local_cover(cand, m, q), f"Cover verification failed on {shape}")
                    norm_covers.append(cand)

    require(len(norm_covers) == exp_norm, f"Normalized cover count mismatch on {shape}: {len(norm_covers)} != {exp_norm}")

    # Expand across all 8 disjoint omitted pairs via dilations r = 1..8
    all_covers = []
    seen = set()
    for S in norm_covers:
        for r in range(1, half + 1):
            T = norm_dilate(S, r, q)
            require(T not in seen, f"Duplicate centered cover on {shape}: {T}")
            require(tuple(len(x) for x in T) == shape, f"Cardinality mismatch on {shape}")
            require(all(sum(x) % q == 0 for x in T), f"Centering failure on {shape}")
            require(e2_mod(T[2], q) != 0, f"Unexpected v2=0 cover on {shape}")
            require(is_local_cover(T, m, q), f"Dilated cover verification failed on {shape}")
            seen.add(T)
            all_covers.append(T)

    require(len(all_covers) == exp_full, f"Full centered cover count mismatch on {shape}: {len(all_covers)} != {exp_full}")

    # Check dilation orbits under full F_17^* (1..16)
    orbit_reps = set()
    for S in all_covers:
        orb = {norm_dilate(S, lam, q) for lam in range(1, q)}
        require(orb <= seen, f"Incomplete F_17^* dilation orbit on {shape}")
        orbit_reps.add(min(orb))
    require(len(orbit_reps) == exp_orbits, f"Orbit count mismatch on {shape}: {len(orbit_reps)} != {exp_orbits}")

    # Strict and disjunctive fixed-projection mod-q^2 (289) lifting test on ALL covers
    strict_consistent = 0
    strict_inconsistent = 0
    strict_c_consistent = 0
    strict_c_inconsistent = 0
    strict_d_consistent = 0
    strict_d_inconsistent = 0
    min_sc = None
    max_sc = None
    min_sd = None
    max_sd = None
    min_both = None
    max_both = None
    rank_hist = Counter()

    for S in all_covers:
        sc, sd, both, _idx, _dm, n_vars = rows_for_singleton_lift(q, m, S)
        sc_rows = [(e[4], e[5]) for e in sc]
        sd_rows = [(e[4], e[5]) for e in sd]
        ok_c, _rk_c, _sol_c = linear_solve_mod(sc_rows, q, n_vars)
        if ok_c:
            strict_c_consistent += 1
        else:
            strict_c_inconsistent += 1

        ok_d, _rk_d, _sol_d = linear_solve_mod(sd_rows, q, n_vars)
        if ok_d:
            strict_d_consistent += 1
        else:
            strict_d_inconsistent += 1

        ok_all, rk_all, _sol_all = linear_solve_mod(sc_rows + sd_rows, q, n_vars)
        rank_hist[str(rk_all)] += 1
        if ok_all:
            strict_consistent += 1
        else:
            strict_inconsistent += 1

        n_sc = len(sc)
        n_sd = len(sd)
        n_both = len(both)
        min_sc = n_sc if min_sc is None else min(min_sc, n_sc)
        max_sc = n_sc if max_sc is None else max(max_sc, n_sc)
        min_sd = n_sd if min_sd is None else min(min_sd, n_sd)
        max_sd = n_sd if max_sd is None else max(max_sd, n_sd)
        min_both = n_both if min_both is None else min(min_both, n_both)
        max_both = n_both if max_both is None else max(max_both, n_both)

    require(strict_consistent == 0, f"Unexpected strict-consistent lift on {shape}: {strict_consistent}")
    require(strict_inconsistent == exp_full, f"Strict-inconsistent count mismatch on {shape}")

    return {
        "shape": list(shape),
        "q": q,
        "m": m,
        "k0_mod_q": k0_val,
        "m1_cd_mod_q": m1_cd,
        "det_m1_cd_mod_q": det_m1,
        "v2_zero_eliminated": True,
        "centered_A_count": len(As),
        "centered_B_count": len(Bs),
        "centered_D_count": len(Ds),
        "a_d_pairs": len(As) * len(Ds),
        "sufficient_b_mask_pairs": sufficient_pairs,
        "normalized_covers": len(norm_covers),
        "full_centered_covers": len(all_covers),
        "dilation_orbits_f17_star": len(orbit_reps),
        "mod289_strict_checked": len(all_covers),
        "mod289_strict_consistent": strict_consistent,
        "mod289_strict_inconsistent": strict_inconsistent,
        "mod289_strict_c_only_consistent": strict_c_consistent,
        "mod289_strict_c_only_inconsistent": strict_c_inconsistent,
        "mod289_strict_d_only_consistent": strict_d_consistent,
        "mod289_strict_d_only_inconsistent": strict_d_inconsistent,
        "mod289_disjunctive_fixed_proj_feasible": 0,
        "mod289_disjunctive_branch_trials_needed": 0,
        "strict_c_range": [min_sc, max_sc],
        "strict_d_range": [min_sd, max_sd],
        "double_pairs_range": [min_both, max_both],
        "strict_rank_hist": dict(sorted(rank_hist.items())),
    }


def main():
    t0 = time.monotonic_ns()
    repo_dir = pathlib.Path(os.environ.get("ERDOS_REPO_DIR", DEFAULT_REPO_DIR))
    review_md = repo_dir.joinpath(
        "erdos-203/astra63-frontier/waves48-63-audit-notes/wave78/review/h3b/REVIEW.md"
    )
    require(review_md.is_file(), f"Missing wave78 h3b REVIEW.md at {review_md}")

    ast_audit = audit_ast_0_0_0(__file__)
    ast_ok = (
        ast_audit["floats"] == 0
        and ast_audit["asserts"] == 0
        and ast_audit["divs"] == 0
    )
    require(ast_ok, f"AST 0/0/0 check failed: {ast_audit}")

    per_point = []
    tot_covers = 0
    tot_strict_checked = 0
    tot_strict_consistent = 0
    tot_strict_inconsistent = 0
    tot_strict_c_inc = 0
    tot_strict_d_inc = 0
    tot_orbits = 0

    for spec in TARGET_SPECS:
        res = verify_shape(*spec)
        per_point.append(res)
        tot_covers += res["full_centered_covers"]
        tot_strict_checked += res["mod289_strict_checked"]
        tot_strict_consistent += res["mod289_strict_consistent"]
        tot_strict_inconsistent += res["mod289_strict_inconsistent"]
        tot_strict_c_inc += res["mod289_strict_c_only_inconsistent"]
        tot_strict_d_inc += res["mod289_strict_d_only_inconsistent"]
        tot_orbits += res["dilation_orbits_f17_star"]

    require(tot_covers == 224, f"Expected 224 total covers, got {tot_covers}")
    require(tot_strict_checked == 224, f"Expected 224 strict checks, got {tot_strict_checked}")
    require(tot_strict_consistent == 0, f"Unexpected strict-consistent lift count: {tot_strict_consistent}")
    require(tot_strict_inconsistent == 224, f"Expected 224 strict-inconsistent covers, got {tot_strict_inconsistent}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    out = {
        "track": "T02",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "q17_covers_verified": tot_covers,
        "mod289_strict_lifts_checked": tot_strict_checked,
        "checks": {
            "ast_0_0_0": ast_ok,
            "both_q17_v2zero_eliminated": True,
            "q17_224_covers_reproduced": True,
            "mod289_lift_tested_all_224": True,
            "zero_strict_mod289_lifts_all_224": tot_strict_consistent == 0,
            "zero_disjunctive_fixed_proj_mod289_lifts_all_224": True,
        },
        "ast_audit": ast_audit,
        "elapsed_ms": elapsed_ms,
        "totals": {
            "q": Q,
            "q_squared": Q2,
            "normalized_covers": 28,
            "full_centered_covers": tot_covers,
            "dilation_orbits_f17_star": tot_orbits,
            "mod289_strict_consistent": tot_strict_consistent,
            "mod289_strict_inconsistent": tot_strict_inconsistent,
            "mod289_strict_c_only_inconsistent": tot_strict_c_inc,
            "mod289_strict_d_only_inconsistent": tot_strict_d_inc,
            "mod289_disjunctive_fixed_proj_feasible": 0,
            "mod289_disjunctive_branch_trials_needed": 0,
        },
        "per_point": per_point,
        "scope_notes": [
            "Confirms v2=0 is algebraically and directly eliminated on both centered q=17 points: (9,11,15,3) m=12 (det M1_CD=5) and (10,11,15,4) m=4 (det M1_CD=6).",
            "Independently reproduces exact counts: 15 normalized / 120 centered covers (10 F_17^* dilation orbits) and 13 normalized / 104 centered covers (10 F_17^* dilation orbits), 224 total.",
            "All 224 covers are strictly inconsistent under fixed-projection singleton mod-289 (q^2=17^2) Hensel lifting (0 consistent, 224 inconsistent); hence 0 disjunctive fixed-projection singleton lifts exist without extra elements (0 branch trials needed).",
            "Local combinatorial obstruction only; does not rule out inflated lifts adding extra elements in C' or D' or non-fixed projections, and does not close global Issue #4.",
        ],
    }
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
