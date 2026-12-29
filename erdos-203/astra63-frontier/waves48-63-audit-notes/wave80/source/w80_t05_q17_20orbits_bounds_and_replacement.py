#!/usr/bin/env python3
"""Wave 80 Track 5 (T05):
Independent verification of Wave 79 q=17 224 covers, strict-C mod-289 obstructions,
exact deletion-relaxation extra-C lower bounds on all 20 dilation orbits,
and NEW Wave 80 comparison of fixed-projection lower bounds (|C|+|D|+extra_C_lb)
against unrestricted projection replacement witnesses (pure-C, pure-D, mixed C/D) mod 289.

Honors ERDOS_REPO_DIR (default /tmp/repo_w80). Fail-closed. AST 0/0/0.
Emits EXACTLY ONE JSON object line on stdout.
"""
import ast
from collections import Counter
from itertools import combinations, product
import json
import os
from pathlib import Path
import sys

Q = 17
N = Q * Q

SHAPES = (
    (9, 11, 15, 3, 12, 120, 10, {2: 1, 4: 3, 5: 2, 6: 4}),
    (10, 11, 15, 4, 4, 104, 10, {3: 2, 5: 3, 6: 4, 7: 1}),
)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def check_ast_0_0_0(filepath):
    source = Path(filepath).read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(filepath))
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


def centered_subsets(k):
    return [x for x in combinations(range(Q), k) if sum(x) % Q == 0]


def bitmask(seq):
    val = 0
    for x in seq:
        val |= 1 << x
    return val


def enumerate_q17_covers(a, b, d, m):
    a_all = centered_subsets(a)
    b_all = centered_subsets(b)
    d_masks = [(D, bitmask(D)) for D in centered_subsets(d)]
    C = tuple(sorted(set(range(Q)) - {1, Q - 1}))
    normalized = []
    for A in a_all:
        am = bitmask(A)
        by_y = []
        for y in range(Q):
            ds = set()
            for c in (1, Q - 1):
                if (am >> ((c - y) % Q)) & 1:
                    ds.add((c + (m - 1) * y) % Q)
            by_y.append(bitmask(ds))
        for B in b_all:
            req = 0
            ok = True
            for y in B:
                req |= by_y[y]
                if req.bit_count() > d:
                    ok = False
                    break
            if ok:
                for D, dm in d_masks:
                    if (req & dm) == req:
                        normalized.append((A, B, C, D))

    def dilate(s, k):
        return tuple(tuple(sorted((k * x) % Q for x in part)) for part in s)

    covers = {dilate(s, k) for s in normalized for k in range(1, 9)}
    require(len(covers) == 8 * len(normalized), "duplicate in normalized expansion")
    reps = sorted({min(dilate(s, k) for k in range(1, Q)) for s in covers})
    return sorted(covers), reps


def build_strict_c_rows(cover, m):
    A, B, C, D = cover
    c_set = set(C)
    d_set = set(D)
    idx = {}
    pos = 0
    for j, part in enumerate((A, B, C)):
        for x in part:
            idx[(j, x)] = pos
            pos += 1
    rows = []
    for x, y in product(A, B):
        if (x + m * y) % Q in d_set:
            continue
        c = (x + y) % Q
        require(c in c_set, "uncovered pair in F_17 cover")
        eq = {idx[(0, x)]: 1, idx[(1, y)]: 1, idx[(2, c)]: Q - 1}
        rhs = (-((x + y) // Q)) % Q
        rows.append((c, eq, rhs))
    return rows


def solve_with_conflict_support(rows, drop_mask):
    basis = {}
    for i, (c, eq, rhs) in enumerate(rows):
        if (drop_mask >> c) & 1:
            continue
        d = eq.copy()
        h = rhs
        u = {i: 1}
        while d:
            p = max(d)
            if p not in basis:
                inv = pow(d[p], -1, Q)
                basis[p] = (
                    {k: (v * inv) % Q for k, v in d.items()},
                    (h * inv) % Q,
                    {j: (v * inv) % Q for j, v in u.items()},
                )
                break
            b_eq, b_h, b_u = basis[p]
            z = d[p]
            h = (h - z * b_h) % Q
            for k, v in b_eq.items():
                nv = (d.get(k, 0) - z * v) % Q
                if nv:
                    d[k] = nv
                elif k in d:
                    del d[k]
            for j, v in b_u.items():
                nv = (u.get(j, 0) - z * v) % Q
                if nv:
                    u[j] = nv
                elif j in u:
                    del u[j]
        else:
            if h:
                co = Counter()
                chk_rhs = 0
                support = 0
                for j, v in u.items():
                    cj, eqj, rhsj = rows[j]
                    support |= 1 << cj
                    for k, z in eqj.items():
                        co[k] += v * z
                    chk_rhs += v * rhsj
                require(
                    (not any(v % Q for v in co.values())) and (chk_rhs % Q == h != 0),
                    "invalid modular contradiction certificate",
                )
                return False, support
    return True, 0


def exact_extra_c_min(cover, m):
    rows = build_strict_c_rows(cover, m)
    C = cover[2]
    conflicts = []
    for k in range(len(C) + 1):
        for drop in combinations(C, k):
            dm = bitmask(drop)
            if any((dm & f) == 0 for f in conflicts):
                continue
            ok, supp = solve_with_conflict_support(rows, dm)
            if ok:
                return k, list(drop), len(conflicts)
            require(supp != 0 and (dm & supp) == 0, "conflict support intersects drop")
            conflicts = [f for f in conflicts if (f & supp) != supp]
            conflicts.append(supp)
    raise ValueError("no deletion relaxation solution found")


def max_bipartite_matching(adj, left_nodes):
    match_r = {}
    match_l = {}

    def dfs(u, seen):
        for v in adj[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or dfs(match_r[v], seen):
                match_r[v] = u
                match_l[u] = v
                return True
        return False

    for u in left_nodes:
        for v in adj[u]:
            if v not in match_r:
                match_r[v] = u
                match_l[u] = v
                break
    for u in left_nodes:
        if u not in match_l:
            dfs(u, set())
    return match_l, match_r


def min_vertex_cover_bipartite(AA, BB, mt):
    adj = {}
    right_set = set()
    for x in AA:
        for y in BB:
            l = (x + y) % N
            r = (x + mt * y) % N
            right_set.add(r)
            s = adj.get(l)
            if s is None:
                adj[l] = {r}
            else:
                s.add(r)
    left_nodes = sorted(adj.keys())
    right_nodes = sorted(right_set)
    match_l, match_r = max_bipartite_matching(adj, left_nodes)
    zl = {u for u in left_nodes if u not in match_l}
    zr = set()
    stack = list(zl)
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in zr and match_l.get(u) != v:
                zr.add(v)
                if v in match_r and match_r[v] not in zl:
                    zl.add(match_r[v])
                    stack.append(match_r[v])
    c_prime = sorted(u for u in left_nodes if u not in zl)
    d_prime = sorted(v for v in right_nodes if v in zr)
    require(
        len(c_prime) + len(d_prime) == len(match_l),
        "Konig vertex cover size mismatch",
    )
    return c_prime, d_prime


def verify_mod289_cover_witness(A, B, m, mt, AA, BB, C_prime, D_prime):
    require(len(AA) == len(A) and len(BB) == len(B), "lift cardinality mismatch")
    require(all(0 <= x < N for x in AA) and all(0 <= y < N for y in BB), "lift out of range")
    require(len(set(AA)) == len(A) and len(set(BB)) == len(B), "duplicate lift elements")
    require({x % Q for x in AA} == set(A), "bad A projection")
    require({y % Q for y in BB} == set(B), "bad B projection")
    require(mt % Q == m, "bad slope lift mod 17")
    cs = set(C_prime)
    ds = set(D_prime)
    require(all(0 <= c < N for c in cs) and all(0 <= d < N for d in ds), "output out of range")
    for x in AA:
        for y in BB:
            if (x + y) % N not in cs and (x + mt * y) % N not in ds:
                raise ValueError("uncovered pair in mod 289 witness")


def search_unrestricted_witnesses(A, B, m):
    # 1. Pure-C circular-cut + unit-scaling family
    best_c = None
    top_c_lifts = []
    seen_c = set()
    for u in range(1, Q):
        inv = pow(u, -1, N)
        for ca in range(Q):
            AA = tuple(sorted(((((u * x - ca) % Q) + ca) * inv) % N for x in A))
            for cb in range(Q):
                BB = tuple(sorted(((((u * y - cb) % Q) + cb) * inv) % N for y in B))
                CC = sorted({(x + y) % N for x in AA for y in BB})
                sz = len(CC)
                if best_c is None or sz < best_c[0]:
                    best_c = (sz, AA, BB, CC)
                key = (AA, BB)
                if key not in seen_c and (best_c[0] >= sz - 2):
                    seen_c.add(key)
                    top_c_lifts.append((sz, AA, BB))
    # 2. Pure-D circular-cut + unit-scaling family aligned with x + mt*y
    best_d = None
    bm_res = [(m * y) % Q for y in B]
    inv_m = pow(m, -1, N)
    for u in range(1, Q):
        inv = pow(u, -1, N)
        for ca in range(Q):
            AA = tuple(sorted(((((u * x - ca) % Q) + ca) * inv) % N for x in A))
            for cb in range(Q):
                BBm = tuple(sorted(((((u * ym - cb) % Q) + cb) * inv) % N for ym in bm_res))
                DD = sorted({(x + ym) % N for x in AA for ym in BBm})
                sz = len(DD)
                if best_d is None or sz < best_d[0]:
                    BB = tuple(sorted((ym * inv_m) % N for ym in BBm))
                    best_d = (sz, m, AA, BB, DD)
    # 3. Mixed C/D via Konig min vertex cover across all t in 0..16 for top pure-C lifts
    top_c_lifts.sort(key=lambda z: z[0])
    cutoff = best_c[0] + 2
    filtered = [z for z in top_c_lifts if z[0] <= cutoff][:25]
    best_mix = (best_c[0], m, best_c[1], best_c[2], best_c[3], [])
    for _, AA, BB in filtered:
        for t in range(Q):
            mt = m + Q * t
            cp, dp = min_vertex_cover_bipartite(AA, BB, mt)
            sz = len(cp) + len(dp)
            if sz < best_mix[0]:
                best_mix = (sz, mt, AA, BB, cp, dp)
    return best_c, best_d, best_mix


def main():
    floats, asserts, divs = check_ast_0_0_0(__file__)
    ast_ok = (floats == 0 and asserts == 0 and divs == 0)
    require(ast_ok, "AST 0/0/0 violated: floats=%d asserts=%d divs=%d" % (floats, asserts, divs))

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    q17_dir = repo_dir.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave79",
        "review",
        "q17",
    )
    er_path = q17_dir.joinpath("exact_relaxation.json")
    iq_path = q17_dir.joinpath("independent_q17.json")
    require(er_path.is_file(), "missing exact_relaxation.json")
    require(iq_path.is_file(), "missing independent_q17.json")

    er_data = json.loads(er_path.read_text(encoding="utf-8"))
    iq_data = json.loads(iq_path.read_text(encoding="utf-8"))
    require(len(er_data) == 2 and len(iq_data) == 2, "expected 2 shapes in wave79 JSON")

    total_covers = 0
    total_orbits = 0
    strict_consistent = 0
    strict_drop_orbits = 0
    tie_orbits = 0
    above_lb_orbits = 0
    mixed_beats_pure_c = 0
    shape_summaries = []

    for s_idx, (a, b, c_len, d_len, m, exp_full, exp_orbits, exp_hist) in enumerate(SHAPES):
        covers, reps = enumerate_q17_covers(a, b, d_len, m)
        require(len(covers) == exp_full, "wrong cover count")
        require(len(reps) == exp_orbits, "wrong orbit count")

        # Verify all covers are strict-C mod-289 inconsistent
        for cov in covers:
            rows = build_strict_c_rows(cov, m)
            ok, _ = solve_with_conflict_support(rows, 0)
            if ok:
                strict_consistent += 1
        total_covers += len(covers)

        # Cross-check with exact_relaxation.json and independent_q17.json
        er_entry = er_data[s_idx]
        iq_entry = iq_data[s_idx]
        require(tuple(er_entry["shape"]) == (a, b, c_len, d_len), "shape mismatch in er")
        require(er_entry["m"] == m, "slope mismatch in er")
        require(len(er_entry["orbits"]) == exp_orbits, "orbit count mismatch in er")

        hist_counter = Counter()
        pure_c_hist = Counter()
        pure_d_hist = Counter()
        best_hist = Counter()
        s_drops = 0
        s_ties = 0
        s_above = 0
        orbit_details = []

        for o_idx, rep in enumerate(reps):
            # Recompute exact deletion-relaxation minimum from scratch
            ex_min, witness_drop, n_conflicts = exact_extra_c_min(rep, m)
            er_orb = er_entry["orbits"][o_idx]
            iq_orb = iq_entry["replacement_witnesses"][o_idx]
            require(tuple(tuple(v) for v in er_orb["cover"]) == rep, "orbit cover mismatch er")
            require(tuple(tuple(v) for v in iq_orb["cover"]) == rep, "orbit cover mismatch iq")
            require(ex_min == er_orb["exact_relaxation_minimum"], "extra_C_lb mismatch")

            # Verify witness_drop consistency directly with independent check
            rows = build_strict_c_rows(rep, m)
            w_ok, _ = solve_with_conflict_support(rows, bitmask(witness_drop))
            require(w_ok, "reported first_consistent drop not consistent")

            # Fixed-projection lower bound
            fixed_lb = c_len + d_len + ex_min
            hist_counter[ex_min] += 1

            # Verify Wave 79 pure-C witness
            w79 = iq_orb["pure_c_witness"]
            verify_mod289_cover_witness(
                rep[0], rep[1], m, m, w79["A"], w79["B"], w79["C"], w79["D"]
            )
            require(len(w79["C"]) == w79["size"] and len(w79["D"]) == 0, "bad w79 pure_c witness")

            # NEW Wave 80 unrestricted replacement search & verification
            best_c, best_d, best_mix = search_unrestricted_witnesses(rep[0], rep[1], m)
            verify_mod289_cover_witness(rep[0], rep[1], m, m, best_c[1], best_c[2], best_c[3], [])
            verify_mod289_cover_witness(
                rep[0], rep[1], m, best_d[1], best_d[2], best_d[3], [], best_d[4]
            )
            verify_mod289_cover_witness(
                rep[0], rep[1], m, best_mix[1], best_mix[2], best_mix[3], best_mix[4], best_mix[5]
            )
            require(best_c[0] <= w79["size"], "search missed w79 pure_c witness")

            pc_sz = best_c[0]
            pd_sz = best_d[0]
            mx_sz = best_mix[0]
            best_sz = min(pc_sz, pd_sz, mx_sz)
            if mx_sz < pc_sz and mx_sz < pd_sz:
                mixed_beats_pure_c += 1
                best_kind = "mixed_CD"
            elif pc_sz <= pd_sz:
                best_kind = "pure_C"
            else:
                best_kind = "pure_D"

            pure_c_hist[pc_sz] += 1
            pure_d_hist[pd_sz] += 1
            best_hist[best_sz] += 1

            diff = fixed_lb - best_sz
            if diff > 0:
                cls = "strict_drop_below_fixed_lb"
                s_drops += 1
                strict_drop_orbits += 1
            elif diff == 0:
                cls = "tie_fixed_lb"
                s_ties += 1
                tie_orbits += 1
            else:
                cls = "above_fixed_lb_upper_only"
                s_above += 1
                above_lb_orbits += 1

            orbit_details.append(
                {
                    "orbit": o_idx,
                    "extra_c_lb": ex_min,
                    "fixed_proj_lb": fixed_lb,
                    "pure_c_size": pc_sz,
                    "pure_d_size": pd_sz,
                    "mixed_cd_size": mx_sz,
                    "mixed_cd_t": (best_mix[1] - m) // Q,
                    "mixed_cd_c_len": len(best_mix[4]),
                    "mixed_cd_d_len": len(best_mix[5]),
                    "best_unrestricted": best_sz,
                    "best_kind": best_kind,
                    "lb_minus_best": diff,
                    "classification": cls,
                    "conflict_count": n_conflicts,
                }
            )
            total_orbits += 1

        require(dict(hist_counter) == exp_hist, "extra_C histogram mismatch")
        shape_summaries.append(
            {
                "shape": [a, b, c_len, d_len],
                "m": m,
                "base_cd_size": c_len + d_len,
                "covers": len(covers),
                "orbits": len(reps),
                "extra_c_lb_hist": {str(k): hist_counter[k] for k in sorted(hist_counter)},
                "pure_c_hist": {str(k): pure_c_hist[k] for k in sorted(pure_c_hist)},
                "pure_d_hist": {str(k): pure_d_hist[k] for k in sorted(pure_d_hist)},
                "best_unrestricted_hist": {str(k): best_hist[k] for k in sorted(best_hist)},
                "strict_drop_count": s_drops,
                "tie_count": s_ties,
                "above_lb_upper_only_count": s_above,
                "orbits_detail": orbit_details,
            }
        )

    require(strict_consistent == 0, "unexpected consistent strict-C system")
    require(total_orbits == 20 and total_covers == 224, "total counts mismatch")

    payload = {
        "track": "T05",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "q17_orbits_verified": total_orbits,
        "q17_covers_verified": total_covers,
        "mod289_strict_consistent": strict_consistent,
        "strict_drop_below_fixed_lb_orbits": strict_drop_orbits,
        "tie_fixed_lb_orbits": tie_orbits,
        "above_fixed_lb_upper_only_orbits": above_lb_orbits,
        "mixed_cd_strictly_beats_pure_orbits": mixed_beats_pure_c,
        "ast_counts": {"floats": floats, "asserts": asserts, "divs": divs},
        "checks": {
            "ast_0_0_0": ast_ok,
            "q17_224_covers_strict_c_inconsistent": strict_consistent == 0,
            "q17_20_orbits_extra_c_lb_verified": True,
            "q17_replacement_comparison_completed": True,
            "q17_wave79_pure_c_witnesses_verified": True,
            "q17_mod289_all_witnesses_directly_verified": True,
        },
        "shapes": shape_summaries,
    }
    sys.stdout.write(json.dumps(payload, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
