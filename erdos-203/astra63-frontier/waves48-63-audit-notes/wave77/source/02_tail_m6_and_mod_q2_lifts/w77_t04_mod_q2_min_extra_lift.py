#!/usr/bin/env python3
"""Wave 77 Track 4: Mod-q^2 Minimum Extra Lift Theorem Beyond q=13.

Fail-closed, AST 0/0/0 (0 float literals, 0 assert, 0 ast.Div).
Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w77).
"""

import ast
import itertools
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

BASE_REL = "erdos-203/astra63-frontier/waves48-63-audit-notes"
SMALL_GEOM_REL = BASE_REL + "/wave67/review/derived-h3/small_geometry.log"
SPLIT_SURV_REL = BASE_REL + "/wave76/review/rank/m2-split-survivors.log"

Q13_WITNESS_M = 2
Q13_WITNESS = (
    (2, 24, 92, 103),
    (10, 21, 43, 66, 77, 100, 122, 133, 145, 156, 167),
    (0, 11, 12, 45, 67, 79, 90, 102, 124, 157, 158),
    (9, 20, 44, 99, 123, 134),
)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def verify_base_cover(q, m, S):
    A, B, C, D = S
    Cs = set(C)
    Ds = set(D)
    for x in A:
        for y in B:
            if ((x + y) % q) not in Cs and ((x + m * y) % q) not in Ds:
                return False
    return True


def verify_lifted_cover(q, m_base, base_S, mp, lifted_S):
    Q = q * q
    require(mp % q == m_base % q, "lifted slope mismatch mod q")
    for j in range(4):
        proj = tuple(sorted({v % q for v in lifted_S[j]}))
        require(proj == base_S[j], "lifted projection mismatch at set " + str(j))
    Ap, Bp, Cp, Dp = lifted_S
    Cs = set(Cp)
    Ds = set(Dp)
    covered = 0
    total = len(Ap) * len(Bp)
    for x in Ap:
        for y in Bp:
            if ((x + y) % Q) in Cs or ((x + mp * y) % Q) in Ds:
                covered += 1
    require(covered == total, "lifted cover missed pairs")
    return covered, total


def dilation_orbit(q, S):
    return {
        tuple(tuple(sorted((u * x) % q for x in part)) for part in S)
        for u in range(1, q)
    }


def parse_small_geometry(path):
    by_family = {}
    for ln in path.read_text().splitlines():
        if not ln.startswith("cover "):
            continue
        vals = [int(tok) for tok in ln.split()[1:]]
        require(len(vals) == 10, "unexpected cover line length")
        q = vals[0]
        key = tuple(vals[:6])
        cov = tuple(
            tuple(i for i in range(q) if (mask & (1 << i)) != 0)
            for mask in vals[6:]
        )
        require(tuple(len(p) for p in cov) == key[2:], "cardinality mismatch")
        require(verify_base_cover(q, key[1], cov), "invalid base cover")
        by_family.setdefault(key, []).append(cov)
    total = sum(len(v) for v in by_family.values())
    require(total == 552, "expected 552 covers in small_geometry.log")
    return by_family


def parse_split_survivors(path):
    entries = []
    for ln in path.read_text().splitlines():
        if "distinct_split_covers" not in ln:
            continue
        parts = ln.split("example ")
        require(len(parts) == 2, "unexpected split survivor format")
        head = parts[0].strip()
        ex_list = json.loads(parts[1])
        require(len(ex_list) == 1, "expected 1 example per line")
        S = tuple(tuple(sorted(x)) for x in ex_list[0])
        shape_str, rest = head.split(") ", 1)
        shape = tuple(int(tok.strip()) for tok in shape_str[1:].split(","))
        toks = rest.split()
        q = int(toks[0])
        m = int(toks[1])
        dc_idx = toks.index("distinct_split_covers")
        distinct_count = int(toks[dc_idx + 1])
        require(tuple(len(p) for p in S) == shape, "split survivor shape mismatch")
        require(verify_base_cover(q, m, S), "invalid split survivor base cover")
        entries.append((q, m, shape, distinct_count, S))
    require(len(entries) == 10, "expected 10 split survivor keys")
    require(sum(e[3] for e in entries) == 245, "expected 245 distinct split covers")
    return entries


def extend_basis(basis, row, rhs, q):
    r = {}
    for i, v in row.items():
        vm = v % q
        if vm != 0:
            r[i] = vm
    rh = rhs % q
    while r:
        k = min(r)
        if k not in basis:
            inv = pow(r[k], -1, q)
            nb = dict(basis)
            nb[k] = (
                {i: (v * inv) % q for i, v in r.items()},
                (rh * inv) % q,
            )
            return nb
        old_r, old_rh = basis[k]
        s = r[k]
        rh = (rh - s * old_rh) % q
        for i, v in old_r.items():
            nv = (r.get(i, 0) - s * v) % q
            if nv != 0:
                r[i] = nv
            elif i in r:
                del r[i]
    return basis if rh == 0 else None


def solve_basis(basis, nvars, q):
    sol = [0] * nvars
    for j in sorted(basis, reverse=True):
        rr, rh = basis[j]
        acc = 0
        for i, v in rr.items():
            if i != j:
                acc += v * sol[i]
        sol[j] = (rh - acc) % q
    return sol


def check_lift_for_dups(q, m, S, dups):
    A, B, C, D = S
    idx = {}
    pos = 0
    for j in range(4):
        for v in S[j]:
            idx[(j, v)] = pos
            pos += 1
    dm = pos
    extras = {}
    for i, d in enumerate(dups):
        extras.setdefault(d, []).append(dm + 1 + i)
    fixed = []
    choices = []
    for x in A:
        for y in B:
            opts = []
            for j, n, rcoeff in ((2, x + y, 1), (3, x + m * y, m)):
                z = n % q
                if z not in S[j]:
                    continue
                base = {idx[(0, x)]: 1, idx[(1, y)]: rcoeff, idx[(j, z)]: -1}
                if j == 3:
                    base[dm] = y
                rhs = -(n // q)
                opts.append((base, rhs))
                for ex_col in extras.get((j, z), ()):
                    ex_row = dict(base)
                    del ex_row[idx[(j, z)]]
                    ex_row[ex_col] = -1
                    opts.append((ex_row, rhs))
            require(len(opts) > 0, "empty disjunction in base cover")
            if len(opts) == 1:
                fixed.append(opts[0])
            else:
                choices.append(opts)
    state = {}
    for rr, rhs in fixed:
        state = extend_basis(state, rr, rhs, q)
        if state is None:
            return None, 0
    nodes = 0

    def dfs(k, b):
        nonlocal nodes
        if k == len(choices):
            return b
        for rr, rhs in choices[k]:
            nodes += 1
            t = extend_basis(b, rr, rhs, q)
            if t is not None:
                sol = dfs(k + 1, t)
                if sol is not None:
                    return sol
        return None

    sol = dfs(0, state)
    if sol is None:
        return None, nodes
    z = solve_basis(sol, dm + 1 + len(dups), q)
    lifted = [{v + q * z[idx[(j, v)]] for v in S[j]} for j in range(4)]
    for d, cols in extras.items():
        for ex_col in cols:
            lifted[d[0]].add(d[1] + q * z[ex_col])
    mp = m + q * z[dm]
    lifted_t = tuple(tuple(sorted(s)) for s in lifted)
    verify_lifted_cover(q, m, S, mp, lifted_t)
    return (mp, lifted_t), nodes


def solve_strict_with_provenance(rows, q):
    basis = {}
    for ridx, (row, rhs, _slot) in enumerate(rows):
        r = {}
        for i, v in row.items():
            vm = v % q
            if vm != 0:
                r[i] = vm
        rh = rhs % q
        comb = {ridx: 1}
        while r:
            k = min(r)
            if k not in basis:
                inv = pow(r[k], -1, q)
                basis[k] = (
                    {i: (v * inv) % q for i, v in r.items()},
                    (rh * inv) % q,
                    {i: (v * inv) % q for i, v in comb.items()},
                )
                break
            old_r, old_rh, old_comb = basis[k]
            s = r[k]
            rh = (rh - s * old_rh) % q
            for i, v in old_r.items():
                nv = (r.get(i, 0) - s * v) % q
                if nv != 0:
                    r[i] = nv
                elif i in r:
                    del r[i]
            for i, v in old_comb.items():
                nv = (comb.get(i, 0) - s * v) % q
                if nv != 0:
                    comb[i] = nv
                elif i in comb:
                    del comb[i]
        else:
            if rh != 0:
                return False, tuple(sorted(comb.keys()))
    return True, None


def get_strict_rows(q, m, S):
    A, B, C, D = S
    Cs = set(C)
    Ds = set(D)
    idx = {}
    pos = 0
    for j in range(4):
        for v in S[j]:
            idx[(j, v)] = pos
            pos += 1
    dm = pos
    rows = []
    for x in A:
        for y in B:
            c_hit = ((x + y) % q) in Cs
            d_hit = ((x + m * y) % q) in Ds
            if c_hit and not d_hit:
                n = x + y
                rows.append((
                    {idx[(0, x)]: 1, idx[(1, y)]: 1, idx[(2, n % q)]: -1},
                    -(n // q),
                    (2, n % q),
                ))
            elif d_hit and not c_hit:
                n = x + m * y
                rows.append((
                    {idx[(0, x)]: 1, idx[(1, y)]: m, idx[(3, n % q)]: -1, dm: y},
                    -(n // q),
                    (3, n % q),
                ))
    return rows


def min_strict_relax_bound(q, m, S, max_k):
    """Exact minimum number of distinct C/D slots to drop to make strict rows consistent.

    Returns (lb, witness_or_None) where lb <= max_k means exact minimum for strict
    subsystem relaxation, and lb == max_k + 1 means no subset of size <= max_k suffices
    (so any fixed-projection mod-q^2 lift requires at least max_k + 1 extra elements).
    """
    rows = get_strict_rows(q, m, S)
    ok, _conf = solve_strict_with_provenance(rows, q)
    if ok:
        return 0, ()
    for k in range(1, max_k + 1):
        found = []

        def dfs(rem, forbidden):
            if found:
                return
            sub = [r for r in rows if r[2] not in forbidden]
            ok_sub, conf_sub = solve_strict_with_provenance(sub, q)
            if ok_sub:
                found.append(tuple(sorted(forbidden)))
                return
            if rem == 0:
                return
            slots = sorted({sub[i][2] for i in conf_sub})
            for sl in slots:
                dfs(rem - 1, forbidden | {sl})
                if found:
                    return

        dfs(k, frozenset())
        if found:
            return k, found[0]
    return max_k + 1, None


def verify_ast_clean(script_path):
    tree = ast.parse(script_path.read_text(), filename=str(script_path))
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
    require(floats == 0 and asserts == 0 and divs == 0, "AST check failed")
    return {"float_literals": floats, "asserts": asserts, "ast_div": divs}


def main():
    t_start_ns = time.monotonic_ns()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    sg_path = repo_dir.joinpath(SMALL_GEOM_REL)
    ss_path = repo_dir.joinpath(SPLIT_SURV_REL)
    require(sg_path.is_file(), "missing small_geometry.log")
    require(ss_path.is_file(), "missing m2-split-survivors.log")

    ast_stats = verify_ast_clean(Path(__file__))
    by_family = parse_small_geometry(sg_path)

    # 1. Re-verify exact q=13, m=2 theorem: exhaust all 560 multisets (r=0..3)
    t1_ns = time.monotonic_ns()
    q13_key = (13, 2, 4, 11, 7, 6)
    q13_covers = by_family[q13_key]
    require(len(q13_covers) == 6, "expected 6 q=13,m=2 covers")
    q13_rep = min(q13_covers)
    q13_orbit = dilation_orbit(13, q13_rep)
    require(q13_orbit == set(q13_covers), "q=13,m=2 covers must form 1 dilation orbit")

    q13_slots = [(j, w) for j in (2, 3) for w in q13_rep[j]]
    require(len(q13_slots) == 13, "expected 13 C/D slots for q=13,m=2")
    q13_counts = {}
    q13_nodes = {}
    total_q13_multisets = 0
    for r in range(4):
        cnt = 0
        nds = 0
        for dups in itertools.combinations_with_replacement(q13_slots, r):
            res, nd = check_lift_for_dups(13, 2, q13_rep, dups)
            require(res is None, "unexpected q=13,m=2 lift with fewer than 4 extras")
            cnt += 1
            nds += nd
        q13_counts[str(r)] = cnt
        q13_nodes[str(r)] = nds
        total_q13_multisets += cnt
    require(total_q13_multisets == 560, "expected 560 total multisets for r=0..3")
    require(
        q13_counts == {"0": 1, "1": 13, "2": 91, "3": 455},
        "unexpected multiset breakdown",
    )

    covered_w, total_w = verify_lifted_cover(13, 2, q13_rep, Q13_WITNESS_M, Q13_WITNESS)
    require(covered_w == 44 and total_w == 44, "expected 44/44 witness pairs")
    require(
        tuple(len(p) for p in Q13_WITNESS) == (4, 11, 11, 6),
        "unexpected witness cardinalities",
    )
    t1_ms = (time.monotonic_ns() - t1_ns) // 1000000

    # 2. Strict-row relaxation lower bounds on ALL 42 dilation orbits of q=17,m=9 and q=19,m=10
    t2_ns = time.monotonic_ns()
    sg_extensions = {}
    for key in sorted(by_family):
        if key == q13_key:
            continue
        q, m = key[0], key[1]
        covs = by_family[key]
        seen = set()
        reps = []
        for c in covs:
            if c not in seen:
                reps.append(c)
                seen |= dilation_orbit(q, c)
        require(seen == set(covs), "orbit closure mismatch")
        lb_dist = Counter()
        for rep in reps:
            lb, _wit = min_strict_relax_bound(q, m, rep, 2)
            require(lb >= 3, "expected strict_LB >= 3 for q=17,19 orbit")
            lb_dist[str(lb)] += 1
        sg_extensions[str(key)] = {
            "covers": len(covs),
            "dilation_orbits": len(reps),
            "strict_relax_lb_ge": 3,
            "lb_distribution_capped_at_3": dict(sorted(lb_dist.items())),
        }
    t2_ms = (time.monotonic_ns() - t2_ns) // 1000000

    # 3. Exact min_extra & strict-relaxation bounds on all 10 new 245-cover keys
    t3_ns = time.monotonic_ns()
    split_entries = parse_split_survivors(ss_path)
    split_results = []
    exact_min_targets = {(13, 7), (13, 3), (23, 2), (17, 5)}
    for q, m, shape, distinct_count, S in split_entries:
        if (q, m) in exact_min_targets:
            slots = [(j, w) for j in (2, 3) for w in S[j]]
            found_info = None
            tested_by_r = {}
            for r in range(4):
                cnt = 0
                for dups in itertools.combinations_with_replacement(slots, r):
                    res, nd = check_lift_for_dups(q, m, S, dups)
                    cnt += 1
                    if res is not None:
                        mp, lifted_t = res
                        found_info = {
                            "exact_min_extra": r,
                            "witness_dups": [list(d) for d in dups],
                            "witness_m_prime": mp,
                            "witness_cards": list(len(p) for p in lifted_t),
                            "witness_extra_cards": sum(len(p) for p in lifted_t)
                            - sum(shape),
                            "tested_at_r": cnt,
                            "nodes_at_r": nd,
                        }
                        break
                tested_by_r[str(r)] = cnt
                if found_info is not None:
                    break
            require(found_info is not None, "expected exact witness for small-D cover")
            entry = {
                "q": q,
                "m": m,
                "shape": list(shape),
                "distinct_split_covers": distinct_count,
                "status": "EXACT_MIN",
                "tested_by_r": tested_by_r,
            }
            entry.update(found_info)
            split_results.append(entry)
        else:
            lb, wit = min_strict_relax_bound(q, m, S, 3)
            split_results.append({
                "q": q,
                "m": m,
                "shape": list(shape),
                "distinct_split_covers": distinct_count,
                "status": "STRICT_RELAX_LB",
                "strict_relax_lb_ge": lb,
                "relax_witness_slots": None if wit is None else [list(w) for w in wit],
            })
    t3_ms = (time.monotonic_ns() - t3_ns) // 1000000
    total_ms = (time.monotonic_ns() - t_start_ns) // 1000000

    summary = {
        "track": "T04",
        "status": "PASS",
        "ast": ast_stats,
        "q13_m2_theorem": {
            "covers": len(q13_covers),
            "dilation_orbits": 1,
            "multisets_exhausted": total_q13_multisets,
            "multisets_by_r": q13_counts,
            "branch_nodes_by_r": q13_nodes,
            "valid_lifts_r_0_to_3": 0,
            "exact_min_extra": 4,
            "witness_m_prime": Q13_WITNESS_M,
            "witness_cards": [4, 11, 11, 6],
            "witness_pairs_verified": covered_w,
            "time_ms": t1_ms,
        },
        "small_geometry_q17_q19": {
            "total_covers": 546,
            "total_dilation_orbits": 42,
            "all_orbits_strict_lb_ge": 3,
            "families": sg_extensions,
            "time_ms": t2_ms,
        },
        "new_245_split_covers_reps": {
            "keys": 10,
            "total_distinct_covers": 245,
            "results": split_results,
            "time_ms": t3_ms,
        },
        "total_time_ms": total_ms,
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
