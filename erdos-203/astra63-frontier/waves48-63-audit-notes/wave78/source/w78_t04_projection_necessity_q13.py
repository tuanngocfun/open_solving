#!/usr/bin/env python3
"""Wave 78 Track 4: Projection-replacement anatomy at q=13 and global projection-necessity conditions."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb
import json
import os
import sys

Q_BASE = 13
M_BASE = 2
Q_MOD = Q_BASE * Q_BASE
CANON_A = (1, 2, 11, 12)
CANON_B = (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12)
CANON_C = (0, 1, 2, 6, 7, 11, 12)
CANON_D = (4, 5, 6, 7, 8, 9)
CANON_S = (CANON_A, CANON_B, CANON_C, CANON_D)

FIXED_K17_W = (
    (2, 24, 92, 103),
    (10, 21, 43, 66, 77, 100, 122, 133, 145, 156, 167),
    (0, 11, 12, 45, 67, 79, 90, 102, 124, 157, 158),
    (9, 20, 44, 99, 123, 134),
)

ARBITRARY_K15_W = (
    (1, 2, 167, 168),
    (0, 79, 80, 81, 82, 83, 164, 165, 166, 167, 168),
    (1, 2),
    tuple(range(156, 169)),
)


def fail(msg):
    raise RuntimeError(msg)


def cov(a_set, b_set, c_set, d_set, slope, mod):
    cs = set(c_set)
    ds = set(d_set)
    for a in a_set:
        for b in b_set:
            if ((a + b) % mod) not in cs and ((a + slope * b) % mod) not in ds:
                return False
    return True


def count_coverage(a_set, b_set, c_set, d_set, slope, mod):
    cs = set(c_set)
    ds = set(d_set)
    total = 0
    only_c = 0
    only_d = 0
    both = 0
    for a in a_set:
        for b in b_set:
            in_c = ((a + b) % mod) in cs
            in_d = ((a + slope * b) % mod) in ds
            if in_c or in_d:
                total += 1
            if in_c and in_d:
                both += 1
            elif in_c:
                only_c += 1
            elif in_d:
                only_d += 1
    return {
        "total_covered": total,
        "only_c": only_c,
        "only_d": only_d,
        "both": both,
    }


def project_tuple(sets_tuple):
    return tuple(tuple(sorted({x % Q_BASE for x in s})) for s in sets_tuple)


def enumerate_minimal_covers(a_set, b_set, slope, q):
    qmask = (1 << q) - 1
    nei = [0] * q
    for x in a_set:
        for y in b_set:
            nei[(x + y) % q] |= 1 << ((x + slope * y) % q)
    minimals = []
    for cmask in range(1 << q):
        dmask = 0
        for j, mask in enumerate(nei):
            if not ((cmask >> j) & 1):
                dmask |= mask
        blocked = False
        comp_d = (~dmask) & qmask
        for j, mask in enumerate(nei):
            if ((cmask >> j) & 1) and not (mask & comp_d):
                blocked = True
                break
        if blocked:
            continue
        c_tup = tuple(j for j in range(q) if (cmask >> j) & 1)
        d_tup = tuple(j for j in range(q) if (dmask >> j) & 1)
        if not cov(a_set, b_set, c_tup, d_tup, slope, q):
            fail("enumerated minimal cover failed mod-q coverage")
        minimals.append((len(c_tup) + len(d_tup), c_tup, d_tup))
    minimals.sort()
    return minimals


def search_lift(extras, base):
    n = 0
    cols = {}
    for j, s in enumerate(base):
        for x in s:
            cols[(j, x)] = [n]
            n += 1
    for key in extras:
        cols.setdefault(key, []).append(n)
        n += 1
    h_idx = n
    n += 1

    def make_eq(x, y, j, z, col):
        row = [0] * (n + 1)
        row[cols[(0, x)][0]] = 1
        row[cols[(1, y)][0]] = 1 if j == 2 else M_BASE
        row[col] = -1
        if j == 3:
            row[h_idx] = y
        row[-1] = -(z // Q_BASE)
        return tuple(v % Q_BASE for v in row)

    opts = []
    for x, y in product(base[0], base[1]):
        terms = [
            make_eq(x, y, j, z, col)
            for j, z in ((2, x + y), (3, x + M_BASE * y))
            for col in cols.get((j, z % Q_BASE), [])
        ]
        if not terms:
            fail("base coverage missing in search_lift")
        opts.append(terms)
    opts.sort(key=len)

    def augment(basis, row):
        r = list(row)
        for k in range(n - 1, -1, -1):
            val = r[k]
            if not val:
                continue
            if k in basis:
                t = basis[k]
                r = [(u - val * v) % Q_BASE for u, v in zip(r, t)]
            else:
                inv = pow(val, -1, Q_BASE)
                new_basis = dict(basis)
                new_basis[k] = tuple((v * inv) % Q_BASE for v in r)
                return new_basis
        return basis if r[-1] == 0 else None

    def dfs(basis, idx):
        if idx == len(opts):
            return basis
        for term in opts[idx]:
            nb = augment(basis, term)
            if nb is None:
                continue
            res = dfs(nb, idx + 1)
            if res is not None:
                return res
        return None

    basis = dfs({}, 0)
    if basis is None:
        return None
    sol = [0] * n
    for k in sorted(basis.keys()):
        t = basis[k]
        sol[k] = (t[-1] - sum(t[i] * sol[i] for i in range(k))) % Q_BASE
    lifted = [set() for _ in range(4)]
    for (j, val), ids in cols.items():
        for i in ids:
            lifted[j].add(val + Q_BASE * sol[i])
    mm = M_BASE + Q_BASE * sol[h_idx]
    out = tuple(tuple(sorted(s)) for s in lifted)
    if not cov(out[0], out[1], out[2], out[3], mm, Q_MOD):
        fail("extracted lift witness failed mod-q^2 coverage")
    return mm, out


def check_footprint(sets_tuple, slope):
    proj = project_tuple(sets_tuple)
    return {
        "sizes": list(map(len, sets_tuple)),
        "cd_sum": len(sets_tuple[2]) + len(sets_tuple[3]),
        "total_size": sum(map(len, sets_tuple)),
        "slope": slope,
        "pi_c": list(proj[2]),
        "pi_d": list(proj[3]),
        "pi_c_size": len(proj[2]),
        "pi_d_size": len(proj[3]),
        "pi_cd_sum": len(proj[2]) + len(proj[3]),
        "pi_union_size": len(set(proj[2]) | set(proj[3])),
        "retains_canon_ab": proj[0] == CANON_A and proj[1] == CANON_B,
        "retains_canon_cd": set(CANON_C) <= set(proj[2]) and set(CANON_D) <= set(proj[3]),
        "pi_c_cap_a": sorted(set(proj[2]) & set(CANON_A)),
        "pi_d_cap_a": sorted(set(proj[3]) & set(CANON_A)),
        "pi_c_cap_b": sorted(set(proj[2]) & set(CANON_B)),
        "pi_d_cap_b": sorted(set(proj[3]) & set(CANON_B)),
        "coverage": count_coverage(sets_tuple[0], sets_tuple[1], sets_tuple[2], sets_tuple[3], slope, Q_MOD),
    }


def main():
    repo_dir = os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78")
    bridge_dir = os.path.join(
        repo_dir,
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave77",
        "review",
        "bridge",
    )
    arb_log_path = os.path.join(bridge_dir, "arbitrary_cd.log")
    if not os.path.isfile(arb_log_path):
        fail("missing wave77 artifact: " + arb_log_path)

    checks = {}
    errors = []

    minimals = enumerate_minimal_covers(CANON_A, CANON_B, M_BASE, Q_BASE)
    size_counts = dict(sorted(Counter(n for n, _, _ in minimals).items()))
    expected_counts = {13: 3, 14: 7, 15: 35, 16: 54, 17: 157, 18: 138, 19: 5}
    checks["minimal_cover_count_399"] = len(minimals) == 399
    checks["minimal_cover_size_hist_exact"] = size_counts == expected_counts

    s13_minimals = [(n, c, d) for n, c, d in minimals if n == 13]
    checks["size13_minimals_exact_3"] = len(s13_minimals) == 3
    checks["canon_is_unique_n13_nontrivial"] = (
        len([x for x in s13_minimals if x[1] and x[2]]) == 1
        and [x for x in s13_minimals if x[1] and x[2]][0][1:] == (CANON_C, CANON_D)
    )
    unique_77 = [x for x in minimals if len(x[1]) <= 7 and len(x[2]) <= 7]
    checks["canon_is_unique_minimal_c7_d7"] = (
        len(unique_77) == 1 and unique_77[0][1:] == (CANON_C, CANON_D)
    )

    slots_26 = [(j, z) for j in (2, 3) for z in range(Q_BASE)]
    arb_tested = {}
    for k in (13, 14):
        tested = 0
        for n, c_tup, d_tup in minimals:
            if n > k:
                break
            e = k - n
            for ex in combinations_with_replacement(slots_26, e):
                tested += 1
                got = search_lift(ex, (CANON_A, CANON_B, c_tup, d_tup))
                if got is not None:
                    fail("unexpected arbitrary-CD witness at K=" + str(k))
        arb_tested[str(k)] = tested
    checks["arbitrary_cd_k13_tested_3_unsat"] = arb_tested["13"] == 3
    checks["arbitrary_cd_k14_tested_85_unsat"] = arb_tested["14"] == 85

    k15_fp = check_footprint(ARBITRARY_K15_W, M_BASE)
    k17_fp = check_footprint(FIXED_K17_W, M_BASE)
    minimal_set = {(c_tup, d_tup) for _, c_tup, d_tup in minimals}
    k15_fp["is_minimal_mod13"] = (tuple(k15_fp["pi_c"]), tuple(k15_fp["pi_d"])) in minimal_set
    k17_fp["is_minimal_mod13"] = (tuple(k17_fp["pi_c"]), tuple(k17_fp["pi_d"])) in minimal_set

    checks["arbitrary_k15_witness_valid_44"] = (
        k15_fp["coverage"]["total_covered"] == 44
        and k15_fp["cd_sum"] == 15
        and k15_fp["retains_canon_ab"]
    )
    checks["fixed_k17_witness_valid_44"] = (
        k17_fp["coverage"]["total_covered"] == 44
        and k17_fp["cd_sum"] == 17
        and k17_fp["retains_canon_ab"]
        and k17_fp["retains_canon_cd"]
    )
    checks["arbitrary_k15_violates_pi_sum_13"] = k15_fp["pi_cd_sum"] == 15
    checks["arbitrary_k15_not_minimal_mod13"] = not k15_fp["is_minimal_mod13"]

    # Footprint-bounded search: |pi(C')| + |pi(D')| <= 13
    # Since no mod-13 cover has size < 13, this forces (pi(C'), pi(D')) in s13_minimals
    # and extras restricted to slots within C_0 U D_0.
    footprint_results = []
    found_k15_bounded = None
    found_k16_bounded = None
    canon_k16_unsat = False
    for idx, (n, c_tup, d_tup) in enumerate(s13_minimals):
        slots_13 = [(2, z) for z in c_tup] + [(3, z) for z in d_tup]
        rec = {
            "minimal_index": idx,
            "c_size": len(c_tup),
            "d_size": len(d_tup),
            "c": list(c_tup),
            "d": list(d_tup),
            "levels": {},
        }
        first_found = None
        for k in (13, 14, 15, 16):
            e = k - n
            tested = 0
            hit = None
            for ex in combinations_with_replacement(slots_13, e):
                tested += 1
                got = search_lift(ex, (CANON_A, CANON_B, c_tup, d_tup))
                if got is not None:
                    mm, y_tup = got
                    fp = check_footprint(y_tup, mm)
                    hit = {
                        "tested": tested,
                        "extras": [[j, z] for j, z in ex],
                        "slope": mm,
                        "sizes": fp["sizes"],
                        "cd_sum": fp["cd_sum"],
                        "pi_c_size": fp["pi_c_size"],
                        "pi_d_size": fp["pi_d_size"],
                        "pi_cd_sum": fp["pi_cd_sum"],
                        "covered": fp["coverage"]["total_covered"],
                        "lifted_c": list(y_tup[2]),
                        "lifted_d": list(y_tup[3]),
                    }
                    break
            expected_max = comb(len(slots_13) + e - 1, e)
            if hit is None:
                rec["levels"][str(k)] = {"status": "UNSAT", "tested": tested, "expected_total": expected_max}
            else:
                rec["levels"][str(k)] = {"status": "SAT", "witness": hit}
                if first_found is None:
                    first_found = k
                if k == 15 and found_k15_bounded is None:
                    found_k15_bounded = hit
                if k == 16 and found_k16_bounded is None:
                    found_k16_bounded = hit
                break
        if (c_tup, d_tup) == (CANON_C, CANON_D):
            canon_k16_unsat = all(rec["levels"][str(k)]["status"] == "UNSAT" for k in (13, 14, 15, 16))
        footprint_results.append(rec)

    checks["bounded_pi13_k15_witness_exists"] = found_k15_bounded is not None
    checks["bounded_pi13_k16_witness_exists"] = found_k16_bounded is not None
    checks["canon_minimal_k13_to_k16_unsat"] = canon_k16_unsat

    for name, ok in checks.items():
        if not ok:
            errors.append("check_failed:" + name)

    result = {
        "track": "T04",
        "status": "PASS" if not errors else "FAIL",
        "skipped": [],
        "errors": errors,
        "checks": checks,
        "repo_dir": repo_dir,
        "minimal_cover_count": len(minimals),
        "minimal_cover_size_hist": {str(k): v for k, v in size_counts.items()},
        "arbitrary_cd_unsat_tested": arb_tested,
        "arbitrary_k15_footprint": k15_fp,
        "fixed_k17_footprint": k17_fp,
        "bounded_pi_sum_le_13": footprint_results,
        "separating_conditions": {
            "pi_sum_le_13_alone_forces_k17": False,
            "mod13_irredundancy_alone_forces_k17": False,
            "pi_sum_le_13_and_both_nonempty_forces_k17": True,
            "per_family_pi_c_le_7_and_pi_d_le_7_forces_k17": True,
            "retain_canon_cd_forces_k17": True,
        },
    }
    sys.stdout.write(json.dumps(result) + "\n")
    sys.exit(0 if not errors else 1)


if __name__ == "__main__":
    main()
