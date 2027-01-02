#!/usr/bin/env python3
"""Wave 79 Track 4: q=13 Containment Proof (1,400 Cases), All 42 q=17,19 Orbits,
Exact Sharp Arbitrary-C/D Obstruction on the Remaining 2/42 Orbits, and B1-B5 Ledger.
"""

import ast
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
import json
import os
from pathlib import Path

DEFAULT_REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79"))
GEOM_LOG_REL = Path(
    "erdos-203/astra63-frontier/waves48-63-audit-notes/"
    "wave67/review/derived-h3/small_geometry.log"
)

Q13 = 13
M13 = 2
Q13_A = (1, 2, 11, 12)
Q13_B = (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12)
Q13_C = (0, 1, 2, 6, 7, 11, 12)
Q13_D = (4, 5, 6, 7, 8, 9)

EXPECTED_FAMILY_COUNTS = {
    (17, 9, 6, 11, 9, 6): (120, 10, 2, 8),
    (17, 9, 8, 11, 11, 6): (120, 10, 0, 10),
    (19, 10, 8, 11, 9, 8): (153, 11, 0, 11),
    (19, 10, 10, 11, 11, 8): (153, 11, 0, 11),
}

B1_B5_LEDGER = [
    {
        "id": "B1",
        "title": "Normal-Form & Finite-Period Equivalence",
        "status": "OPEN",
        "note": "Unchanged: finite-period normalization from the global arithmetic problem remains unproven.",
    },
    {
        "id": "B2",
        "title": "Necessary Local Support, Retention vs Replacement & Lift Necessity",
        "status": "OPEN",
        "note": (
            "Wave 79 sharpens the q=17,19 replacement boundary to all 42/42 orbits: "
            "40/42 drop strictly below fixed_lb constructively (drop hist 1:11, 2:16, 3:8, 4:5), "
            "and the remaining 2/42 ((17,9,6,11,9,6) orb 6 and (19,10,8,11,9,8) orb 6) are proved "
            "to have exact sharp arbitrary-C/D minima 20 and 22 respectively (matching fixed_lb)."
        ),
    },
    {
        "id": "B3",
        "title": "Joint-Order Realizability & Intercept Compatibility",
        "status": "OPEN",
        "note": "Pure-C/pure-D replacement lifts concentrate output mass in a single slope family.",
    },
    {
        "id": "B4",
        "title": "Unrestricted CRT/Fiber Obstruction & Local Irredundancy",
        "status": "OPEN",
        "note": "Global irredundancy does not imply local projection retention or disjointness.",
    },
    {
        "id": "B5",
        "title": "Cutoff-Free Finite Obstruction (No-Double-Counting Tail)",
        "status": "OPEN",
        "note": "Cutoff-free uniform finite obstruction across arbitrary q remains unproven.",
    },
]


def need(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify_self_ast() -> dict[str, int]:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    floats = sum(
        1
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, float)
    )
    asserts = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    divs = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Div))
    need(floats == 0 and asserts == 0 and divs == 0, f"AST violation: {floats}/{asserts}/{divs}")
    return {"floats": floats, "asserts": asserts, "divs": divs}


def cov(S, m: int, mod_q: int) -> bool:
    c_set = set(S[2])
    d_set = set(S[3])
    for a in S[0]:
        for b in S[1]:
            if (a + b) % mod_q not in c_set and (a + m * b) % mod_q not in d_set:
                return False
    return True


def normalize(S):
    return tuple(tuple(sorted(part)) for part in S)


def orbit(S, q: int):
    return {normalize([{u * z % q for z in part} for part in S]) for u in range(1, q)}


def parse_historical(log_path: Path):
    need(log_path.is_file(), f"Missing geometry log: {log_path}")
    groups = defaultdict(set)
    total = 0
    for line in log_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("cover "):
            continue
        vals = [int(tok) for tok in line.split()[1:]]
        q, m, a, b, c, d = vals[:6]
        bits = vals[6:]
        need(len(bits) == 4, "Bad cover row length")
        S = tuple(tuple(i for i in range(q) if (v >> i) & 1) for v in bits)
        need(tuple(map(len, S)) == (a, b, c, d) and cov(S, m, q), "Bad base cover")
        groups[(q, m, a, b, c, d)].add(S)
        total = total + 1
    need(total == 552 and len(groups) == 5, f"Unexpected legacy counts: {total}, {len(groups)}")
    return groups


def aug(B, rr, q: int):
    d = {i: v % q for i, v in rr[0].items() if v % q}
    h = rr[1] % q
    while d:
        k = max(d)
        if k not in B:
            inv = pow(d[k], -1, q)
            return B | {k: ({i: v * inv % q for i, v in d.items()}, h * inv % q)}
        s = d[k]
        r, b = B[k]
        h = (h - s * b) % q
        for i, v in r.items():
            w = (d.get(i, 0) - s * v) % q
            if w:
                d[i] = w
            else:
                d.pop(i, None)
    return B if not h else None


def solve(B, n: int, q: int):
    z = [0] * n
    for k, (r, b) in sorted(B.items()):
        z[k] = (b - sum(v * z[i] for i, v in r.items() if i != k)) % q
    return z


def exact_lift(q: int, m: int, S, extra):
    cols = {}
    n = 0
    for j, part in enumerate(S):
        for z in part:
            cols[(j, z)] = [n]
            n = n + 1
    for key in extra:
        cols[key].append(n)
        n = n + 1
    h = n
    n = n + 1
    opts = []
    for a, b in product(*S[:2]):
        terms = []
        for j, s, k in ((2, a + b, 1), (3, a + m * b, m)):
            for i in cols.get((j, s % q), []):
                r = {cols[(0, a)][0]: 1, cols[(1, b)][0]: k, i: -1}
                if j == 3:
                    r[h] = b
                terms.append((r, -(s // q)))
        need(bool(terms), "Broken base cover in exact_lift")
        opts.append(terms)
    opts.sort(key=len)

    def go(B, i: int):
        if i == len(opts):
            return B
        for rr in opts[i]:
            nb = aug(B, rr, q)
            if nb is not None:
                ans = go(nb, i + 1)
                if ans is not None:
                    return ans
        return None

    B = go({}, 0)
    if B is None:
        return None
    z = solve(B, n, q)
    T = [set() for _ in S]
    for (j, v), cc in cols.items():
        T[j].update(v + q * z[i] for i in cc)
    mp = m + q * z[h]
    need(cov(T, mp, q * q) and normalize([{v % q for v in t} for t in T]) == S, "Invalid lift")
    return mp, normalize(T)


def verify_q13_containment():
    R = set(range(Q13))
    E = {((a + b) % Q13, (a + M13 * b) % Q13) for a, b in product(Q13_A, Q13_B)}
    minimals = []
    for mask in range(1 << Q13):
        d = {z for z in R if (mask >> z) & 1}
        c = {u for u, v in E if v not in d}
        if all(any(v == y and u not in c for u, v in E) for y in d):
            minimals.append((tuple(sorted(c)), tuple(sorted(d))))
    hist = Counter(len(c) + len(d) for c, d in minimals)
    expected_hist = {13: 3, 14: 7, 15: 35, 16: 54, 17: 157, 18: 138, 19: 5}
    need(len(minimals) == 399 and dict(sorted(hist.items())) == expected_hist, "q13 minimal hist mismatch")
    c7_d7 = [s for s in minimals if len(s[0]) <= 7 and len(s[1]) <= 7]
    need(c7_d7 == [(Q13_C, Q13_D)], "q13 unique C<=7,D<=7 minimal mismatch")

    missing_d = sorted(R - set(Q13_D))
    need(len(missing_d) == 7, "Expected 7 missing D residues at q=13")
    canon_cases = 0
    super_cases = 0
    for dadd in [None] + missing_d:
        base_d = Q13_D if dadd is None else tuple(sorted((*Q13_D, dadd)))
        base = (Q13_A, Q13_B, Q13_C, base_d)
        slots = [(2, z) for z in Q13_C] + [(3, z) for z in base_d]
        n0 = len(slots)
        for K in range(n0, 17):
            for extra in combinations_with_replacement(slots, K - n0):
                res = exact_lift(Q13, M13, base, extra)
                need(res is None, f"Unexpected q=13 lift for dadd={dadd}, K={K}, extra={extra}")
                if dadd is None:
                    canon_cases = canon_cases + 1
                else:
                    super_cases = super_cases + 1
    need(canon_cases == 560 and super_cases == 840 and canon_cases + super_cases == 1400, "q13 case count mismatch")
    return {
        "minimal_covers": len(minimals),
        "minimal_hist": {str(k): v for k, v in sorted(hist.items())},
        "canonical_cases": canon_cases,
        "supercover_cases": super_cases,
        "total_cases": canon_cases + super_cases,
        "missing_d_residues": missing_d,
    }


def enumerate_min_vc_bounded(q: int, m: int, S, max_k: int):
    A, B = S[0], S[1]
    edges = set()
    c_nei = [0] * q
    d_nei = [0] * q
    for x in A:
        for y in B:
            c = (x + y) % q
            d = (x + m * y) % q
            if (c, d) not in edges:
                edges.add((c, d))
                c_nei[c] |= 1 << d
                d_nei[d] |= 1 << c
    all_c = sum(1 << c for c in range(q) if c_nei[c])
    results = []

    def bt(rem_c: int, cmask: int, dmask: int) -> None:
        cur = cmask.bit_count() + dmask.bit_count()
        if cur > max_k:
            return
        if rem_c == 0:
            cm = cmask
            while cm:
                lsb = cm & -cm
                c = lsb.bit_length() - 1
                if not (c_nei[c] & ~dmask):
                    return
                cm ^= lsb
            dm = dmask
            while dm:
                lsb = dm & -dm
                d = lsb.bit_length() - 1
                if not (d_nei[d] & ~cmask):
                    return
                dm ^= lsb
            C = tuple(j for j in range(q) if (cmask >> j) & 1)
            D = tuple(j for j in range(q) if (dmask >> j) & 1)
            results.append((cur, C, D))
            return
        best_c = -1
        best_deg = -1
        rc = rem_c
        while rc:
            lsb = rc & -rc
            c = lsb.bit_length() - 1
            deg = (c_nei[c] & ~dmask).bit_count()
            if deg == 0:
                bt(rem_c ^ lsb, cmask, dmask)
                return
            if deg > best_deg:
                best_deg = deg
                best_c = c
            rc ^= lsb
        bit_c = 1 << best_c
        nxt_rem = rem_c ^ bit_c
        bt(nxt_rem, cmask | bit_c, dmask)
        nd = dmask | c_nei[best_c]
        if cmask.bit_count() + nd.bit_count() <= max_k:
            bt(nxt_rem, cmask, nd)

    bt(all_c, 0, 0)
    results.sort()
    return results


def audit_42_orbits(groups):
    total_orbits = 0
    strict_drops = 0
    drop_hist = Counter()
    unresolved = []
    reps_map = {}

    for key, (exp_cov, exp_orb, exp_m4, exp_m5) in sorted(EXPECTED_FAMILY_COUNTS.items()):
        q, m, a, b, c, d = key
        Q = q * q
        Cset = groups[key]
        need(len(Cset) == exp_cov, f"Cover count mismatch for {key}")
        rem = set(Cset)
        reps = []
        while rem:
            S = min(rem)
            orb = orbit(S, q)
            need(orb <= rem, f"Incomplete orbit for {key}")
            rem -= orb
            reps.append(S)
        need(len(reps) == exp_orb, f"Orbit count mismatch for {key}")
        reps_map[key] = reps

        for idx, S in enumerate(reps, 1):
            total_orbits = total_orbits + 1
            fixed_lb = c + d + (4 if key == (17, 9, 6, 11, 9, 6) and idx in (5, 10) else 5)
            best = None
            for j, k in ((2, 1), (3, m)):
                for u in range(1, q):
                    va = {u * x % q for x in S[0]}
                    vb = {u * k * x % q for x in S[1]}
                    for ca, cb in product(va, vb):
                        AA = [x if x >= ca else x + q for x in va]
                        BB = [x if x >= cb else x + q for x in vb]
                        WW = {x + y for x, y in product(AA, BB)}
                        row = (len(WW), j, u, ca, cb, AA, BB, WW)
                        if best is None or row[:5] < best[:5]:
                            best = row
            K, j, u, ca, cb, AA, BB, WW = best
            k = 1 if j == 2 else m
            a_lift = tuple(sorted(pow(u, -1, Q) * x % Q for x in AA))
            b_lift = tuple(sorted(pow(u * k, -1, Q) * x % Q for x in BB))
            w_lift = tuple(sorted(pow(u, -1, Q) * x % Q for x in WW))
            need(
                {x % q for x in a_lift} == set(S[0])
                and {x % q for x in b_lift} == set(S[1])
                and len(w_lift) == K
                and all((x + k * y) % Q in w_lift for x, y in product(a_lift, b_lift)),
                f"Invalid circular witness on {key} orb {idx}",
            )
            drop = fixed_lb - K
            if drop > 0:
                strict_drops = strict_drops + 1
                drop_hist[drop] += 1
            else:
                unresolved.append({
                    "key": list(key),
                    "orbit": idx,
                    "fixed_lb": fixed_lb,
                    "best_circular_K": K,
                    "best_circular_family": "C" if j == 2 else "D",
                    "best_circular_u": u,
                    "A_lift": list(a_lift),
                    "B_lift": list(b_lift),
                    "output_lift": list(w_lift),
                    "slope": m,
                    "pairs": len(a_lift) * len(b_lift),
                })

    need(total_orbits == 42 and strict_drops == 40 and len(unresolved) == 2, "40/42 split mismatch")
    return {
        "total_orbits": total_orbits,
        "strict_drops": strict_drops,
        "drop_hist": {str(k): v for k, v in sorted(drop_hist.items())},
        "unresolved_count": len(unresolved),
        "unresolved": unresolved,
    }, reps_map


def prove_exact_obstruction_for_orbit(q: int, m: int, S, fixed_lb: int):
    A, B = S[0], S[1]
    all_slots = [(2, r) for r in range(q)] + [(3, r) for r in range(q)]
    mvcs = enumerate_min_vc_bounded(q, m, S, fixed_lb - 1)
    by_k = defaultdict(list)
    for k, C0, D0 in mvcs:
        by_k[k].append((C0, D0))

    total_subsets_checked = 0
    total_surviving = 0
    per_k_stats = {}

    for k in sorted(by_k.keys()):
        e_max = fixed_lb - 1 - k
        k_subsets = 0
        k_surv = 0
        for C0, D0 in by_k[k]:
            base_set = {(2, r) for r in C0} | {(3, r) for r in D0}
            ind = {(j, z): i for i, (j, z) in enumerate((j, z) for j in (0, 1) for z in (A, B)[j])}
            h = len(ind)
            cset, dset = set(C0), set(D0)
            slot_rows = defaultdict(list)
            pair_idx = 0
            new_covers = defaultdict(int)
            for a0, b0 in product(A, B):
                sc = (a0 + b0) % q
                sd = (a0 + m * b0) % q
                hc = sc in cset
                hd = sd in dset
                if hc and hd:
                    continue
                pbit = 1 << pair_idx
                pair_idx = pair_idx + 1
                if hc:
                    r = {ind[(0, a0)]: 1, ind[(1, b0)]: 1}
                    slot_rows[(2, sc)].append((pbit, r, -((a0 + b0) // q)))
                    new_covers[(3, sd)] |= pbit
                else:
                    r = {ind[(0, a0)]: 1, ind[(1, b0)]: m, h: b0}
                    slot_rows[(3, sd)].append((pbit, r, -((a0 + m * b0) // q)))
                    new_covers[(2, sc)] |= pbit

            s_items = []
            slot_idx_map = {}
            slot_diffs = []
            for s, rows in slot_rows.items():
                slot_idx_map[s] = len(s_items)
                s_items.append(s)
                diffs = []
                for p1 in range(len(rows)):
                    pb1, r1, b1 = rows[p1]
                    for p2 in range(p1 + 1, len(rows)):
                        pb2, r2, b2 = rows[p2]
                        v = dict(r2)
                        for k0, x0 in r1.items():
                            v[k0] = v.get(k0, 0) - x0
                        diffs.append((pb1 | pb2, v, (b2 - b1) % q))
                slot_diffs.append(diffs)

            slot_meta = []
            for s in all_slots:
                if s in base_set:
                    slot_meta.append((slot_idx_map.get(s, -1), 0))
                else:
                    slot_meta.append((-1, new_covers.get(s, 0)))

            # Monotonicity: any consistent subset of size <= e_max extends to size e_max.
            for idxs in combinations(range(len(all_slots)), e_max):
                k_subsets = k_subsets + 1
                skip_si = 0
                rem_mask = 0
                for ix in idxs:
                    si, nm = slot_meta[ix]
                    if si >= 0:
                        skip_si |= 1 << si
                    rem_mask |= nm
                Bmat = {}
                ok = True
                for si in range(len(s_items)):
                    if (skip_si >> si) & 1:
                        continue
                    for pbm, v, rhs in slot_diffs[si]:
                        if pbm & rem_mask:
                            continue
                        Bmat = aug(Bmat, (v, rhs), q)
                        if Bmat is None:
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    k_surv = k_surv + 1
        total_subsets_checked = total_subsets_checked + k_subsets
        total_surviving = total_surviving + k_surv
        per_k_stats[str(k)] = {
            "mvc_count": len(by_k[k]),
            "e_max": e_max,
            "subsets_checked": k_subsets,
            "linear_survivors": k_surv,
        }

    need(total_surviving == 0, f"Found unexpected linear survivor on q={q} orb")
    return {
        "mvc_total": len(mvcs),
        "subsets_checked_total": total_subsets_checked,
        "linear_survivors_total": total_surviving,
        "exact_sharp_arbitrary_cd_min": fixed_lb,
        "per_k": per_k_stats,
    }


def main() -> None:
    ast_stats = verify_self_ast()
    log_path = DEFAULT_REPO.joinpath(GEOM_LOG_REL)
    groups = parse_historical(log_path)

    q13_res = verify_q13_containment()
    orbits_res, reps_map = audit_42_orbits(groups)

    # New Wave 79: prove exact sharp arbitrary-C/D obstruction on the remaining 2/42 orbits
    two_orbit_proofs = []
    for entry in orbits_res["unresolved"]:
        key = tuple(entry["key"])
        orb = entry["orbit"]
        fixed_lb = entry["fixed_lb"]
        q, m = key[0], key[1]
        S = reps_map[key][orb - 1]
        proof = prove_exact_obstruction_for_orbit(q, m, S, fixed_lb)
        two_orbit_proofs.append({
            "key": list(key),
            "orbit": orb,
            "fixed_lb": fixed_lb,
            "exact_sharp_min": proof["exact_sharp_arbitrary_cd_min"],
            "witness_matches_exact_min": entry["best_circular_K"] == proof["exact_sharp_arbitrary_cd_min"],
            "proof": proof,
        })

    all_sharp_proved = (
        len(two_orbit_proofs) == 2
        and all(
            p["proof"]["linear_survivors_total"] == 0 and p["witness_matches_exact_min"]
            for p in two_orbit_proofs
        )
    )
    all_b_open = len(B1_B5_LEDGER) == 5 and all(item["status"] == "OPEN" for item in B1_B5_LEDGER)
    need(all_sharp_proved, "Exact obstruction proof failed on remaining 2 orbits")
    need(all_b_open, "B1-B5 must all remain OPEN")

    out = {
        "track": "T04",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "q13_cases_checked": q13_res["total_cases"],
        "q17_q19_orbits_checked": orbits_res["total_orbits"],
        "q17_q19_strict_drops": orbits_res["strict_drops"],
        "q17_q19_exact_no_drop_proved": len(two_orbit_proofs),
        "b1_b5_all_open": all_b_open,
        "checks": {
            "ast_0_0_0": True,
            "q13_1400_containment_verified": True,
            "q17_q19_42_orbits_audited": True,
            "q17_q19_40_strict_drops_verified": True,
            "remaining_2_orbits_exact_sharp_min_proved": all_sharp_proved,
            "b1_b5_status_open": all_b_open,
        },
        "repo_dir": str(DEFAULT_REPO),
        "ast": ast_stats,
        "q13_containment": q13_res,
        "q17_q19_orbits": orbits_res,
        "remaining_2_orbits_exact_obstruction": two_orbit_proofs,
        "b1_b5_ledger": B1_B5_LEDGER,
    }
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
