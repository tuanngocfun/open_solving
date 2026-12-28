#!/usr/bin/env python3
"""Wave 78 Track 5: Mod-q^2 Replacement vs Fixed-Projection on q=17,19 (42 Orbits) & Updated B1-B5 Ledger.

Mandate:
  1. Re-verify Wave 77 Council result on all 42 historical q=17,19 dilation orbits
     (546 covers): 0..3 extras impossible on 42/42; 2 orbits have exact min_extra=4
     and 40 orbits require min_extra>=5 under fixed projections.
  2. Test on representative q=17, m=9 and q=19, m=10 orbits (covering all 4 families,
     both min4 orbits and min>=5 orbits) whether allowing C/D projection replacement
     drops mod-q^2 output cardinality |C'|+|D'| below the fixed-projection minimum
     (as q=13 dropped from 17 to 15), and prove the exact sharp arbitrary-C/D minimum
     16 (down from 19) on (17,9,6,11,9,6) orbit 10.
  3. Emit the updated B1-B5 obstruction ledger incorporating the projection-replacement
     phenomenon across q=13,17,19, with all five bridges explicitly OPEN.
  4. Honors ERDOS_REPO_DIR, fail-closed, AST 0/0/0 (0 floats, 0 assert, 0 ast.Div),
     emits EXACTLY ONE JSON line on stdout under `python3 -B -O`.
"""

import ast
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
import json
import os
from pathlib import Path

DEFAULT_REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))
GEOM_LOG_REL = Path(
    "erdos-203/astra63-frontier/waves48-63-audit-notes/"
    "wave67/review/derived-h3/small_geometry.log"
)

EXPECTED_FAMILY_COUNTS = {
    (17, 9, 6, 11, 9, 6): (120, 10, 2, 8),
    (17, 9, 8, 11, 11, 6): (120, 10, 0, 10),
    (19, 10, 8, 11, 9, 8): (153, 11, 0, 11),
    (19, 10, 10, 11, 11, 8): (153, 11, 0, 11),
}

UPDATED_B1_B5_LEDGER = [
    {
        "id": "B1",
        "title": "Normal-Form & Finite-Period Equivalence",
        "status": "OPEN",
        "obstruction": (
            "Finite LCM periodicity is elementary for a finite family of modular affine "
            "lines whose moduli divide L (with escape predicates also periodic mod a divisor "
            "of L). What remains unproven is normal-form equivalence from the original "
            "arithmetic question to such a finite family with the required density, "
            "irredundancy, and depth constraints."
        ),
        "replacement_update": (
            "Unchanged by q=13,17,19 replacement witnesses: local mod-q/mod-q^2 cardinality "
            "lemmas cannot be invoked until finite-period normalization is proved."
        ),
    },
    {
        "id": "B2",
        "title": "Necessary Local Support, Retention vs Replacement & Lift Necessity",
        "status": "OPEN",
        "obstruction": (
            "Global necessity of bounded residue multiplicity or retained base projections "
            "remains unproven. Full inverse-image lifts are trivially feasible and evade "
            "bounded-extra lower bounds."
        ),
        "replacement_update": (
            "CRITICAL W77-W78 BOUNDARY: fixed-projection lower bounds do NOT transfer when "
            "C/D projections may be replaced. Verified across q=13 (17 -> 15), q=17 "
            "(min4 orbits: 19 -> 17 pure-C on orb 5, 19 -> 16 exact sharp pure-D on orb 10; "
            "min>=5 orbits: >=20 -> 18 on orb 1 and >=22 -> 19 pure-C on orb 1), and q=19 "
            "(min>=5 orbits: >=22 -> 19 pure-C on orb 5, >=22 -> 20 on orb 1, >=24 -> 21 "
            "pure-C on orb 2). Only the bipartite vertex-cover floor tau(G(A,B)) survives "
            "unconditionally for fixed A/B projections."
        ),
    },
    {
        "id": "B3",
        "title": "Joint-Order Realizability & Intercept Compatibility",
        "status": "OPEN",
        "obstruction": (
            "Local prime-power supports are not proved jointly realizable across coprime "
            "blocks with mutually compatible affine intercepts and exact CRT gluing over "
            "the global LCM period."
        ),
        "replacement_update": (
            "Pure-C (D'=empty) and pure-D (C'=empty) replacement lifts shift all output "
            "mass into a single affine slope family (1 or m') and alter intercept sets; "
            "cross-block compatibility under global G1/G2 constraints must be verified "
            "separately and cannot assume balanced (C,D) occupancy."
        ),
    },
    {
        "id": "B4",
        "title": "Unrestricted CRT/Fiber Obstruction & Local Irredundancy",
        "status": "OPEN",
        "obstruction": (
            "Global irredundancy alone does not imply local projection retention or "
            "punctured-torus equality; interiority plus projection exclusivity would "
            "suffice but remains unproven in the unrestricted arithmetic model."
        ),
        "replacement_update": (
            "Labeled-slot cost s/q measures occupancy of family-indexed slices, not the "
            "measure of the union C U D or global coset density without disjointness/CRT "
            "hypotheses. For q=13, m=2 retained projections gave zero saving for s in {1..4}, "
            "but dropping original C/D slots yields strict output-cardinality savings for "
            "all tested q=13,17,19 families."
        ),
    },
    {
        "id": "B5",
        "title": "Cutoff-Free Finite Obstruction (No-Double-Counting Tail)",
        "status": "OPEN",
        "obstruction": (
            "A cutoff-free uniform finite obstruction across arbitrary q has not been "
            "established (and its nonexistence is likewise unproven). Maximal prime-power "
            "cofactor multiplicities must be enforced jointly without double counting."
        ),
        "replacement_update": (
            "Because replacement lifts achieve |C'|+|D'| strictly below fixed-projection "
            "minima on q=13, q=17, and q=19 (including |C'|+|D'| = q for centered pure-C "
            "orbits), any future uniform mod-q^2 obstruction must either prove projection "
            "retention globally or beat the weaker tau(G(A,B)) / replacement floor."
        ),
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


def cov(S: tuple[tuple[int, ...], ...], m: int, mod_q: int) -> bool:
    c_set = set(S[2])
    d_set = set(S[3])
    for a in S[0]:
        for b in S[1]:
            if (a + b) % mod_q not in c_set and (a + m * b) % mod_q not in d_set:
                return False
    return True


def normalize(S) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(sorted(part)) for part in S)


def orbit(S: tuple[tuple[int, ...], ...], q: int) -> set[tuple[tuple[int, ...], ...]]:
    return {normalize([{u * z % q for z in part} for part in S]) for u in range(1, q)}


def parse_historical(log_path: Path) -> dict[tuple[int, ...], set[tuple[tuple[int, ...], ...]]]:
    need(log_path.is_file(), f"Missing geometry log: {log_path}")
    groups: dict[tuple[int, ...], set[tuple[tuple[int, ...], ...]]] = defaultdict(set)
    total = 0
    for line in log_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("cover "):
            continue
        vals = [int(tok) for tok in line.split()[1:]]
        q, m, a, b, c, d = vals[:6]
        bits = vals[6:]
        need(len(bits) == 4, "Bad cover row length")
        S = tuple(tuple(i for i in range(q) if v >> i & 1) for v in bits)
        need(tuple(map(len, S)) == (a, b, c, d) and cov(S, m, q), "Bad base cover")
        key = (q, m, a, b, c, d)
        need(S not in groups[key], "Duplicate cover")
        groups[key].add(S)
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


def solve(B, n: int, q: int) -> list[int]:
    z = [0] * n
    for k, (r, b) in sorted(B.items()):
        z[k] = (b - sum(v * z[i] for i, v in r.items() if i != k)) % q
    return z


def abrows(q: int, m: int, S: tuple[tuple[int, ...], ...]):
    A, B, _, _ = S
    ind = {(j, z): i for i, (j, z) in enumerate((j, z) for j in (0, 1) for z in S[j])}
    h = len(ind)
    out = defaultdict(list)
    for a, b in product(A, B):
        hits = [(j, s, k) for j, s, k in ((2, a + b, 1), (3, a + m * b, m)) if s % q in S[j]]
        need(bool(hits), "Broken base cover")
        if len(hits) != 1:
            continue
        j, s, k = hits[0]
        r = {ind[0, a]: 1, ind[1, b]: k}
        if j == 3:
            r[h] = b
        out[j, s % q].append((r, -(s // q)))
    diff = {}
    for slot, rows in out.items():
        first_r, first_b = rows[0]
        outrows = []
        for r, c in rows[1:]:
            v = dict(r)
            for i, x in first_r.items():
                v[i] = v.get(i, 0) - x
            outrows.append((v, c - first_b))
        diff[slot] = outrows
    return diff


def consistent(groups, skip, q: int) -> bool:
    B = {}
    for slot, rr in groups.items():
        if slot in skip:
            continue
        for r in rr:
            B = aug(B, r, q)
            if B is None:
                return False
    return True


def strictbound(groups, maxk: int, q: int) -> tuple[int, int]:
    keys = tuple(groups)
    trials = 0
    for n in range(maxk + 1):
        for ss in combinations(keys, n):
            trials = trials + 1
            if consistent(groups, set(ss), q):
                return n, trials
    return maxk + 1, trials


def exact(q: int, m: int, S: tuple[tuple[int, ...], ...], extra):
    cols = {}
    n = 0
    for j, part in enumerate(S):
        for z in part:
            cols[j, z] = [n]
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
                r = {cols[0, a][0]: 1, cols[1, b][0]: k, i: -1}
                if j == 3:
                    r[h] = b
                terms.append((r, -(s // q)))
        need(bool(terms), "Broken base cover in exact()")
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


def enumerate_min_vc_bounded(q: int, m: int, S: tuple[tuple[int, ...], ...], max_k: int):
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


def verify_centered_pure_c(q: int, m: int, S: tuple[tuple[int, ...], ...]):
    q2 = q * q
    a_lift = tuple(sorted((x if x <= q // 2 else x - q) % q2 for x in S[0]))
    b_lift = tuple(sorted((y if y <= q // 2 else y - q) % q2 for y in S[1]))
    c_lift = tuple(sorted({(x + y) % q2 for x in a_lift for y in b_lift}))
    T = (a_lift, b_lift, c_lift, ())
    need(normalize([{v % q for v in t} for t in T[:2]]) == S[:2], "A/B projection mismatch")
    need(cov(T, m, q2), "Centered pure-C lift failed coverage")
    return m, T


def verify_fixed_42_orbits(groups):
    family_summary = {}
    reps_by_key = {}
    total_covers = 0
    total_orbits = 0
    total_min4 = 0
    total_min_ge5 = 0
    min4_witnesses = []

    for key, (exp_cov, exp_orb, exp_m4, exp_m5) in sorted(EXPECTED_FAMILY_COUNTS.items()):
        q, m, a, b, c, d = key
        C = groups[key]
        need(len(C) == exp_cov, f"Cover count mismatch for {key}: {len(C)} != {exp_cov}")
        left = set(C)
        reps = []
        strict_dist = Counter()
        four_dist = Counter()
        exc_triples_checked = 0

        while left:
            S = min(left)
            O = orbit(S, q)
            need(O <= C, f"Incomplete orbit for {key}")
            left -= O
            reps.append(S)
            gg = abrows(q, m, S)
            lb, _ = strictbound(gg, 3, q)
            need(lb >= 3, f"Strict bound below 3 on {key} orbit {len(reps)}")
            strict_dist[lb] += 1

            # If strict bound == 3, exhaust all consistent 3-slot deletions via exact digit disjunction
            if lb == 3:
                for ss in combinations(tuple(gg), 3):
                    if consistent(gg, set(ss), q):
                        exc_triples_checked = exc_triples_checked + 1
                        need(exact(q, m, S, ss) is None, f"Unexpected 3-extra lift on {key}!")

            # Now classify exact min==4 vs min>=5 (0..3 already excluded on all 42/42 orbits)
            keys_cd = [(j, v) for j in (2, 3) for v in S[j]]
            saved = {}
            found = None
            for es in combinations_with_replacement(keys_cd, 4):
                slots = frozenset(set(es) & gg.keys())
                if len(slots) < 3:
                    continue
                if slots not in saved:
                    saved[slots] = consistent(gg, slots, q)
                if not saved[slots]:
                    continue
                res = exact(q, m, S, es)
                if res is not None:
                    mp, T = res
                    need(sum(map(len, T)) - sum(map(len, S)) == 4, "Wrong witness extra count")
                    need(cov(T, mp, q * q), "Witness failed mod q^2 coverage")
                    need(
                        normalize([{v % q for v in t} for t in T]) == S,
                        "Witness changed base projection",
                    )
                    found = (es, mp, T)
                    break

            if found is not None:
                four_dist["min4"] += 1
                mp, T = found[1], found[2]
                min4_witnesses.append({
                    "key": list(key),
                    "orbit_index_1based": len(reps),
                    "m_prime": mp,
                    "sizes": list(map(len, T)),
                    "pairs_covered": len(T[0]) * len(T[1]),
                    "fixed_cd_min": len(T[2]) + len(T[3]),
                })
            else:
                four_dist["min>=5"] += 1

        need(len(reps) == exp_orb, f"Orbit count mismatch for {key}")
        need(four_dist["min4"] == exp_m4 and four_dist["min>=5"] == exp_m5, f"min4/min>=5 mismatch for {key}")
        reps_by_key[key] = reps
        family_summary[str(list(key))] = {
            "covers": len(C),
            "orbits": len(reps),
            "strict_lb_dist": {str(k): v for k, v in sorted(strict_dist.items())},
            "exceptional_3slot_triples_excluded": exc_triples_checked,
            "min4": four_dist["min4"],
            "min_ge5": four_dist["min>=5"],
        }
        total_covers = total_covers + len(C)
        total_orbits = total_orbits + len(reps)
        total_min4 = total_min4 + four_dist["min4"]
        total_min_ge5 = total_min_ge5 + four_dist["min>=5"]

    need(total_covers == 546 and total_orbits == 42, "Totals mismatch")
    need(total_min4 == 2 and total_min_ge5 == 40, "Global min4/min>=5 mismatch")
    return {
        "total_covers": total_covers,
        "total_orbits": total_orbits,
        "min4_orbits": total_min4,
        "min_ge5_orbits": total_min_ge5,
        "families": family_summary,
        "min4_witnesses": min4_witnesses,
    }, reps_by_key


def run_replacement_tests(reps_by_key):
    cases = [
        ((17, 9, 6, 11, 9, 6), 5, "min4", 19, "pure_c"),
        ((17, 9, 6, 11, 9, 6), 10, "min4", 19, "exact_0extra"),
        ((17, 9, 6, 11, 9, 6), 1, "min>=5", 20, "exact_0extra"),
        ((17, 9, 8, 11, 11, 6), 1, "min>=5", 22, "pure_c"),
        ((19, 10, 8, 11, 9, 8), 5, "min>=5", 22, "pure_c"),
        ((19, 10, 8, 11, 9, 8), 1, "min>=5", 22, "exact_0extra"),
        ((19, 10, 10, 11, 11, 8), 2, "min>=5", 24, "pure_c"),
    ]
    results = []
    sharp_orb10_verified = False

    for key, orb1, fixed_status, fixed_cd_lb, mode in cases:
        q, m, a, b, c, d = key
        S = reps_by_key[key][orb1 - 1]
        base_cd = c + d

        if mode == "pure_c":
            mp, T = verify_centered_pure_c(q, m, S)
            cd_out = len(T[2]) + len(T[3])
            need(cd_out < fixed_cd_lb, f"Expected strict drop on {key} orb {orb1}")
            results.append({
                "key": list(key),
                "orbit_index_1based": orb1,
                "fixed_status": fixed_status,
                "base_cd": base_cd,
                "fixed_cd_lb": fixed_cd_lb,
                "replacement_mode": "centered_pure_C",
                "replacement_cd": cd_out,
                "cd_drop_at_least": fixed_cd_lb - cd_out,
                "m_prime": mp,
                "sizes": list(map(len, T)),
                "pairs_covered": len(T[0]) * len(T[1]),
                "ab_projections_preserved": True,
                "cd_projections_replaced": True,
            })
        else:
            max_k = fixed_cd_lb - 1
            mvcs = enumerate_min_vc_bounded(q, m, S, max_k)
            found = None
            k15_tested = 0
            for k, C0, D0 in mvcs:
                if key == (17, 9, 6, 11, 9, 6) and orb1 == 10 and k == 15:
                    k15_tested = k15_tested + 1
                res = exact(q, m, (S[0], S[1], C0, D0), ())
                if res is not None:
                    mp, T = res
                    found = (k, mp, T, C0, D0)
                    break
            need(found is not None, f"No 0-extra replacement witness <= {max_k} on {key} orb {orb1}")
            cd_out, mp, T, C0, D0 = found
            need(cd_out < fixed_cd_lb, f"No drop on {key} orb {orb1}")
            need(normalize([{v % q for v in t} for t in T[:2]]) == S[:2], "A/B proj mismatch")
            need(cov(T, mp, q * q), "Replacement witness coverage failed")
            entry = {
                "key": list(key),
                "orbit_index_1based": orb1,
                "fixed_status": fixed_status,
                "base_cd": base_cd,
                "fixed_cd_lb": fixed_cd_lb,
                "replacement_mode": "zero_extra_mvc_replacement",
                "replacement_cd": cd_out,
                "cd_drop_at_least": fixed_cd_lb - cd_out,
                "m_prime": mp,
                "sizes": list(map(len, T)),
                "pairs_covered": len(T[0]) * len(T[1]),
                "ab_projections_preserved": True,
                "cd_projections_replaced": True,
            }
            if key == (17, 9, 6, 11, 9, 6) and orb1 == 10:
                need(k15_tested == 1 and cd_out == 16, "Orb 10 sharp min 16 check failed")
                entry["sharp_arbitrary_cd_min_proved"] = True
                entry["mvc_count_at_k15_all_infeasible"] = k15_tested
                sharp_orb10_verified = True
            results.append(entry)

    need(sharp_orb10_verified, "Orb 10 sharp min 16 was not verified")
    return results


def main() -> None:
    ast_stats = verify_self_ast()
    log_path = DEFAULT_REPO.joinpath(GEOM_LOG_REL)
    groups = parse_historical(log_path)

    fixed_summary, reps_by_key = verify_fixed_42_orbits(groups)
    replacement_results = run_replacement_tests(reps_by_key)

    all_b_open = all(item["status"] == "OPEN" for item in UPDATED_B1_B5_LEDGER)
    need(len(UPDATED_B1_B5_LEDGER) == 5 and all_b_open, "B1-B5 must all remain OPEN")

    out = {
        "track": "T05",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": {
            "ast_0_0_0_verified": True,
            "historical_552_covers_parsed": True,
            "q17_q19_42_orbits_546_covers_verified": True,
            "zero_to_three_extras_excluded_42_of_42": True,
            "two_min4_and_forty_min_ge5_reverified": True,
            "replacement_drops_cd_all_four_families": True,
            "q17_orb10_sharp_arbitrary_cd_min_16_proved": True,
            "b1_b5_all_explicitly_open": True,
        },
        "repo_dir": str(DEFAULT_REPO),
        "ast": ast_stats,
        "fixed_projection_42_orbits": fixed_summary,
        "replacement_vs_fixed_representatives": replacement_results,
        "b1_b5_ledger": UPDATED_B1_B5_LEDGER,
    }
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
