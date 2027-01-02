#!/usr/bin/env python3
"""Wave 76 Track 6: Hardened Per-Key Mod-q^2 Hensel Lifting Certificate
+ Explicit Inverse-Image Lift & Cardinality-Inflation Boundary Verifier.

Zero-float (AST 0/0/0), fail-closed, no affine gauge fixing, no orbit pruning.
Honors ERDOS_REPO_DIR (default: /tmp/repo_w76).
"""
import ast
import itertools
import os
import pathlib
import sys
from collections import Counter, defaultdict

DEFAULT_REPO_DIR = "/tmp/repo_w76"
SMALL_GEOM_REL = (
    "erdos-203/astra63-frontier/waves48-63-audit-notes/"
    "wave67/review/derived-h3/small_geometry.log"
)

# Exact per-key expectations:
# key = ((a, b, c, d), q, m)
# value = (covers, dilation_orbits, strict_inconsistent, double_inconsistent, branch_trials)
EXPECTED_KEYS = {
    ((4, 11, 7, 6), 13, 2): (6, 1, 0, 6, 384),
    ((6, 11, 9, 6), 17, 9): (120, 10, 120, 0, 0),
    ((8, 11, 11, 6), 17, 9): (120, 10, 120, 0, 0),
    ((8, 11, 9, 8), 19, 10): (153, 11, 153, 0, 0),
    ((10, 11, 11, 8), 19, 10): (153, 11, 153, 0, 0),
}
EXPECTED_TOTAL_COVERS = 552
EXPECTED_TOTAL_ORBITS = 43
EXPECTED_COMPLEMENT_REDUCED = 22
EXPECTED_STRICT_INCONSISTENT = 546
EXPECTED_DOUBLE_COVERS = 6
EXPECTED_BRANCH_TRIALS = 384


def linear_solve(rows, q, n):
    """Exact sparse incremental Gaussian elimination over F_q.

    Returns (consistent, rank, solution_vector_or_None).
    """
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


def rows_for(q, m, sets_tuple):
    """Build strict and doubly-covered linear equations mod q for a singleton lift."""
    A, B, C, D = sets_tuple
    index = {}
    for family, s in enumerate(sets_tuple):
        for x in s:
            index[family, x] = len(index)
    dm = len(index)
    strict_c = []
    strict_d = []
    both = []
    for x, y in itertools.product(A, B):
        u = x + y
        v = x + m * y
        cc = u % q
        dd = v % q
        opts = []
        if cc in C:
            opts.append(
                (
                    "C",
                    x,
                    y,
                    cc,
                    {index[0, x]: 1, index[1, y]: 1, index[2, cc]: -1},
                    -(u // q),
                )
            )
        if dd in D:
            opts.append(
                (
                    "D",
                    x,
                    y,
                    dd,
                    {index[0, x]: 1, index[1, y]: m, index[3, dd]: -1, dm: y},
                    -(v // q),
                )
            )
        if not opts:
            raise ValueError(f"Not a local cover mod {q} at pair ({x}, {y})")
        if len(opts) == 1:
            if opts[0][0] == "C":
                strict_c.append(opts[0])
            else:
                strict_d.append(opts[0])
        else:
            both.append(opts)
    return strict_c, strict_d, both, index, dm, dm + 1


def norm_dilate(sets_tuple, lam, q):
    return tuple(tuple(sorted((lam * x) % q for x in s)) for s in sets_tuple)


def complement_map(sets_tuple, q):
    def comp(s):
        return tuple(x for x in range(q) if x not in s)

    return (
        comp(sets_tuple[2]),
        tuple(sorted((-x) % q for x in sets_tuple[1])),
        comp(sets_tuple[0]),
        sets_tuple[3],
    )


def verify_cover_mod_Q(Ap, Bp, Cp, Dp, m_lift, Q):
    uncovered = []
    for x in Ap:
        for y in Bp:
            if (x + y) % Q not in Cp and (x + m_lift * y) % Q not in Dp:
                uncovered.append((x, y))
    return uncovered


def load_covers(source_path):
    if not source_path.is_file():
        raise FileNotFoundError(f"Missing small_geometry.log at {source_path}")
    cases = defaultdict(set)
    raw = 0
    for line in source_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("cover "):
            continue
        fields = line.split()
        if len(fields) != 11:
            raise ValueError(f"Malformed cover line: {line}")
        q, m, a, b, c, d, *masks = map(int, fields[1:])
        if len(masks) != 4 or any(mask < 0 or mask >= (1 << q) for mask in masks):
            raise ValueError(f"Invalid bitmasks for key ({(a, b, c, d)}, {q}, {m})")
        sets_tuple = tuple(
            tuple(i for i in range(q) if mask & (1 << i)) for mask in masks
        )
        if tuple(len(s) for s in sets_tuple) != (a, b, c, d):
            raise ValueError(f"Cardinality mismatch for key ({(a, b, c, d)}, {q}, {m})")
        if any(sum(s) % q != 0 for s in sets_tuple):
            raise ValueError(f"Centering failure for key ({(a, b, c, d)}, {q}, {m})")
        key = ((a, b, c, d), q, m)
        if sets_tuple in cases[key]:
            raise ValueError(f"Duplicate cover detected for key {key}: {sets_tuple}")
        cases[key].add(sets_tuple)
        raw += 1
    if raw != EXPECTED_TOTAL_COVERS:
        raise ValueError(f"Expected {EXPECTED_TOTAL_COVERS} covers, got {raw}")
    if set(cases.keys()) != set(EXPECTED_KEYS.keys()):
        raise ValueError(
            f"Parameter key mismatch: got {sorted(cases.keys())}, "
            f"expected {sorted(EXPECTED_KEYS.keys())}"
        )
    return cases, raw


def verify_all_552(cases):
    tot_orbits = 0
    tot_strict_inc = 0
    tot_double_inc = 0
    tot_branch_trials = 0
    orbit_rep_to_key = {}
    all_orbit_reps = set()

    print("=== PER-KEY FIXED-CARDINALITY MOD-q^2 HENSEL VERIFICATION ===")
    for key in sorted(EXPECTED_KEYS.keys(), key=lambda k: (k[1], k[2], k[0])):
        (a, b, c, d), q, m = key
        items = cases[key]
        exp_cov, exp_orb, exp_si, exp_di, exp_bt = EXPECTED_KEYS[key]
        if len(items) != exp_cov:
            raise ValueError(f"Key {key}: expected {exp_cov} covers, got {len(items)}")

        hist = Counter()
        orbit_reps = set()
        key_branch_trials = 0
        for S in sorted(items):
            orbit = {norm_dilate(S, lam, q) for lam in range(1, q)}
            if not orbit <= items:
                raise ValueError(f"Key {key}: dilation orbit incomplete for {S}")
            rep = min(orbit)
            orbit_reps.add(rep)
            orbit_rep_to_key[key, rep] = rep

            strict_c, strict_d, both, _idx, _dm, n = rows_for(q, m, S)
            strict_rows = [(e[4], e[5]) for e in strict_c] + [
                (e[4], e[5]) for e in strict_d
            ]
            ok, _rank, _sol = linear_solve(strict_rows, q, n)
            if not ok:
                hist["strict_inconsistent"] += 1
                continue

            if len(both) > 6:
                raise ValueError(f"Key {key}: unbudgeted double pairs {len(both)}")
            viable = 0
            for choice in itertools.product(*both):
                key_branch_trials += 1
                ch_rows = [(e[4], e[5]) for e in choice]
                c_ok, _c_rank, _c_sol = linear_solve(strict_rows + ch_rows, q, n)
                if c_ok:
                    viable += 1
            if viable:
                raise ValueError(f"Key {key}: unexpected singleton lift found: {S}")
            hist["double_inconsistent"] += 1

        got_orb = len(orbit_reps)
        got_si = hist["strict_inconsistent"]
        got_di = hist["double_inconsistent"]
        if (got_orb, got_si, got_di, key_branch_trials) != (
            exp_orb,
            exp_si,
            exp_di,
            exp_bt,
        ):
            raise ValueError(
                f"Key {key}: mismatch got {(got_orb, got_si, got_di, key_branch_trials)} "
                f"vs expected {(exp_orb, exp_si, exp_di, exp_bt)}"
            )
        tot_orbits += got_orb
        tot_strict_inc += got_si
        tot_double_inc += got_di
        tot_branch_trials += key_branch_trials
        for rep in orbit_reps:
            all_orbit_reps.add((key, rep))

        print(
            f"  PASS key={key}: covers={len(items)}, orbits={got_orb}, "
            f"strict_inc={got_si}, double_inc={got_di}, branch_trials={key_branch_trials}"
        )

    # Complement-map bijection & complement-reduced orbit count
    comp_classes = set()
    visited = set()
    for key in sorted(EXPECTED_KEYS.keys(), key=lambda k: (k[1], k[2], k[0])):
        (a, b, c, d), q, m = key
        if (2 * m) % q != 1:
            for S in sorted(cases[key]):
                node = (key, min(norm_dilate(S, lam, q) for lam in range(1, q)))
                if node not in visited:
                    visited.add(node)
                    comp_classes.add(node)
            continue
        dest_key = ((q - c, b, q - a, d), q, m)
        if dest_key not in cases:
            raise ValueError(f"Missing complement destination key {dest_key}")
        image = {complement_map(S, q) for S in cases[key]}
        if image != cases[dest_key]:
            raise ValueError(f"Complement map not bijective: {key} -> {dest_key}")
        for S in sorted(cases[key]):
            node = (key, min(norm_dilate(S, lam, q) for lam in range(1, q)))
            if node in visited:
                continue
            comp_S = complement_map(S, q)
            comp_node = (
                dest_key,
                min(norm_dilate(comp_S, lam, q) for lam in range(1, q)),
            )
            visited.add(node)
            visited.add(comp_node)
            comp_classes.add(min(node, comp_node))

    if (
        tot_orbits != EXPECTED_TOTAL_ORBITS
        or tot_strict_inc != EXPECTED_STRICT_INCONSISTENT
        or tot_double_inc != EXPECTED_DOUBLE_COVERS
        or tot_branch_trials != EXPECTED_BRANCH_TRIALS
        or len(comp_classes) != EXPECTED_COMPLEMENT_REDUCED
    ):
        raise ValueError(
            "Aggregate mismatch: "
            f"orbits={tot_orbits}, strict_inc={tot_strict_inc}, "
            f"double_inc={tot_double_inc}, branch_trials={tot_branch_trials}, "
            f"comp_reduced={len(comp_classes)}"
        )

    print(
        f"PASS totals: covers={EXPECTED_TOTAL_COVERS}, orbits={tot_orbits}, "
        f"complement_reduced={len(comp_classes)}, strict_inc={tot_strict_inc}, "
        f"double_covers={tot_double_inc}, branch_trials={tot_branch_trials}"
    )


def verify_inverse_lift_and_boundary(cases):
    print("\n=== Q=13, M=2 UNRESTRICTED INVERSE-IMAGE LIFT & INFLATION BOUNDARY ===")
    key = ((4, 11, 7, 6), 13, 2)
    (a, b, c, d), q, m = key
    Q = q * q
    S = min(cases[key])

    # 1. Explicit unrestricted inverse-image lift mod 169
    lifted = tuple(
        frozenset(x + q * k for x in s for k in range(q)) for s in S
    )
    Ap, Bp, Cp, Dp = lifted
    sizes = tuple(len(s) for s in lifted)
    expected_sizes = (a * q, b * q, c * q, d * q)
    if sizes != expected_sizes or sizes != (52, 143, 91, 78):
        raise ValueError(f"Inverse-image size mismatch: {sizes}")
    uncov = verify_cover_mod_Q(Ap, Bp, Cp, Dp, m, Q)
    if uncov:
        raise ValueError(f"Inverse-image lift failed: {len(uncov)} uncovered pairs")
    print(
        f"  PASS unrestricted inverse-image lift mod {Q}: "
        f"sizes={sizes}, m'={m}, |A'xB'|={len(Ap)*len(Bp)}, uncovered=0"
    )

    # 2. Intermediate cardinality-inflation boundary on canonical representative S
    strict_c, strict_d, both, index, dm, n = rows_for(q, m, S)
    strict_rows = [(e[4], e[5]) for e in strict_c] + [(e[4], e[5]) for e in strict_d]
    A, B, C, D = S

    # 2a. Dropping 1 strict C equation (|C'| = 8) or 1 strict D equation (|D'| = 7)
    single_drop_c_found = 0
    for drop_idx in range(len(strict_c)):
        rem_c = [(e[4], e[5]) for i, e in enumerate(strict_c) if i != drop_idx]
        rem_d = [(e[4], e[5]) for e in strict_d]
        for choice in itertools.product(*both):
            ch = [(e[4], e[5]) for e in choice]
            ok, _r, _sol = linear_solve(rem_c + rem_d + ch, q, n)
            if ok:
                single_drop_c_found += 1

    single_drop_d_found = 0
    for drop_idx in range(len(strict_d)):
        rem_c = [(e[4], e[5]) for e in strict_c]
        rem_d = [(e[4], e[5]) for i, e in enumerate(strict_d) if i != drop_idx]
        for choice in itertools.product(*both):
            ch = [(e[4], e[5]) for e in choice]
            ok, _r, _sol = linear_solve(rem_c + rem_d + ch, q, n)
            if ok:
                single_drop_d_found += 1

    if single_drop_c_found != 0 or single_drop_d_found != 0:
        raise ValueError(
            f"Unexpected single-drop solution: C={single_drop_c_found}, D={single_drop_d_found}"
        )
    print(
        f"  PASS single-equation relaxation (|C'|=8 or |D'|=7): "
        f"drop_1_strict_C_feasible=0 (of {len(strict_c)*64}), "
        f"drop_1_strict_D_feasible=0 (of {len(strict_d)*64})"
    )

    # 2b. All 3^6 = 729 assignments of the 6 double pairs to {C, D, DROP} keeping 38 strict rows
    consistent_by_kept = Counter()
    strict_only_sol = None
    for modes in itertools.product((0, 1, 2), repeat=len(both)):
        ch = []
        kept = 0
        for i, md in enumerate(modes):
            if md < 2:
                kept += 1
                ch.append((both[i][md][4], both[i][md][5]))
        ok, _r, sol = linear_solve(strict_rows + ch, q, n)
        if ok:
            consistent_by_kept[kept] += 1
            if kept == 0:
                strict_only_sol = sol

    if dict(consistent_by_kept) != {0: 1} or strict_only_sol is None:
        raise ValueError(
            f"Unexpected 3^6 relaxation profile: {dict(consistent_by_kept)}"
        )

    # Construct and verify explicit C'-inflated and D'-inflated covers mod 169
    m_lift = (m + q * strict_only_sol[dm]) % Q
    A_s = frozenset((x + q * strict_only_sol[index[0, x]]) % Q for x in A)
    B_s = frozenset((y + q * strict_only_sol[index[1, y]]) % Q for y in B)
    C_s = frozenset((z + q * strict_only_sol[index[2, z]]) % Q for z in C)
    D_s = frozenset((z + q * strict_only_sol[index[3, z]]) % Q for z in D)
    uncov_s = verify_cover_mod_Q(A_s, B_s, C_s, D_s, m_lift, Q)
    if len(uncov_s) != 6:
        raise ValueError(f"Expected 6 uncovered pairs from strict-only lift, got {len(uncov_s)}")

    extra_c = frozenset((x + y) % Q for x, y in uncov_s)
    extra_d = frozenset((x + m_lift * y) % Q for x, y in uncov_s)
    if verify_cover_mod_Q(A_s, B_s, C_s | extra_c, D_s, m_lift, Q):
        raise ValueError("C'-inflated strict-only lift failed verification")
    if verify_cover_mod_Q(A_s, B_s, C_s, D_s | extra_d, m_lift, Q):
        raise ValueError("D'-inflated strict-only lift failed verification")

    print(
        f"  PASS 3^6 double-pair relaxation profile: {dict(consistent_by_kept)} "
        f"(keeping 1..6 double pairs is ALWAYS inconsistent)"
    )
    print(
        f"  PASS explicit C'-inflated cover mod {Q}: "
        f"sizes={(len(A_s), len(B_s), len(C_s | extra_c), len(D_s))}, "
        f"added_C={sorted(extra_c)}, m'={m_lift}, uncovered=0"
    )
    print(
        f"  PASS explicit D'-inflated cover mod {Q}: "
        f"sizes={(len(A_s), len(B_s), len(C_s), len(D_s | extra_d))}, "
        f"added_D={sorted(extra_d)}, m'={m_lift}, uncovered=0"
    )
    print(
        "  NOTE |A'| > 4 or |B'| > 11 alone (with |C'|=7, |D'|=6 singletons): "
        "0 lifts (any singleton section A'' subset A', B'' subset B' "
        "contradicts non-lifting on (4,11,7,6))"
    )


def main():
    repo_dir = pathlib.Path(os.environ.get("ERDOS_REPO_DIR", DEFAULT_REPO_DIR))
    source_path = repo_dir.joinpath(SMALL_GEOM_REL)
    cases, _raw = load_covers(source_path)
    verify_all_552(cases)
    verify_inverse_lift_and_boundary(cases)
    print("\nALL CHECKS PASSED (Wave 76 Track 6 fail-closed gate).")


if __name__ == "__main__":
    main()
