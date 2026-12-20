"""Portable, standalone independent 144x144 (20,736-point) full-grid verifier
for noncube slice manifests (uniform / m=3 / m=4 / m=6 / m=12).

Zero hardcoded workspace or temporary paths.
Uses Miso's exact O(N) linear-time split maximizer for all 576 (rep, t37) pairs,
cross-checks the top 5 worst-scoring pairs against exhaustive brute-force, and
performs an exact fractions.Fraction zero-rounding check on the worst pair.
"""
import argparse
import json
import sys
import time
from fractions import Fraction as F
from itertools import accumulate
from math import gcd, lcm
from operator import index
from pathlib import Path

import numpy as np

INT64_MAX = (1 << 63) - 1
EXPECTED_PAIRS = 576

# Full 144x144 torus coordinate grid (20,736 points)
GRID_X, GRID_Y = np.meshgrid(
    np.arange(144, dtype=np.int64), np.arange(144, dtype=np.int64), indexing="ij"
)
assert GRID_X.size == 20736 and GRID_Y.size == 20736


def projected(t):
    g, a, b = t
    h = gcd(g, 36 * (a + 2 * b))
    return h, a % h, b % h


def _validate_prefix(source, n, scale=None):
    if len(source) < n + 1:
        raise ValueError("prefix vector too short")
    v = [index(x) for x in source[: n + 1]]
    if v[0] != 0:
        raise ValueError("prefix must start at zero")
    prev = None
    for left, right in zip(v, v[1:]):
        step = right - left
        if step < 0 or (prev is not None and step > prev):
            raise ValueError("increments must be nonnegative and descending")
        prev = step
    return v if scale is None else [min(x, scale) for x in v]


def max_split_linear(prefixes, n, scale):
    """Exact O(N) linear-time split maximizer (Miso split_linear oracle).

    Objective numerator: scale * (a + b + c) - a * b, with a and b clipped to scale.
    Denominator: scale ** 2.
    Returns (max_integer_numerator, lexicographically_greatest_split (i, j, k)).
    """
    n, scale = index(n), index(scale)
    if n < 0 or scale <= 0:
        raise ValueError("invalid budget or scale")
    raw_a, raw_b, raw_c = prefixes
    a = _validate_prefix(raw_a, n, scale)
    b = _validate_prefix(raw_b, n, scale)
    c = _validate_prefix(raw_c, n)
    best = (-1, ())
    j = n
    for i, ai in enumerate(a):
        r = n - i
        j = min(j, r)
        # F_i(j) - F_i(j-1), keeping j rightmost on a tie.
        while j and (scale - ai) * (b[j] - b[j - 1]) < scale * (c[r - j + 1] - c[r - j]):
            j -= 1
        k = r - j
        value = scale * (ai + b[j] + c[k]) - ai * b[j]
        best = max(best, (value, (i, j, k)))
    return best


def brute_force_max_split(W, n, scale):
    """Exhaustive brute-force maximization over all (i, j, n-i-j) with i, j >= 0, i+j <= n."""
    W_top = [sorted(grp, reverse=True)[:n] for grp in W]
    A = [0, *accumulate(W_top[0])]
    B = [0, *accumulate(W_top[1])]
    C = [0, *accumulate(W_top[2])]

    max_prefix = max(A[-1], B[-1], C[-1])
    worst_expr = scale * scale + scale * C[-1]

    if max_prefix <= INT64_MAX and worst_expr <= INT64_MAX:
        A_arr = np.minimum(np.array(A, dtype=np.int64), scale)
        B_arr = np.minimum(np.array(B, dtype=np.int64), scale)
        C_arr = np.array(C, dtype=np.int64)
        S_i64 = np.int64(scale)
        S_C_rev = S_i64 * C_arr[::-1]
        best_z = -1
        best_sp = (0, 0, n)
        for j in range(n + 1):
            r = n - j
            b = B_arr[j]
            if b == S_i64:
                val = int(S_i64 * S_i64 + S_C_rev[j])
                if val > best_z:
                    best_z = val
                    best_sp = (0, j, r)
            else:
                z_all = b * S_i64 + (S_i64 - b) * A_arr[: r + 1] + S_C_rev[j:]
                idx = int(np.argmax(z_all))
                val = int(z_all[idx])
                if val > best_z:
                    best_z = val
                    best_sp = (idx, j, r - idx)
        bi, bj, bk = best_sp
        a_bi = min(scale, A[bi])
        b_bj = min(scale, B[bj])
        z_py = scale * (a_bi + b_bj + C[bk]) - a_bi * b_bj
        assert z_py == best_z, f"int64 mismatch: {z_py} vs {best_z}"
        return best_z, best_sp
    else:
        A_c = [min(scale, v) for v in A]
        B_c = [min(scale, v) for v in B]
        best_z = -1
        best_sp = (0, 0, n)
        for j in range(n + 1):
            r = n - j
            b = B_c[j]
            sb = scale - b
            bs = b * scale
            for i in range(r + 1):
                val = bs + sb * A_c[i] + scale * C[r - i]
                if val > best_z:
                    best_z = val
                    best_sp = (i, j, r - i)
        return best_z, best_sp


def load_slice_rows(census_path, fb):
    d = json.loads(Path(census_path).read_text())
    thresholds = {(int(b), int(g)): F(int(num), int(den)) for b, g, num, den in d["thresholds"]}
    extra = tuple((int(p), int(e)) for p, e in d["extra"])
    rows = [[], [], []]
    for p, e, grp, t0, c0, _ in fb.finite_profiles(extra):
        if p == 37:
            continue
        u = projected(fb.profile(p, e))
        rows[grp].append((u, c0 * F(u[0], t0[0])))
    tails = [[], [], []]
    for (grp, g), c in sorted(thresholds.items()):
        for u in sorted(set(map(projected, fb.primitive_type(g)))):
            tails[grp].append((u, u[0] * c))
    return rows, tails, d


def build_grid_144(rep, t37, bank, fb, lifted_fn):
    """Explicitly rebuild the full 144x144 (20,736-point) torus mass grid
    directly from safe_cells + lifted (no quotient Q shortcut).
    """
    w = lifted_fn(bank, rep)
    cells = fb.safe_cells(False, rep)
    assert len(w) == len(cells), f"len(w)={len(w)} != len(cells)={len(cells)} for rep={rep}"
    W_grid = np.zeros((144, 144), dtype=np.int64)
    seen = set()
    total_raw = 0
    for (cx, cy), wv in zip(cells, w):
        wv = int(wv)
        assert wv >= 0, f"Negative weight {wv} for rep={rep}"
        total_raw += wv
        pts = [((cx + 12 * z) % 144, (cy + 24 * z) % 144) for z in range(3)]
        for pt in pts:
            assert pt not in seen, f"Duplicate lifted point {pt} for rep={rep}"
            seen.add(pt)
        hits = [((px + 26 * py) % 36) == t37 for px, py in pts]
        removed = sum(hits)
        mult = 2 if removed == 0 else 3
        for (px, py), is_hit in zip(pts, hits):
            if not is_hit:
                W_grid[px, py] += mult * wv

    total_mass = int(W_grid.sum())
    assert total_mass > 0, f"Empty mass grid for rep={rep}, t37={t37}"
    assert total_mass <= 6 * total_raw, f"Mass bound violated: {total_mass} > {6 * total_raw}"
    return W_grid, total_mass


def slice_hits_and_denom(W_grid, total_mass, entry, forms):
    """Compute exact (max_hit_per_u, denom) directly on the full 144x144 grid
    for either uniform weighting or slice_modulus (m=3/4/6/12) reweighting.
    """
    mode = entry.get("mode", "uniform_base")
    is_uniform = mode in ("uniform", "uniform_base") and "slice_mass_integers" not in entry

    if is_uniform:
        nz = W_grid > 0
        xs = GRID_X[nz]
        ys = GRID_Y[nz]
        ws = W_grid[nz]
        max_hit = {}
        for u in forms:
            h, a, b = u
            tags = (a * xs + b * ys) % h
            bc = np.zeros(h, dtype=np.int64)
            np.add.at(bc, tags, ws)
            max_hit[u] = int(bc.max())
        return max_hit, total_mass

    # Reweighted slice mode (m=3 / m=4 / m=6 / m=12 / any divisor of 144)
    m = int(entry["slice_modulus"])
    assert m in (3, 4, 6, 12) or (144 % m == 0 and m > 0), f"Unsupported slice_modulus={m}"

    raw_labels = entry["slice_labels"]
    slice_labels = [tuple(int(v) for v in lbl) for lbl in raw_labels]
    assert len(slice_labels) == len(set(slice_labels)), f"Duplicate slice_labels in {entry.get('rep')}, t37={entry.get('t37')}"

    ints = entry["slice_mass_integers"]
    assert len(ints) == len(slice_labels), "slice_mass_integers length != slice_labels length"
    assert all(type(v) is int for v in ints), "slice_mass_integers must all be exact Python ints"
    assert min(ints) >= 0, f"Negative slice mass integer: {min(ints)}"

    normalizer_sum = entry["normalizer_sum"]
    assert type(normalizer_sum) is int, "normalizer_sum must be exact Python int"
    assert normalizer_sum == sum(ints) > 0, (
        f"normalizer_sum={normalizer_sum} != sum(slice_mass_integers)={sum(ints)} or <= 0"
    )

    # Build slice masks on the full 144x144 grid
    rx_grid = GRID_X % m
    ry_grid = GRID_Y % m
    actual_totals = {}
    for rx in range(m):
        for ry in range(m):
            mask = (rx_grid == rx) & (ry_grid == ry)
            ts = int(W_grid[mask].sum())
            if ts > 0:
                actual_totals[(rx, ry)] = ts

    # Exact slice-label matching against active slices of the rebuilt 144x144 grid
    assert set(slice_labels) == set(actual_totals.keys()), (
        f"Slice label mismatch: manifest={sorted(slice_labels)} vs grid={sorted(actual_totals.keys())}"
    )

    t_act = [actual_totals[lbl] for lbl in slice_labels]
    if "slice_base_totals" in entry:
        base_totals = [int(v) for v in entry["slice_base_totals"]]
        assert base_totals == t_act, f"slice_base_totals mismatch for rep={entry.get('rep')}, t37={entry.get('t37')}"

    # Exact integer scaling: D * totalw
    D = lcm(*t_act)
    totalw = normalizer_sum
    denom = D * totalw
    assert denom > 0
    scaled = [(D // t_s) * iw for t_s, iw in zip(t_act, ints)]

    # Extract per-slice point lists directly from the full 144x144 grid
    pts_by_slice = []
    for rx, ry in slice_labels:
        mask = (rx_grid == rx) & (ry_grid == ry)
        pts_by_slice.append((GRID_X[mask], GRID_Y[mask], W_grid[mask]))

    max_hit = {}
    for u in forms:
        h, a, b = u
        # Accumulate exact Python arbitrary-precision integers per residue bucket
        bucket_vals = [0] * h
        for (xs, ys, ws), sc in zip(pts_by_slice, scaled):
            if sc == 0:
                continue
            tags = (a * xs + b * ys) % h
            bc = np.zeros(h, dtype=np.int64)
            np.add.at(bc, tags, ws)
            for r, cnt in enumerate(bc.tolist()):
                if cnt:
                    bucket_vals[r] += cnt * sc
        max_hit[u] = max(bucket_vals)

    return max_hit, denom


def build_group_weights_and_prefixes(srows, stails, max_hit, denom, n_slice, scale):
    """Apply exact ceiling rounding against D * totalw and build sorted descending prefixes."""
    def cap(u, c):
        num = c.numerator * max_hit[u] * scale
        den = c.denominator * denom
        return -(-num // den)

    groups = []
    prefixes = []
    for rr, tt in zip(srows, stails):
        far = max(cap(u, c) for u, c in tt)
        lst = [cap(u, c) for u, c in rr] + [far] * n_slice
        lst_top = sorted(lst, reverse=True)[:n_slice]
        groups.append(lst_top)
        prefixes.append([0, *accumulate(lst_top)])
    return groups, prefixes


def exact_fraction_check(srows, stails, max_hit, denom, n_slice):
    """Zero-rounding exact fractions.Fraction verification over all splits (i, j, n-i-j)."""
    def rcap(u, c):
        return F(max_hit[u], denom) * c

    W_frac = []
    for rr, tt in zip(srows, stails):
        far = max(rcap(u, c) for u, c in tt)
        lst = sorted([rcap(u, c) for u, c in rr] + [far] * n_slice, reverse=True)[:n_slice]
        W_frac.append(lst)

    A = [F(0), *accumulate(W_frac[0])]
    B = [F(0), *accumulate(W_frac[1])]
    C = [F(0), *accumulate(W_frac[2])]
    A_c = [min(F(1), v) for v in A]
    B_c = [min(F(1), v) for v in B]

    # Exact linear-time concavity sweep in exact Fraction arithmetic (verified at slope transition)
    best_z = F(-1)
    best_sp = (0, 0, n_slice)
    j = n_slice
    for i, ai in enumerate(A_c):
        r = n_slice - i
        j = min(j, r)
        while j and (F(1) - ai) * (B_c[j] - B_c[j - 1]) < (C[r - j + 1] - C[r - j]):
            j -= 1
        k = r - j
        # Verify discrete-concavity optimality condition for fixed i at this j
        if j > 0:
            lhs = (F(1) - ai) * (B_c[j] - B_c[j - 1])
            rhs = C[r - j + 1] - C[r - j]
            assert lhs >= rhs, f"Concavity check failed (left) at i={i}, j={j}"
        if j < r:
            lhs = (F(1) - ai) * (B_c[j + 1] - B_c[j])
            rhs = C[r - j] - C[r - j - 1]
            assert lhs <= rhs, f"Concavity check failed (right) at i={i}, j={j}"
        z = ai + B_c[j] + C[k] - ai * B_c[j]
        if z > best_z:
            best_z = z
            best_sp = (i, j, k)
    return best_z, best_sp, F(1) - best_z


def main():
    parser = argparse.ArgumentParser(
        description="Portable standalone 144x144 (20,736-point) noncube slice manifest verifier."
    )
    parser.add_argument("--mod144", required=True, help="Path to replay/mod144 directory")
    parser.add_argument("--census", required=True, help="Path to census JSON file")
    parser.add_argument("--manifest", required=True, help="Path to manifest JSON file")
    args = parser.parse_args()

    t_start = time.time()
    mod144_dir = Path(args.mod144).resolve()
    census_path = Path(args.census).resolve()
    manifest_path = Path(args.manifest).resolve()

    sys.path.insert(0, str(mod144_dir))
    import frontier_base as fb
    from noncube_lift import lifted as lifted_fn, prior as prior_fn

    manifest = json.loads(manifest_path.read_text())
    S = int(manifest.get("S", 10**9))
    S2 = S * S
    N_slice = int(manifest["N_slice"])
    entries = manifest["entries"]

    print("=" * 72, flush=True)
    print("STANDALONE FULL-GRID (144x144 = 20,736 pts) NONCUBE MANIFEST VERIFIER", flush=True)
    print(f"  mod144   : {mod144_dir}", flush=True)
    print(f"  census   : {census_path}", flush=True)
    print(f"  manifest : {manifest_path}", flush=True)
    print(f"  N_slice  : {N_slice} (LB = {N_slice + 1}) | S = {S} | S^2 = {S2}", flush=True)
    print("=" * 72, flush=True)

    # Strict phase completeness & uniqueness checks
    assert len(entries) == EXPECTED_PAIRS, f"Expected {EXPECTED_PAIRS} entries, got {len(entries)}"
    entry_map = {}
    for idx, ent in enumerate(entries):
        key = (tuple(int(x) for x in ent["rep"]), int(ent["t37"]))
        assert key not in entry_map, f"Duplicate phase {key} at entry index {idx}"
        entry_map[key] = ent

    reps = fb.orbit_reps(False)
    assert len(reps) == 48, f"Expected 48 orbit reps, got {len(reps)}"
    expected_keys = {(tuple(rep), t37) for rep in reps for t37 in range(12)}
    assert set(entry_map.keys()) == expected_keys, (
        f"Phase set mismatch: missing={len(expected_keys - set(entry_map))}, "
        f"extra={len(set(entry_map) - expected_keys)}"
    )

    bank = prior_fn()
    srows, stails, _ = load_slice_rows(census_path, fb)
    all_forms = {u for grp in srows + stails for u, _ in grp}
    print(f"Loaded {len(all_forms)} unique projected forms; verified 576/576 unique phases.", flush=True)

    t_loop = time.time()
    all_results = []
    mode_counts = {}
    manifest_charge_mismatches = 0
    manifest_split_mismatches = 0

    for idx, rep in enumerate(reps):
        rep_t = tuple(rep)
        for t37 in range(12):
            ent = entry_map[(rep_t, t37)]
            mode = ent.get("mode", "uniform_base")
            mode_counts[mode] = mode_counts.get(mode, 0) + 1

            W_grid, total_mass = build_grid_144(rep_t, t37, bank, fb, lifted_fn)
            max_hit, denom = slice_hits_and_denom(W_grid, total_mass, ent, all_forms)
            groups, prefixes = build_group_weights_and_prefixes(srows, stails, max_hit, denom, N_slice, S)

            z, sp = max_split_linear(prefixes, N_slice, S)
            assert z < S2, f"FAIL: charge >= S^2 at rep={rep_t}, t37={t37}, mode={mode}: z={z} >= {S2}, split={sp}"

            if "charge_num" in ent and int(ent["charge_num"]) != z:
                manifest_charge_mismatches += 1
            if "split" in ent and tuple(int(v) for v in ent["split"]) != sp:
                manifest_split_mismatches += 1

            all_results.append((z, rep_t, t37, mode, sp, max_hit, denom, groups))

        if (idx + 1) % 8 == 0:
            cur_worst = max(all_results, key=lambda r: r[0])
            print(
                f"  progress: {(idx + 1) * 12}/576 ({time.time() - t_loop:.1f}s) | "
                f"worst={cur_worst[0]} at rep={cur_worst[1]} t37={cur_worst[2]} ({cur_worst[3]})",
                flush=True,
            )

    all_results.sort(key=lambda r: r[0], reverse=True)
    worst = all_results[0]
    top5 = all_results[:5]

    print(f"\n[ALL 576/576 PHASES] O(N) linear-time split maximizer: PASS (charge < S^2)", flush=True)
    print(f"  Modes: {mode_counts}", flush=True)
    print(
        f"  Manifest exact-match check: charge_mismatches={manifest_charge_mismatches}, "
        f"split_mismatches={manifest_split_mismatches}",
        flush=True,
    )

    # Brute-force cross-check on top 5 worst-scoring pairs
    print("\n[BRUTE-FORCE CROSS-CHECK] Top 5 worst-scoring pairs:", flush=True)
    t_bf = time.time()
    bf_all_match = True
    for rank, (z_lin, rep_t, t37, mode, sp_lin, _, _, groups) in enumerate(top5, start=1):
        z_bf, sp_bf = brute_force_max_split(groups, N_slice, S)
        match = (z_bf == z_lin)
        bf_all_match = bf_all_match and match
        print(
            f"  #{rank}: rep={rep_t} t37={t37} mode={mode} | "
            f"lin={z_lin} sp={sp_lin} | bf={z_bf} sp={sp_bf} | match={match}",
            flush=True,
        )
        assert match, f"Brute-force mismatch at rank #{rank} ({rep_t}, {t37}): lin={z_lin} != bf={z_bf}"
    print(f"  Brute-force cross-check: 5/5 EXACT MATCH ({time.time() - t_bf:.2f}s)", flush=True)

    # Exact fractions.Fraction zero-rounding check on the worst pair
    wz, wrep, wt37, wmode, wsp, wmax_hit, wdenom, _ = worst
    print(f"\n[EXACT FRACTION CHECK] Worst pair rep={wrep} t37={wt37} mode={wmode}:", flush=True)
    t_ex = time.time()
    z_ex, sp_ex, margin_ex = exact_fraction_check(srows, stails, wmax_hit, wdenom, N_slice)
    z_int_frac = F(wz, S2)
    assert z_ex <= z_int_frac < F(1), (
        f"Exact Fraction check failed: z_ex={float(z_ex)}, z_int/S^2={float(z_int_frac)}"
    )
    print(f"  exact_split         = {sp_ex} (linear_split={wsp})", flush=True)
    print(f"  worst_int_charge    = {wz} / {S2}", flush=True)
    print(f"  int_margin          = {S2 - wz} / {S2} ({(S2 - wz) / S2:.12e})", flush=True)
    print(f"  Z_exact (float)     = {float(z_ex):.15f}", flush=True)
    print(f"  Z_int/S^2 (float)   = {float(z_int_frac):.15f}", flush=True)
    print(f"  rounding_gap        = {float(z_int_frac - z_ex):.12e}", flush=True)
    print(f"  exact_margin_float  = {float(margin_ex):.12e}", flush=True)
    print(f"  exact_margin_frac   = {margin_ex.numerator}/{margin_ex.denominator} "
          f"(digits: num={len(str(margin_ex.numerator))}, den={len(str(margin_ex.denominator))})", flush=True)
    print(f"  exact check time    = {time.time() - t_ex:.2f}s", flush=True)

    total_time = time.time() - t_start
    print("\n" + "=" * 72, flush=True)
    print(f"VERDICT: PASS | N_slice={N_slice} -> LB={N_slice + 1} | runtime={total_time:.2f}s", flush=True)
    print("=" * 72, flush=True)


if __name__ == "__main__":
    main()
