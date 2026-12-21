"""Self-contained, zero-hardcoded-path library for noncube & occupancy verification.

Includes strict duplicate-JSON-key rejection, integrated census-header and
7th-power infinite-tail guards, full 144x144 (20,736-point) grid builder,
exact O(N) linear-time split maximizer, exhaustive brute-force verifier, and
zero-rounding exact fractions.Fraction checker.
"""
import json
from fractions import Fraction as F
from itertools import accumulate
from math import gcd, lcm
from operator import index
from pathlib import Path

import numpy as np

INT64_MAX = (1 << 63) - 1
EXPECTED_PAIRS = 576

GRID_X, GRID_Y = np.meshgrid(
    np.arange(144, dtype=np.int64), np.arange(144, dtype=np.int64), indexing="ij"
)
assert GRID_X.size == 20736 and GRID_Y.size == 20736


def _no_duplicate_keys_hook(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
        obj[k] = v
    return obj


def strict_json_loads(text):
    """Parse JSON while strictly rejecting any duplicate object keys."""
    return json.loads(text, object_pairs_hook=_no_duplicate_keys_hook)


def strict_json_load(path):
    """Read and parse a JSON file with strict duplicate-key rejection."""
    return strict_json_loads(Path(path).read_text())


def projected(t):
    g, a, b = t
    h = gcd(g, 36 * (a + 2 * b))
    return h, a % h, b % h


def guard_census_header(d, fb, height=600_000):
    """Validate census header, tail keys, 7th-power guards, orders, and extra primes.

    Raises ValueError on any integrity violation before row pricing.
    """
    if not isinstance(d, dict):
        raise ValueError("census payload must be a JSON object")
    for req in ("thresholds", "orders", "extra", "n_orders", "n_mixed_orders", "n_extra"):
        if req not in d:
            raise ValueError(f"missing required census key: {req!r}")

    divs = {2**a * 3**b for a in range(5) for b in range(3)}
    expected = {(1, 1)} | {(2, g) for g in divs if g > 1}
    expected |= {(0, g) for g in divs if g % 16 == 0 or g % 9 == 0}

    keys = set()
    for row in d["thresholds"]:
        if len(row) != 4:
            raise ValueError(f"invalid threshold row length: {row!r}")
        b, g, u, v = row
        if not all(type(x) is int for x in (b, g, u, v)):
            raise ValueError(f"non-integer threshold entry: {row!r}")
        if (b, g) in keys or (b, g) not in expected or min(u, v) <= 0:
            raise ValueError("invalid/duplicate tail key or nonpositive threshold")
        keys.add((b, g))
        if b == 0:
            valid = (height + 1) * u >= v
        else:
            valid = g * (height + 1) ** 6 * u**7 >= v**7
        if not valid:
            raise ValueError(f"tail cap fails sufficient infinite-order guard for {(b, g)}")
    if keys != expected:
        raise ValueError(f"missing tail keys: {sorted(expected - keys)}")

    orders = {}
    for row in d["orders"]:
        if len(row) != 3:
            raise ValueError(f"invalid order row length: {row!r}")
        e, b, g = row
        if not all(type(x) is int for x in (e, b, g)):
            raise ValueError(f"non-integer order entry: {row!r}")
        m = e
        while m > 0 and m % 2 == 0:
            m //= 2
        while m > 0 and m % 3 == 0:
            m //= 3
        expected_b = 0 if m == 1 else (1 if g == 1 else 2)
        if not 40000 < e <= height or e in orders or g != gcd(e, 144) or b != expected_b:
            raise ValueError(f"invalid/duplicate above-tail order row: {row!r}")
        orders[e] = (b, g)

    if d["n_orders"] != len(orders) or d["n_mixed_orders"] != sum(b == 2 for b, _ in orders.values()):
        raise ValueError("order count mismatch")

    seen = set(fb.rows) | set(fb.known_extra)
    if d["n_extra"] != len(d["extra"]):
        raise ValueError("extra count mismatch")
    for row in d["extra"]:
        if len(row) != 2:
            raise ValueError(f"invalid extra prime row length: {row!r}")
        p, e = row
        if not all(type(x) is int for x in (p, e)):
            raise ValueError(f"non-integer extra prime entry: {row!r}")
        if p in seen or e not in orders or p <= 3 or (p - 1) % e != 0:
            raise ValueError(f"invalid/duplicate extra prime row: {row!r}")
        seen.add(p)


def load_slice_rows(census_path, fb, height=600_000):
    """Load census JSON with strict duplicate-key rejection + guard_census_header."""
    d = strict_json_load(census_path)
    guard_census_header(d, fb, height=height)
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
    """Exact O(N) linear-time split maximizer."""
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
        while j and (scale - ai) * (b[j] - b[j - 1]) < scale * (c[r - j + 1] - c[r - j]):
            j -= 1
        k = r - j
        value = scale * (ai + b[j] + c[k]) - ai * b[j]
        best = max(best, (value, (i, j, k)))
    return best


def brute_force_max_split(W, n, scale):
    """Exhaustive brute-force maximization over all (i, j, n-i-j)."""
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


def build_grid_144(rep, t37, bank, fb, lifted_fn):
    """Rebuild the full 144x144 (20,736-point) torus mass grid from safe_cells + lifted."""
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
    """Compute exact (max_hit_per_u, denom) on the full 144x144 grid."""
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

    m = int(entry["slice_modulus"])
    assert m in (3, 4, 6, 12) or (144 % m == 0 and m > 0), f"Unsupported slice_modulus={m}"

    raw_labels = entry["slice_labels"]
    slice_labels = [tuple(int(v) for v in lbl) for lbl in raw_labels]
    assert len(slice_labels) == len(set(slice_labels)), "Duplicate slice_labels"

    ints = entry["slice_mass_integers"]
    assert len(ints) == len(slice_labels), "slice_mass_integers length != slice_labels length"
    assert all(type(v) is int for v in ints), "slice_mass_integers must all be exact Python ints"
    assert min(ints) >= 0, f"Negative slice mass integer: {min(ints)}"

    normalizer_sum = entry["normalizer_sum"]
    assert type(normalizer_sum) is int, "normalizer_sum must be exact Python int"
    assert normalizer_sum == sum(ints) > 0, "normalizer_sum != sum(slice_mass_integers) or <= 0"

    rx_grid = GRID_X % m
    ry_grid = GRID_Y % m
    actual_totals = {}
    for rx in range(m):
        for ry in range(m):
            mask = (rx_grid == rx) & (ry_grid == ry)
            ts = int(W_grid[mask].sum())
            if ts > 0:
                actual_totals[(rx, ry)] = ts

    assert set(slice_labels) == set(actual_totals.keys()), "Slice label mismatch"
    t_act = [actual_totals[lbl] for lbl in slice_labels]
    if "slice_base_totals" in entry:
        assert [int(v) for v in entry["slice_base_totals"]] == t_act, "slice_base_totals mismatch"

    D = lcm(*t_act)
    denom = D * normalizer_sum
    assert denom > 0
    scaled = [(D // t_s) * iw for t_s, iw in zip(t_act, ints)]

    pts_by_slice = []
    for rx, ry in slice_labels:
        mask = (rx_grid == rx) & (ry_grid == ry)
        pts_by_slice.append((GRID_X[mask], GRID_Y[mask], W_grid[mask]))

    max_hit = {}
    for u in forms:
        h, a, b = u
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
    """Apply exact ceiling rounding against D * totalw and build descending prefixes."""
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
    """Zero-rounding exact fractions.Fraction verification over all splits."""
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

    best_z = F(-1)
    best_sp = (0, 0, n_slice)
    j = n_slice
    for i, ai in enumerate(A_c):
        r = n_slice - i
        j = min(j, r)
        while j and (F(1) - ai) * (B_c[j] - B_c[j - 1]) < (C[r - j + 1] - C[r - j]):
            j -= 1
        k = r - j
        if j > 0:
            assert (F(1) - ai) * (B_c[j] - B_c[j - 1]) >= (C[r - j + 1] - C[r - j])
        if j < r:
            assert (F(1) - ai) * (B_c[j + 1] - B_c[j]) <= (C[r - j] - C[r - j - 1])
        z = ai + B_c[j] + C[k] - ai * B_c[j]
        if z > best_z:
            best_z = z
            best_sp = (i, j, k)
    return best_z, best_sp, F(1) - best_z
