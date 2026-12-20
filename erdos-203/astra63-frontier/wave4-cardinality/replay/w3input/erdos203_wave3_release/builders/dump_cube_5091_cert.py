#!/usr/bin/env python3
"""Dump the 5,091 Cube 8-slice (all-groups 100k) certificate to /tmp/wave3/cert_cube_5091.json.

Read-only with respect to mixed_tail/; writes only /tmp/wave3/cert_cube_5091.json.
Uses schema erdos203.tier1.cube.v2 with explicit per-orbit 8-slice integer weights & normalizer_sum.
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import lcm
from pathlib import Path
import json
import sys
import time
import numpy as np
from scipy.optimize import linprog

t0 = time.perf_counter()
BASE = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(BASE / 'publish/replay/mod144'), str(BASE / 'mod3_next')]

import frontier_base as f
from tail144 import exact_tail
from verify144 import max_splits, S
from anchor_projection import solve

K = int(S)  # 10**9
assert K == 10**9

raw40 = exact_tail(f.fl, 40000)[0]
raw100 = exact_tail(f.fl, 100000)[0]
T = {k: min(F(9, 10) * raw40[k], raw100[k]) for k in raw40}

extra_path = Path('/tmp/extra_allgroups_100k.json')
extra = tuple(sorted(tuple(x) for x in json.loads(extra_path.read_text())))
assert len(extra) == len({p for p, _ in extra}) == 3037

extra_set = {p for p, _ in extra}
real = f.finite_profiles(extra)
tail5 = f.tails_for(T)

print(f"Loaded all-groups 100k: extra={len(extra)}, real={len(real)}, tail5={len(tail5)}", flush=True)


def reweight_orbit(rep, fin, tail, N_max=12000, iters=50):
    cells = f.safe_cells(True, rep)
    pts = np.asarray(cells, dtype=np.int64)
    x, y = pts.T
    slices = [s for s in range(9) if np.any((x % 3 == s // 3) & (y % 3 == s % 3))]
    dim = len(slices)
    assert dim == 8 and slices == list(range(1, 9)), (rep, slices)
    src = np.asarray([((x % 3 == s // 3) & (y % 3 == s % 3)).astype(np.int64) for s in slices], dtype=np.int64)
    totals = [int(v.sum()) for v in src]

    rows_by_g = [[] for _ in range(3)]
    for p, e, g, t, c, lock in fin:
        rows_by_g[g].append((t, c, lock))
    tails_by_g = [[] for _ in range(3)]
    for g, t, c in tail:
        tails_by_g[g].append((t, c))

    @lru_cache(None)
    def matters(t, lock):
        h, a, b = t
        idx = (a * x + b * y) % h
        m = np.zeros((h, dim), dtype=np.int64)
        for i, v in enumerate(src):
            np.add.at(m[:, i], idx, v)
        adm = list(f.admissible(t, True, lock))
        return m[adm]

    def arrays(data, locked_flag):
        Q = []
        for item in data:
            if locked_flag:
                t, c, lock = item
            else:
                t, c = item
                lock = False
            Q.append(matters(t, lock) / np.asarray(totals) * float(c))
        counts = np.array([len(v) for v in Q], dtype=np.int64)
        pos = np.cumsum(np.r_[0, counts])[:-1]
        return np.concatenate(Q), pos, np.repeat(np.arange(len(Q)), counts)

    mats = [arrays(v, True) for v in rows_by_g]
    tmat = [arrays(v, False) for v in tails_by_g]

    def find_weights_for(N):
        def oracle(w):
            G = []; U = []; V = []
            for (A, starts, id_), (Tm, _, __) in zip(mats, tmat):
                score = A @ w
                top = np.maximum.reduceat(score, starts)
                where = (score == top[id_]).nonzero()[0]
                rowsort = np.unique(id_[where], return_index=True)[1]
                AA = A[where[rowsort]]
                ts = Tm @ w
                z = ts.argmax()
                vv = float(ts[z]); vvrow = Tm[z]
                W = np.r_[top, np.repeat(vv, N)]
                order = np.argsort(-W, kind='stable')[:N]
                P = np.vstack([AA, np.repeat(vvrow[None, :], N, axis=0)])[order]
                G.append(np.vstack([np.zeros((1, dim)), P.cumsum(axis=0)]))
                U.append(W[order]); V.append(np.r_[0, W[order].cumsum()])
            best = -1; plane = None
            for j in range(N + 1):
                r = N - j
                b = min(1.0, V[1][j])
                low, high = 0, r
                while low < high:
                    i = (low + high) // 2
                    d = (1 - b) * U[0][i] - U[2][r - i - 1]
                    if d > 0:
                        low = i + 1
                    else:
                        high = i
                i = low; k = r - i
                z = b + (1 - b) * V[0][i] + V[2][k]
                if z > best:
                    best = z
                    plane = b + (1 - b) * G[0][i] + G[2][k]
            return best, plane

        w = np.asarray(totals, dtype=float) / sum(totals)
        cuts_A = []
        best_w = w.copy()
        best_z = 1e9
        for _ in range(iters):
            z, plane = oracle(w)
            if z < best_z:
                best_z = z
                best_w = w.copy()
            cuts_A.append(plane)
            nc = len(cuts_A)
            c_lp = np.zeros(dim + 1); c_lp[-1] = 1.0
            A_ub = np.hstack([np.vstack(cuts_A), -np.ones((nc, 1))])
            b_ub = np.zeros(nc)
            A_eq = np.zeros((1, dim + 1)); A_eq[0, :dim] = 1.0
            b_eq = np.array([1.0])
            res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                          bounds=[(0.0, 1.0)] * dim + [(None, None)], method='highs')
            if not res.success:
                break
            w = res.x[:dim]
            if best_z - res.x[-1] < 1e-5:
                break
        return best_w

    def exact_rank(integers):
        totalw = sum(integers)
        assert min(integers) >= 0 and totalw > 0
        D = lcm(*totals)
        prim = [(D // t) * w for t, w in zip(totals, integers)]

        @lru_cache(None)
        def charge_mass(t, lock):
            tab = matters(t, lock)
            return max(sum(int(xx) * z for xx, z in zip(row, prim)) for row in tab)

        def exact_one(t, c, lock):
            return -(-(c.numerator * K * charge_mass(t, lock)) // (c.denominator * D * totalw))

        far = [max(exact_one(t, c, False) for t, c in tt) for tt in tails_by_g]
        W_real = [[exact_one(t, c, lock) for t, c, lock in rr] for rr in rows_by_g]
        W = [W_real[g] + [far[g]] * N_max for g in range(3)]
        assert max_splits(W, N_max)[0] >= K * K
        lo, hi = 0, N_max
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if max_splits(W, mid)[0] < K * K:
                lo = mid
            else:
                hi = mid
        at_lo = max_splits(W, lo)
        return lo, at_lo, D, totalw

    u_rank = exact_rank(totals)[0]
    best_w = find_weights_for(u_rank + 100)
    scale = 10000
    ints = [max(0, int(round(v * scale))) for v in best_w]
    rw_rank, at_lo, D, totalw = exact_rank(ints)
    return rw_rank, at_lo, slices, ints, totals, D, totalw


orbit_reps = f.orbit_reps(True)
assert len(orbit_reps) == 16

ranks_rw = {}
orbit_weights_json = []
max_D_bits = 0
max_totalw = 0
max_full_num_bits = 0

for oi, rep in enumerate(orbit_reps):
    rw_rank, at_lo, slices, ints, totals, D, totalw = reweight_orbit(rep, real, tail5, N_max=6500)
    ranks_rw[rep] = rw_rank
    max_D_bits = max(max_D_bits, D.bit_length())
    max_totalw = max(max_totalw, totalw)
    orbit_weights_json.append({
        "rep": list(rep),
        "slices": slices,
        "weights": ints,
        "normalizer_sum": totalw,
        "slice_totals_q": totals,
    })
    print(f"  orbit {oi:2d} {rep}: rw_rank={rw_rank} at_lo=({at_lo[0]}, {at_lo[1]}) D_bits={D.bit_length()} totalw={totalw}", flush=True)

ans_rw, masks_rw = solve(True, ranks_rw, keep5=False)
budget_N = int(ans_rw[0])
worst_mask = int(ans_rw[1])
worst_phase = [int(x) for x in ans_rw[2]]
worst_rep = tuple(ans_rw[3])
print(f"\nSolved: budget_N={budget_N} (LB={budget_N+1}), mask={worst_mask}, phase={worst_phase}, rep={worst_rep}", flush=True)
assert budget_N == 5090, f"Expected budget_N=5090, got {budget_N}"

# Compute exact worst charge/split at budget_N=5090 across all 32 masks
H_offsets = [list(h) for h in sorted({f.offset(x, y) for x, y in product(range(0, 144, 3), repeat=2)})]

# Build real_rows and synthetic_rows in the exact unreduced mod-144 form (matching dump_3776_cert.py)
real_rows = []
max_num_bits = 0
max_den_bits = 0
max_p_bits = 0
for p, e, b, t, c, lock in real:
    g, a, d = f.profile(p, e)
    coeff = c * F(g, t[0])
    max_num_bits = max(max_num_bits, coeff.numerator.bit_length())
    max_den_bits = max(max_den_bits, coeff.denominator.bit_length())
    max_p_bits = max(max_p_bits, p.bit_length())
    max_full_num_bits = max(max_full_num_bits, (coeff.numerator * K * (1 << (max_D_bits + 14))).bit_length())
    real_rows.append({
        "p": str(p),
        "e": e,
        "group": b,
        "g": g,
        "a": a,
        "d": d,
        "c_num": str(coeff.numerator),
        "c_den": str(coeff.denominator),
        "locked": bool(lock),
        "is_extra": p in extra_set,
        "source": "extra_allgroups_100k" if p in extra_set else ("known_extra_730" if p in f.known_extra else "pool_5713"),
    })

synthetic_rows = []
for (b, g), c in sorted(T.items()):
    coeff = g * c
    max_num_bits = max(max_num_bits, coeff.numerator.bit_length())
    max_den_bits = max(max_den_bits, coeff.denominator.bit_length())
    for (tg, ta, td) in f.primitive_type(g):
        synthetic_rows.append({
            "group": b,
            "g": tg,
            "a": ta,
            "d": td,
            "c_num": str(coeff.numerator),
            "c_den": str(coeff.denominator),
        })

# Independently verify expected worst charge on the FULL 144x144 (20,736-point) torus
ANCHORS = tuple(f.base.values())
GRID_X, GRID_Y = np.meshgrid(np.arange(144, dtype=np.int64), np.arange(144, dtype=np.int64), indexing='ij')
GRID_X = GRID_X.ravel()
GRID_Y = GRID_Y.ravel()
NON_ZERO3 = (GRID_X % 3 != 0) | (GRID_Y % 3 != 0)

phase_scores = {}
for oi, rep in enumerate(orbit_reps):
    ow = orbit_weights_json[oi]
    ints = ow["weights"]
    totalw = ow["normalizer_sum"]
    slices = ow["slices"]
    ok_mask = NON_ZERO3.copy()
    for (ag, aa, ab), r in zip(ANCHORS, rep):
        ok_mask &= ((aa * GRID_X + ab * GRID_Y) % ag != r)
    x = GRID_X[ok_mask]
    y = GRID_Y[ok_mask]
    src = np.asarray([((x % 3 == s // 3) & (y % 3 == s % 3)).astype(np.int64) for s in slices], dtype=np.int64)
    totals = [int(v.sum()) for v in src]  # 12 * slice_totals_q
    D = lcm(*totals)
    prim = [(D // t) * w for t, w in zip(totals, ints)]

    @lru_cache(None)
    def cm(g, a, d, lock):
        idx = (a * x + d * y) % g
        m = np.zeros((g, len(slices)), dtype=np.int64)
        for i, v in enumerate(src):
            np.add.at(m[:, i], idx, v)
        step = 3 if (lock and g % 3 == 0) else 1
        return max(sum(int(xx) * z for xx, z in zip(m[r], prim)) for r in range(0, g, step))

    W_real = [[], [], []]
    far = [0, 0, 0]
    for row in real_rows:
        num = int(row["c_num"]) * K * cm(row["g"], row["a"], row["d"], row["locked"])
        den = int(row["c_den"]) * D * totalw
        W_real[row["group"]].append((num + den - 1) // den)
    for srow in synthetic_rows:
        num = int(srow["c_num"]) * K * cm(srow["g"], srow["a"], srow["d"], False)
        den = int(srow["c_den"]) * D * totalw
        v = (num + den - 1) // den
        if v > far[srow["group"]]:
            far[srow["group"]] = v
    W = [W_real[g] + [far[g]] * budget_N for g in range(3)]
    for k_slots in range(6):
        val, sp = max_splits(W, budget_N - k_slots)
        phase_scores[(rep, k_slots)] = (int(val), tuple(int(z) for z in sp))

# Sweep all 32 masks matching verify_3776.cpp
worst_score = -1
w_mask = -1
w_split = None
w_phase = None
for mask in range(32):
    ids = [i for i in range(5) if (mask >> i) & 1]
    slots = len(ids)
    best_part = {}
    for rep in orbit_reps:
        cand = phase_scores[(rep, slots)]
        for h in H_offsets:
            part = tuple((rep[i] + h[i]) % list(f.base.values())[i][0] for i in ids)
            if part not in best_part or (cand[0] < best_part[part][0] or (cand[0] == best_part[part][0] and cand[1][0] < best_part[part][1][0])):
                best_part[part] = cand
    mask_worst = max(best_part.items(), key=lambda kv: (kv[1][0], kv[1][1], kv[0]))
    assert mask_worst[1][0] < K * K, f"FAILED at mask={mask}: {mask_worst}"
    if mask_worst[1][0] > worst_score:
        worst_score = mask_worst[1][0]
        w_mask = mask
        w_split = list(mask_worst[1][1])
        w_phase = list(mask_worst[0])

print(f"Verified expected worst_charge={worst_score} / {K*K} (margin={K*K - worst_score})", flush=True)
print(f"  worst_mask={w_mask}, worst_split={w_split}, worst_phase={w_phase}", flush=True)

thresholds = [
    {"group": b, "g": g, "num": str(c.numerator), "den": str(c.denominator)}
    for (b, g), c in sorted(T.items())
]
extra_primes_json = [{"p": str(p), "e": e} for p, e in extra]
base_anchors = [{"p": p, "g": g, "a": a, "b": b} for p, (g, a, b) in f.base.items()]

cert = {
    "schema_version": "erdos203.tier1.cube.v2",
    "mode": "weighted_8slice",
    "grid_modulus": 144,
    "K": str(K),
    "budget_N": budget_N,
    "lower_bound": budget_N + 1,
    "expected_worst_charge_num": str(worst_score),
    "expected_worst_charge_den": str(K * K),
    "expected_worst_split": w_split,
    "expected_worst_mask": w_mask,
    "expected_worst_phase": w_phase,
    "anchors_base": base_anchors,
    "orbit_reps": [list(r) for r in orbit_reps],
    "h_offsets": H_offsets,
    "orbit_weights": orbit_weights_json,
    "thresholds": thresholds,
    "extra_orders_count": 0,  # loaded from /tmp/extra_allgroups_100k.json
    "extra_primes": extra_primes_json,
    "real_rows": real_rows,
    "synthetic_rows": synthetic_rows,
    "provenance": {
        "order35000_pool_sha256": "ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e",
        "known_extra_730_sha256": "a98e845db719365c3ccbb62bfffd5b1f8b298ccfb8b0b5e7c69206ad8f8dbe55",
        "extra_allgroups_100k_sha256": sha256(extra_path.read_bytes()).hexdigest(),
        "pool_size": len(f.rows),
        "known_extra_size": len(f.known_extra),
        "extra_primes_size": len(extra),
        "real_rows_count": len(real_rows),
        "synthetic_rows_count": len(synthetic_rows),
        "max_D_bits": max_D_bits,
        "max_totalw": max_totalw,
        "max_coeff_num_bits": max_num_bits,
        "max_coeff_den_bits": max_den_bits,
    },
}

out_path = Path('/tmp/wave3/cert_cube_5091.json')
out_text = json.dumps(cert, separators=(',', ':'))
out_path.write_text(out_text)

dt = time.perf_counter() - t0
print(f"\nWrote {out_path} ({len(out_text):,} bytes) in {dt:.2f}s")
print(f"SHA256: {sha256(out_text.encode()).hexdigest()}")
print(f"real_rows={len(real_rows)}, synthetic_rows={len(synthetic_rows)}, extra_primes={len(extra_primes_json)}")
print(f"max_p_bits={max_p_bits}, max_num_bits={max_num_bits}, max_den_bits={max_den_bits}, max_D_bits={max_D_bits}, max_totalw={max_totalw}")
