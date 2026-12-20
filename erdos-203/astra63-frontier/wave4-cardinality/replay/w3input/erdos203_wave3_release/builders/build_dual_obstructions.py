"""Build exact rational genuine-row dual LP obstruction certificates (zero synthetic tails).

Outputs:
  /tmp/wave3/dual_m3_1939.json  -- m=3 (9-slice),  rep=(0,3,3,0,0), t37=7, N=1939 [OBSTRUCTED > 1]
  /tmp/wave3/dual_m4_2029.json  -- m=4 (12-slice), rep=(0,3,9,0,0), t37=1, N=2029 [NOT OBSTRUCTED: primal < 1]
  /tmp/wave3/dual_m4_2030.json  -- m=4 (12-slice), rep=(0,3,9,0,0), t37=1, N=2030 [OBSTRUCTED > 1]

Uses ONLY real finite prime rows from mixed100k (f.finite_profiles(extra), p != 37).
No synthetic tail slots are allowed or included.
"""
import json
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, '/tmp')
base = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(base / 'publish/replay/mod144'), str(base / 'mod3_next')]

from mech1_slices import load_mixed100k, setup_mod_m
from verify144 import max_splits, S


def solve_genuine_dual(rep, t37, m, N, rows, iters=220, out_path=None, require_gt_1=True):
    t0 = time.time()
    x, y, src, totals, active_slices = setup_mod_m(rep, t37, m)
    dim = len(totals)
    print(f"\n=== Genuine-row dual: m={m} (dim={dim} slices), rep={rep}, t37={t37}, N={N} ===", flush=True)
    print(f"Real row counts by group: {[len(r) for r in rows]} (total={sum(len(r) for r in rows)})", flush=True)
    assert sum(len(r) for r in rows) >= N, "Not enough real rows to reach budget N!"

    @lru_cache(None)
    def matters(t):
        h, a, b = t
        idx = (a * x + b * y) % h
        mat = np.zeros((h, dim), dtype=np.int64)
        for i, v in enumerate(src):
            np.add.at(mat[:, i], idx, v)
        return mat

    tot_arr = np.asarray(totals, dtype=np.float64)

    def build_group_arrays(data):
        Q = [matters(t) / tot_arr * float(c) for t, c in data]
        counts = np.array([len(v) for v in Q], dtype=np.int64)
        pos = np.cumsum(np.r_[0, counts])[:-1]
        return np.concatenate(Q), pos, np.repeat(np.arange(len(Q)), counts)

    mats = [build_group_arrays(v) for v in rows]
    ngrp = [len(v) for v in rows]

    @lru_cache(None)
    def exact_atom(g, i, phase):
        (h, a, b), c = rows[g][i]
        hit = ((a * x + b * y) % h) == phase
        return tuple(c * F(int(z), total) for z, total in zip(src[:, hit].sum(axis=1), totals))

    def exact_primal_score(w_ints):
        """Exact integer-ceiling score on genuine rows only (zero synthetic tails)."""
        totalw = sum(w_ints)
        D = lcm(*totals)
        prim = [(D // t) * wi for t, wi in zip(totals, w_ints)]

        @lru_cache(None)
        def charge_mass(t):
            tab = matters(t)
            return max(sum(int(val) * z for val, z in zip(row, prim)) for row in tab)

        def cap(t, c):
            return -(-(c.numerator * S * charge_mass(t)) // (c.denominator * D * totalw))

        W = [[cap(t, c) for t, c in rr] + [0] * N for rr in rows]
        return max_splits(W, N)

    def oracle(w):
        G = []
        U = []
        V = []
        SELECT = []
        for g in range(3):
            A, starts, id_ = mats[g]
            score = A @ w
            top = np.maximum.reduceat(score, starts)
            where = (score == top[id_]).nonzero()[0]
            rowsort = np.unique(id_[where], return_index=True)[1]
            selected = where[rowsort]
            AA = A[selected]
            # Sort strictly over genuine rows only (no synthetic tail padding!)
            order = np.argsort(-top, kind='stable')[:min(N, ngrp[g])]
            SELECT.append((order, selected, starts))
            P = AA[order]
            G.append(np.vstack([np.zeros((1, dim)), P.cumsum(axis=0)]))
            U.append(top[order])
            V.append(np.r_[0.0, top[order].cumsum()])

        best = -1.0
        plane = None
        split = None
        j_max = min(N, len(U[1]))
        for j in range(j_max + 1):
            r = N - j
            b = min(1.0, V[1][j])
            i_lo = max(0, r - len(U[2]))
            i_hi = min(r, len(U[0]))
            if i_lo > i_hi:
                continue
            low, high = i_lo, i_hi
            while low < high:
                i = (low + high) // 2
                k = r - i
                d = (1.0 - b) * U[0][i] - U[2][k - 1]
                if d > 0:
                    low = i + 1
                else:
                    high = i
            i = low
            k = r - i
            z = b + (1.0 - b) * V[0][i] + V[2][k]
            if z > best:
                best = z
                plane = b + (1.0 - b) * G[0][i] + G[2][k]
                split = (i, j, k)

        def describe():
            groups = []
            for g in range(3):
                order, selected, starts = SELECT[g]
                cnt = split[g]
                groups.append([[int(idx), int(selected[idx] - starts[idx])] for idx in order[:cnt]])
            return groups

        return best, plane, split, describe

    w = np.asarray(totals, dtype=np.float64) / sum(totals)
    cuts = []
    descs = []
    best_upper = float('inf')
    best_w = None
    res = None

    for it in range(iters):
        val, plane, split, describe = oracle(w)
        if val < best_upper:
            best_upper = val
            best_w = w.copy()
        cuts.append(np.r_[plane, -1.0])
        descs.append(describe())
        res = linprog(
            np.r_[np.zeros(dim), 1.0],
            A_ub=np.asarray(cuts),
            b_ub=np.zeros(len(cuts)),
            A_eq=[np.r_[np.ones(dim), 0.0]],
            b_eq=[1.0],
            bounds=[(0.0, 1.0)] * dim + [(0.0, None)],
            method='highs',
        )
        assert res.success, f"LP failed at iter {it}: {res.message}"
        gap = val - res.fun
        if gap < 1e-11:
            break
        w = np.maximum(0.0, res.x[:dim])
        s = w.sum()
        if s > 0:
            w /= s

    print(f"  Float dual LP optimum: {res.fun:.15f} (iters={it+1}, time={time.time()-t0:.2f}s)", flush=True)
    coef = np.maximum(0.0, -np.asarray(res.ineqlin.marginals))
    nz = [(float(c), d) for c, d in zip(coef, descs) if c > 0]
    scale = 10**12
    units = [(max(0, int(round(c * scale))), d) for c, d in nz]
    units = [(u, d) for u, d in units if u > 0]
    assert units, "No nonzero integer weights!"

    acc = [F(0)] * dim
    den = 0
    for wt, groups in units:
        V = []
        for g, L in enumerate(groups):
            z = [F(0)] * dim
            for i, phase in L:
                vec = exact_atom(g, i, phase)
                z = [a + b for a, b in zip(z, vec)]
            V.append(z)
        b = V[1][0]
        assert 0 <= b < 1 and all(t == b for t in V[1]), f"Group B not constant or >=1: {b}"
        acc = [z + wt * (b + (1 - b) * a + c) for z, a, c in zip(acc, V[0], V[2])]
        den += wt

    vertex_vals = [v / den for v in acc]
    lower = min(vertex_vals)
    min_idx = vertex_vals.index(lower)
    obstructed = lower > 1
    print(f"  Nonzero cuts: {len(units)}", flush=True)
    print(f"  EXACT Fraction floor = {float(lower):.15f} (margin = {float(lower - 1):+.6e})", flush=True)
    print(f"  min vertex idx = {min_idx} (slice label {(active_slices[min_idx]//m, active_slices[min_idx]%m)})", flush=True)

    primal_witness = None
    if not obstructed:
        w_ints = [max(0, int(round(float(v) * 10**10))) for v in best_w]
        p_val, p_split = exact_primal_score(w_ints)
        print(f"  NO OBSTRUCTION: exact primal score at best_w = {p_val}/{S*S} = {p_val/S**2:.15f} (split={p_split})", flush=True)
        primal_witness = {
            'slice_mass_integers': w_ints,
            'normalizer_sum': int(sum(w_ints)),
            'charge_num': int(p_val),
            'charge_den': int(S * S),
            'split': [int(v) for v in p_split],
            'passes_below_1': bool(p_val < S * S),
        }

    if require_gt_1:
        assert obstructed, f"Exact floor {float(lower):.15f} is NOT > 1!"

    payload = {
        'schema': 'erdos203.wave3.genuine_slice_dual.v1',
        'census': 'mixed100k',
        'synthetic_tails_used': False,
        'obstructed': bool(obstructed),
        'slice_modulus': int(m),
        'num_slices': int(dim),
        'active_slices': [int(s) for s in active_slices],
        'budget': int(N),
        'rep': [int(v) for v in rep],
        't': int(t37),
        'cuts': [[int(wt), groups] for wt, groups in units],
    }
    if primal_witness is not None:
        payload['primal_pass_witness'] = primal_witness
    if out_path is not None:
        out_path = Path(out_path)
        out_path.write_text(json.dumps(payload))
        print(f"  Saved {out_path} ({out_path.stat().st_size:,} bytes, {len(units)} cuts)", flush=True)
    return lower, len(units), obstructed


def main():
    rows, _tails, _, _ = load_mixed100k()
    del _tails

    solve_genuine_dual(
        rep=(0, 3, 3, 0, 0),
        t37=7,
        m=3,
        N=1939,
        rows=rows,
        iters=220,
        out_path='/tmp/wave3/dual_m3_1939.json',
        require_gt_1=True,
    )
    solve_genuine_dual(
        rep=(0, 3, 9, 0, 0),
        t37=1,
        m=4,
        N=2029,
        rows=rows,
        iters=240,
        out_path='/tmp/wave3/dual_m4_2029.json',
        require_gt_1=False,
    )
    solve_genuine_dual(
        rep=(0, 3, 9, 0, 0),
        t37=1,
        m=4,
        N=2030,
        rows=rows,
        iters=240,
        out_path='/tmp/wave3/dual_m4_2030.json',
        require_gt_1=True,
    )


if __name__ == '__main__':
    main()
