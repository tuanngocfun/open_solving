"""Standalone exact-Fraction verifier for genuine-row slice dual LP certificates.

Verifies for each JSON certificate:
  1. lambda_t = w_t / sum(w_t) >= 0 and sum(lambda_t) == 1 (exact Fraction).
  2. Every cut uses ONLY verified genuine rows from mixed100k (no synthetic tails:
     no len==3 / flag==-1 entries, distinct row indices per group, valid phase).
  3. Group B score b is constant across all slice vertices and 0 <= b < 1.
  4. Exact Fraction evaluation of min_v sum_t lambda_t * C_t(v) over ALL slice vertices v.
     - If obstructed=True (default): asserts min_v > 1.
     - If obstructed=False: verifies the attached exact primal genuine-row score < 1.
"""
import json
import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from pathlib import Path

import numpy as np

sys.path.insert(0, '/tmp')
base = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(base / 'publish/replay/mod144'), str(base / 'mod3_next')]

import frontier_base as f
from mech1_slices import load_mixed100k, setup_mod_m
from verify144 import max_splits, S


def verify_file(path: Path, rows) -> dict:
    data = json.loads(path.read_text())
    assert data.get('synthetic_tails_used') is False, "Synthetic tails must be False!"
    N = data['budget']
    rep = tuple(data['rep'])
    t37 = data['t']
    m = data['slice_modulus']
    assert type(N) is int and 0 < N <= 10000
    assert type(m) is int and m in (3, 4)
    assert rep in f.orbit_reps(False) and type(t37) is int and 0 <= t37 < 12

    x, y, src, totals, active_slices = setup_mod_m(rep, t37, m)
    dim = len(totals)
    assert dim == data['num_slices']
    assert list(active_slices) == data['active_slices']
    assert 0 < sum(totals) < 2**63

    @lru_cache(None)
    def atom(g, i, phase):
        assert type(i) is int and type(phase) is int
        assert 0 <= i < len(rows[g]), f"Row index out of range: g={g}, i={i}"
        (h, a, b), c = rows[g][i]
        assert 0 <= phase < h, f"Phase out of range: {phase} not in [0,{h})"
        hit = ((a * x + b * y) % h) == phase
        return tuple(c * F(int(z), total) for z, total in zip(src[:, hit].sum(axis=1), totals))

    raw_cuts = data['cuts']
    assert len(raw_cuts) > 0
    weights = []
    for wt, _ in raw_cuts:
        assert type(wt) is int and wt > 0
        weights.append(wt)
    den = sum(weights)
    assert den > 0
    lambdas = [F(wt, den) for wt in weights]
    assert all(lam >= 0 for lam in lambdas)
    assert sum(lambdas, F(0)) == F(1)

    acc = [F(0)] * dim
    synthetic_count = 0
    for lam, (wt, groups) in zip(lambdas, raw_cuts):
        assert len(groups) == 3
        assert sum(len(L) for L in groups) == N, f"Budget mismatch: {sum(len(L) for L in groups)} != {N}"
        V = []
        for g, L in enumerate(groups):
            z = [F(0)] * dim
            seen = set()
            for option in L:
                if len(option) != 2:
                    synthetic_count += 1
                    raise AssertionError(f"Synthetic/invalid row entry found: {option}")
                i, phase = option
                assert i >= 0, f"Negative row index found: {i}"
                assert i not in seen, f"Duplicate row index {i} in group {g}"
                seen.add(i)
                vec = atom(g, i, phase)
                z = [a + b for a, b in zip(z, vec)]
            V.append(z)
        b = V[1][0]
        assert F(0) <= b < F(1), f"Group B score out of [0,1): {b}"
        assert all(t == b for t in V[1]), "Group B score is not constant across slices!"
        acc = [z + lam * (b + (1 - b) * a + c) for z, a, c in zip(acc, V[0], V[2])]

    assert synthetic_count == 0
    lower = min(acc)
    min_idx = acc.index(lower)
    scale = 10**12
    floor_scaled = lower.numerator * scale // lower.denominator
    expect_obstructed = data.get('obstructed', True)

    print(f"FILE: {path}")
    print(f"  m={m} slices={dim} rep={rep} t37={t37} N={N} cuts={len(raw_cuts)}")
    print(f"  lambda_t >= 0: PASS | sum(lambda_t) == 1: PASS | synthetic_rows: 0 (PASS)")
    print(f"  MIN_V sum_t lambda_t * C_t(v) = {float(lower):.15f} (margin = {float(lower - 1):+.9e})")
    print(f"  FLOOR_SCALED = {floor_scaled} (SCALE = {scale}) | min_vertex = {min_idx} label={(active_slices[min_idx]//m, active_slices[min_idx]%m)}")

    if expect_obstructed:
        assert lower > F(1), f"Expected floor > 1, got {float(lower):.15f}"
        print(f"  STATUS: PASS (OBSTRUCTED: exact dual floor > 1, zero synthetic tails)")
    else:
        assert lower <= F(1)
        pw = data.get('primal_pass_witness')
        assert pw is not None, "Non-obstructed file must include primal_pass_witness"
        w_ints = pw['slice_mass_integers']
        totalw = sum(w_ints)
        D = lcm(*totals)
        prim = [(D // t) * wi for t, wi in zip(totals, w_ints)]

        @lru_cache(None)
        def charge_mass(t):
            h, a, b = t
            idx = (a * x + b * y) % h
            mat = np.zeros((h, dim), dtype=np.int64)
            for si, v in enumerate(src):
                np.add.at(mat[:, si], idx, v)
            return max(sum(int(val) * z for val, z in zip(row, prim)) for row in mat)

        def cap(t, c):
            return -(-(c.numerator * S * charge_mass(t)) // (c.denominator * D * totalw))

        W = [[cap(t, c) for t, c in rr] + [0] * N for rr in rows]
        p_val, p_split = max_splits(W, N)
        assert p_val == pw['charge_num'] and p_val < S * S
        print(f"  PRIMAL PASS WITNESS (zero synthetic tails): {p_val}/{S*S} = {p_val/S**2:.15f} < 1 (split={list(p_split)})")
        print(f"  STATUS: NOT_OBSTRUCTED_NO_TAILS (verified primal score < 1; original failure at N={N} was tail-induced)")

    return {
        'file': str(path),
        'm': m,
        'N': N,
        'cuts': len(raw_cuts),
        'floor_float': float(lower),
        'floor_scaled_1e12': int(floor_scaled),
        'obstructed': bool(lower > F(1)),
    }


def main():
    if not __debug__:
        raise RuntimeError('Do not use -O.')
    p = ArgumentParser()
    p.add_argument('witnesses', nargs='+', type=Path)
    args = p.parse_args()
    rows, _tails, _, _ = load_mixed100k()
    del _tails
    print("=== EXACT FRACTION GENUINE-ROW DUAL VERIFICATION ===")
    for wp in args.witnesses:
        verify_file(wp, rows)
    print("=== ALL CHECKS COMPLETED ===")


if __name__ == '__main__':
    main()
