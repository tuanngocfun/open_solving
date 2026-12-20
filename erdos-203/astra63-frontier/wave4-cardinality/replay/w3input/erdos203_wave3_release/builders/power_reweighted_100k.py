#!/usr/bin/env python3
"""First-time slice reweighting (m=3, m=4, m=12 TR-stabilized LP) for the Power Hierarchy at all-groups 100k."""
import json
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

BASE = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(BASE / 'publish/replay/mod144'), str(BASE / 'mod3_next')]

import frontier_base as f
from noncube_lift import lifted, prior
from tail144 import exact_tail
from verify144 import max_splits, S

OUT_DIR = Path('/tmp/wave3')
OUT_DIR.mkdir(parents=True, exist_ok=True)
EXTRA_PATH = Path('/tmp/extra_allgroups_100k.json')
BASELINE_PATH = Path('/tmp/allgroups_100k_summary.json')


def smaller(t):
    g, a, b = t
    h = gcd(g, 36 * (a + 2 * b))
    return h, a % h, b % h


def translate_tails(coeffs):
    return [
        (grp, u, c * u[0])
        for (grp, g), c in sorted(coeffs.items())
        for u in sorted(set(map(smaller, f.primitive_type(g))))
    ]


def diag_synth(W_real, far, split):
    out = []
    for g in range(3):
        vals = W_real[g]
        fg = far[g]
        n_gt = sum(1 for v in vals if v > fg)
        n_ge = sum(1 for v in vals if v >= fg)
        sp = split[g]
        out.append({
            'split': int(sp),
            'real_total': int(len(vals)),
            'real_gt_far': int(n_gt),
            'real_ge_far': int(n_ge),
            'synth_used': int(max(0, sp - n_ge)),
            'far': int(fg),
        })
    return out


def build_branch_data(kind, rep, t37, R0, tail5, tail6, P37, bank):
    """Return (cells, weights, rows_by_g, tails_by_g) with strictly positive weights on mod 144."""
    if kind == 'sixth':
        cells = f.safe_cells(True, rep)
        weights = [1] * len(cells)
        cube = True
        m_pow = 2
        tail_src = tail5
    elif kind == 'twelfth6':
        X12 = f.safe_cells(True, rep[:5])
        P12 = []
        for x, y in X12:
            options = [((x + 12 * j) % 144, (y + 24 * j) % 144) for j in range(3)]
            safe = [(u, v) for u, v in options if (u + 26 * v) % 36 != rep[5]]
            assert len(safe) in (2, 3)
            P12.extend((u, v, 6 // len(safe)) for u, v in safe)
        cells = [(u, v) for u, v, w in P12]
        weights = [w for u, v, w in P12]
        cube = False
        m_pow = 4
        tail_src = tail6
    else:
        # square_noncube (m_pow=2) or fourth_noncube (m_pow=4)
        base_cells = f.safe_cells(False, rep)
        base_w = lifted(bank, rep)
        fine = [((k + 12 * z) % 144, (ell + 24 * z) % 144) for k, ell in base_cells for z in range(3)]
        removed = [f.hit(P37, k, ell) == t37 for k, ell in fine]
        cells = []
        weights = []
        for idx, w in enumerate(base_w):
            stop = removed[3 * idx:3 * idx + 3]
            assert sum(stop) <= 1
            for j, xflag in enumerate(stop):
                nw = (3 if any(stop) else 2) * w * (not xflag)
                if nw > 0:
                    cells.append(fine[3 * idx + j])
                    weights.append(nw)
        cube = False
        m_pow = 2 if kind == 'square_noncube' else 4
        tail_src = tail6

    tails_by_g = [[] for _ in range(3)]
    for grp, u, c in tail_src:
        assert 144 % u[0] == 0
        tails_by_g[grp].append((u, c, 1, 0, False))

    rows_by_g = [[] for _ in range(3)]
    if kind == 'twelfth6':
        for p, e, grp, u0, c0, locked in R0:
            if p == 37:
                continue
            t = f.profile(p, e)
            u = smaller(t)
            assert 144 % u[0] == 0
            m_gcd, idx = gcd(p - 1, 4), (p - 1) // e
            v = gcd(m_gcd, idx)
            if ((p - 1) // 2) % v:
                continue
            d = m_gcd // v
            assert u[0] % d == 0
            assert e % 2 == 0 or d == 1
            phase = (e // 2 - 2 * t[1]) % d
            rows_by_g[grp].append((u, c0 * F(u[0], u0[0]), d, phase, locked and u[0] % 3 == 0))
    else:
        for p, e, grp, u, c, lock in R0:
            if not cube:
                if p == 37:
                    continue
                u2 = smaller(f.profile(p, e))
                assert u2[0] % u[0] == 0
                c = c * F(u2[0], u[0])
                u = u2
            assert 144 % u[0] == 0
            d = gcd(m_pow, p - 1)
            v = gcd(d, (p - 1) // e)
            if (p - 1) // 2 % v:
                continue
            assert e % 2 == 0 or d // v == 1
            d = gcd(u[0], d // v)
            phase = ((e // 2) % d) if m_pow == 2 else ((e // 2 - 2 * u[1]) % d)
            rows_by_g[grp].append((u, c, d, phase, cube and lock))

    return cells, weights, rows_by_g, tails_by_g


class SliceProblem:
    def __init__(self, cells, weights, rows_by_g, tails_by_g, m):
        self.m = m
        self.rows_by_g = rows_by_g
        self.tails_by_g = tails_by_g
        pts = np.asarray(cells, dtype=np.int64)
        self.x = pts[:, 0]
        self.y = pts[:, 1]
        self.w_int = weights

        # Group strictly positive weights by (x % m, y % m)
        slice_map = {}
        for idx, ((xk, yk), wk) in enumerate(zip(cells, weights)):
            if wk <= 0:
                continue
            sk = (xk % m, yk % m)
            slice_map.setdefault(sk, []).append(idx)

        self.slice_labels = sorted(slice_map.keys())
        self.dim = len(self.slice_labels)
        self.slice_base_totals = []
        self.src_float = np.zeros((self.dim, len(cells)), dtype=np.float64)
        self.cell_slice = np.empty(len(cells), dtype=np.int64)
        self.cell_slice.fill(-1)

        for si, sk in enumerate(self.slice_labels):
            idxs = slice_map[sk]
            bt = sum(weights[i] for i in idxs)
            self.slice_base_totals.append(bt)
            for i in idxs:
                self.src_float[si, i] = float(weights[i]) / float(bt)
                self.cell_slice[i] = si

        # Verify partition
        assert min(self.slice_base_totals) > 0
        assert sum(self.slice_base_totals) == sum(weights)
        assert np.all(self.cell_slice >= 0)

        self._matters_float_cache = {}
        self._matters_int_cache = {}
        self._mats = None
        self._tmats = None

    def matters_int(self, u, d, r, lock):
        """Return list of rows (each a list of length dim of exact Python ints) for admissible classes."""
        key = (u, d, r, lock)
        if key in self._matters_int_cache:
            return self._matters_int_cache[key]
        h, a, b = u
        adm = [t for t in range(r, h, d) if (not lock or h % 3 or t % 3 == 0)]
        if not adm:
            self._matters_int_cache[key] = []
            return []
        adm_pos = {t: j for j, t in enumerate(adm)}
        rows = [[0] * self.dim for _ in range(len(adm))]
        for xk, yk, wk, si in zip(self.x.tolist(), self.y.tolist(), self.w_int, self.cell_slice.tolist()):
            val = (a * xk + b * yk) % h
            j = adm_pos.get(val)
            if j is not None:
                rows[j][si] += wk
        self._matters_int_cache[key] = rows
        return rows

    def matters_float(self, u, d, r, lock):
        key = (u, d, r, lock)
        if key in self._matters_float_cache:
            return self._matters_float_cache[key]
        h, a, b = u
        adm = [t for t in range(r, h, d) if (not lock or h % 3 or t % 3 == 0)]
        if not adm:
            arr = np.zeros((0, self.dim), dtype=np.float64)
            self._matters_float_cache[key] = arr
            return arr
        idx = (a * self.x + b * self.y) % h
        mat = np.zeros((h, self.dim), dtype=np.float64)
        # Vectorized accumulation per slice
        for si in range(self.dim):
            np.add.at(mat[:, si], idx, self.src_float[si])
        arr = mat[adm]
        self._matters_float_cache[key] = arr
        return arr

    def _ensure_arrays(self):
        if self._mats is not None:
            return
        def build(data):
            Q = []
            for u, c, d, r, lock in data:
                mf = self.matters_float(u, d, r, lock)
                if len(mf) > 0:
                    Q.append(mf * float(c))
            counts = np.array([len(v) for v in Q], dtype=np.int64)
            pos = np.cumsum(np.r_[0, counts])[:-1]
            return np.concatenate(Q), pos, np.repeat(np.arange(len(Q)), counts)
        self._mats = [build(v) for v in self.rows_by_g]
        self._tmats = [build(v) for v in self.tails_by_g]

    def uniform_w(self):
        tot = np.asarray([float(v) for v in self.slice_base_totals], dtype=np.float64)
        return tot / tot.sum()

    def exact_eval(self, integers, N_hi=15000):
        """Exact binary search for max passing N under exact probability measure integers / sum(integers)."""
        totalw = sum(integers)
        assert min(integers) >= 0 and totalw > 0
        D = lcm(*self.slice_base_totals)
        prim = [(D // t) * wi for t, wi in zip(self.slice_base_totals, integers)]
        denom_scale = D * totalw

        @lru_cache(None)
        def charge_mass(u, d, r, lock):
            tab = self.matters_int(u, d, r, lock)
            if not tab:
                return 0
            return max(sum(xv * zv for xv, zv in zip(row, prim)) for row in tab)

        def exact_one(u, c, d, r, lock):
            cm = charge_mass(u, d, r, lock)
            if cm == 0:
                return 0
            return -(-(c.numerator * S * cm) // (c.denominator * denom_scale))

        far = [max(exact_one(*item) for item in tt) for tt in self.tails_by_g]
        W_real = [[exact_one(*item) for item in rr] for rr in self.rows_by_g]
        W = [W_real[g] + [far[g]] * N_hi for g in range(3)]
        assert max_splits(W, N_hi)[0] >= S * S
        lo, hi = 0, N_hi
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if max_splits(W, mid)[0] < S * S:
                lo = mid
            else:
                hi = mid
        at_lo = max_splits(W, lo)
        at_hi = max_splits(W, hi)
        return {
            'rank_lo': lo,
            'LB': lo + 1,
            'at_lo': [int(at_lo[0]), [int(v) for v in at_lo[1]]],
            'at_hi': [int(at_hi[0]), [int(v) for v in at_hi[1]]],
            'far': [int(v) for v in far],
            'synth_at_lo': diag_synth(W_real, far, at_lo[1]),
            'synth_at_hi': diag_synth(W_real, far, at_hi[1]),
        }

    def exact_at_N(self, integers, N):
        totalw = sum(integers)
        assert min(integers) >= 0 and totalw > 0
        D = lcm(*self.slice_base_totals)
        prim = [(D // t) * wi for t, wi in zip(self.slice_base_totals, integers)]
        denom_scale = D * totalw

        @lru_cache(None)
        def charge_mass(u, d, r, lock):
            tab = self.matters_int(u, d, r, lock)
            if not tab:
                return 0
            return max(sum(xv * zv for xv, zv in zip(row, prim)) for row in tab)

        def exact_one(u, c, d, r, lock):
            cm = charge_mass(u, d, r, lock)
            if cm == 0:
                return 0
            return -(-(c.numerator * S * cm) // (c.denominator * denom_scale))

        far = [max(exact_one(*item) for item in tt) for tt in self.tails_by_g]
        W_real = [[exact_one(*item) for item in rr] for rr in self.rows_by_g]
        W = [W_real[g] + [far[g]] * N for g in range(3)]
        val, sp = max_splits(W, N)
        return int(val), [int(v) for v in sp]

    def oracle(self, w, N):
        self._ensure_arrays()
        U = []
        V = []
        meta = []
        for (A, starts, id_), (T, _, __) in zip(self._mats, self._tmats):
            score = A @ w
            top = np.maximum.reduceat(score, starts)
            tscore = T @ w
            z = int(tscore.argmax())
            vv = float(tscore[z])
            # Count how many real rows exceed vv, sort only those + fill rest with vv
            gt_idx = np.nonzero(top > vv)[0]
            n_gt = len(gt_idx)
            if n_gt >= N:
                ord_gt = gt_idx[np.argsort(-top[gt_idx], kind='stable')[:N]]
                u_arr = top[ord_gt]
                n_tail = 0
                real_sel = ord_gt
            else:
                ord_gt = gt_idx[np.argsort(-top[gt_idx], kind='stable')]
                n_tail = N - n_gt
                u_arr = np.r_[top[ord_gt], np.full(n_tail, vv, dtype=np.float64)]
                real_sel = ord_gt
            U.append(u_arr)
            V.append(np.r_[0.0, u_arr.cumsum()])
            meta.append((A, starts, id_, score, T, z, real_sel, n_gt))

        best = -1.0
        split = None
        for j in range(N + 1):
            r = N - j
            b = min(1.0, V[1][j])
            low, high = 0, r
            while low < high:
                i = (low + high) // 2
                d = (1.0 - b) * U[0][i] - U[2][r - i - 1]
                if d > 0:
                    low = i + 1
                else:
                    high = i
            i = low
            k = r - i
            zv = b + (1.0 - b) * V[0][i] + V[2][k]
            if zv > best:
                best = zv
                split = (i, j, k)

        # Compute subgradient plane lazily ONLY for winning (i, j, k)
        def group_sum(g, cnt):
            if cnt == 0:
                return np.zeros(self.dim, dtype=np.float64)
            A, starts, id_, score, T, z, real_sel, n_gt = meta[g]
            n_real = min(cnt, n_gt)
            n_tail = cnt - n_real
            out = np.zeros(self.dim, dtype=np.float64)
            if n_real > 0:
                sel = real_sel[:n_real]
                top_rows = []
                for rid in sel:
                    s0 = starts[rid]
                    s1 = starts[rid + 1] if rid + 1 < len(starts) else len(score)
                    local = int(np.argmax(score[s0:s1]))
                    top_rows.append(s0 + local)
                out += A[top_rows].sum(axis=0)
            if n_tail > 0:
                out += float(n_tail) * T[z]
            return out

        i, j, k = split
        b = min(1.0, V[1][j])
        plane = b + (1.0 - b) * group_sum(0, i) + group_sum(2, k)
        return best, plane, split

    def solve_tr(self, N, w_init=None, max_iters=160, radius0=0.08):
        """Trust-region stabilized cutting-plane LP minimizing max_splits(w, N)."""
        self._ensure_arrays()
        w_center = self.uniform_w() if w_init is None else w_init.copy()
        cuts = []
        radius = radius0
        val, plane, split = self.oracle(w_center, N)
        cuts.append(np.r_[plane, -1.0])
        ub_best = val
        sp_best = split
        for it in range(1, max_iters + 1):
            bounds = [
                (max(0.0, float(w_center[i]) - radius), min(1.0, float(w_center[i]) + radius))
                for i in range(self.dim)
            ] + [(0.0, None)]
            res = linprog(
                np.r_[np.zeros(self.dim), 1.0],
                A_ub=np.asarray(cuts),
                b_ub=np.zeros(len(cuts)),
                A_eq=[np.r_[np.ones(self.dim), 0.0]],
                b_eq=[1.0],
                bounds=bounds,
                method='highs',
            )
            if not res.success:
                radius = min(1.0, radius * 2.0)
                if radius >= 1.0:
                    break
                continue
            w_next = res.x[:self.dim]
            model_val = float(res.fun)
            val, plane, split = self.oracle(w_next, N)
            cuts.append(np.r_[plane, -1.0])
            pred_drop = ub_best - model_val
            actual_drop = ub_best - val
            if val < ub_best:
                ub_best = val
                w_center = w_next.copy()
                sp_best = split
                if pred_drop > 1e-12 and actual_drop > 0.3 * pred_drop:
                    radius = min(0.5, radius * 1.4)
            else:
                radius = max(1e-5, radius * 0.5)
            if pred_drop < 1e-6 and radius < 2e-4:
                break
        return w_center, ub_best, sp_best, it

    def to_integers(self, w, scale=10**8):
        ints = [max(0, int(round(float(a) * scale))) for a in w]
        if sum(ints) == 0:
            ints = list(self.slice_base_totals)
        return ints


def map_weights(w_coarse, labels_coarse, prob_fine, m_coarse):
    c_idx = {sk: i for i, sk in enumerate(labels_coarse)}
    sub_mass = [0] * len(labels_coarse)
    parent = []
    for (xf, yf) in prob_fine.slice_labels:
        sc = (xf % m_coarse, yf % m_coarse)
        pi = c_idx[sc]
        parent.append(pi)
    for i, t in enumerate(prob_fine.slice_base_totals):
        sub_mass[parent[i]] += t
    w_fine = np.zeros(prob_fine.dim, dtype=np.float64)
    for i, t in enumerate(prob_fine.slice_base_totals):
        pi = parent[i]
        w_fine[i] = float(w_coarse[pi]) * (float(t) / float(sub_mass[pi]))
    return w_fine / w_fine.sum()


_DO_POLISH = True


def optimize_orbit_m(prob, N_start, w_init=None, max_iters=140, N_hi=15000, scale=10**8, step_grow=1.12):
    """Find best exact reweighted bound for a single SliceProblem via TR-LP + exact integer verification."""
    t0 = time.time()
    # Optimize at N_start first (slightly above uniform or warm-started LB)
    w_cur, ub, sp, it = prob.solve_tr(N_start, w_init=w_init, max_iters=max_iters)
    ints = prob.to_integers(w_cur, scale=scale)
    ev = prob.exact_eval(ints, N_hi=N_hi)

    # Re-center optimization at the newly achieved rank + 1 (one polish round)
    if _DO_POLISH and ev['rank_lo'] > N_start + 5:
        w_pol, ub2, sp2, it2 = prob.solve_tr(ev['rank_lo'] + 1, w_init=w_cur, max_iters=max_iters)
        ints2 = prob.to_integers(w_pol, scale=scale)
        ev2 = prob.exact_eval(ints2, N_hi=N_hi)
        if (ev2['rank_lo'], -ev2['at_lo'][0]) > (ev['rank_lo'], -ev['at_lo'][0]):
            w_cur, ints, ev = w_pol, ints2, ev2
            it += it2

    dt = time.time() - t0
    return {
        'w': w_cur,
        'ints': ints,
        'eval': ev,
        'iters': it,
        'time_s': round(dt, 2),
        'ub_float': float(ub),
    }


def pack_weights(prob, ints):
    return {
        'm': prob.m,
        'dim': prob.dim,
        'slice_labels': [list(sk) for sk in prob.slice_labels],
        'slice_base_totals': [int(v) for v in prob.slice_base_totals],
        'slice_mass_integers': [int(v) for v in ints],
        'normalizer_sum': int(sum(ints)),
    }


def run_branch(kind, label, configs, R0, tail5, tail6, P37, bank, baseline_LB, log_fh, max_iters_map, N_hi=15000):
    def log(msg):
        print(msg, flush=True)
        log_fh.write(msg + '\n')
        log_fh.flush()

    log(f"\n{'='*72}")
    log(f"BRANCH: {label} ({len(configs)} configs, uniform LB={baseline_LB})")
    log(f"{'='*72}")
    t_branch = time.time()

    branch_res = {
        'label': label,
        'configs': len(configs),
        'uniform_LB': baseline_LB,
        'by_m': {},
    }

    # Build raw data once for all configs
    built = []
    for rep, t37 in configs:
        cells, weights, rows_by_g, tails_by_g = build_branch_data(kind, rep, t37, R0, tail5, tail6, P37, bank)
        built.append((rep, t37, cells, weights, rows_by_g, tails_by_g))

    saved_w = {3: [], 4: []}
    saved_probs = {3: [], 4: []}

    for m in (3, 4, 12):
        tm = time.time()
        per_cfg = []
        for idx, (rep, t37, cells, weights, rows_by_g, tails_by_g) in enumerate(built):
            prob = SliceProblem(cells, weights, rows_by_g, tails_by_g, m)
            if m in (3, 4):
                w_init = None
                N_start = baseline_LB
            else:
                # Warm-start m=12 from whichever of m=3 or m=4 scored better on this config
                ev3 = saved_w[3][idx]['eval']['rank_lo']
                ev4 = saved_w[4][idx]['eval']['rank_lo']
                if ev4 >= ev3:
                    w_init = map_weights(saved_w[4][idx]['w'], saved_probs[4][idx].slice_labels, prob, 4)
                    N_start = ev4 + 1
                else:
                    w_init = map_weights(saved_w[3][idx]['w'], saved_probs[3][idx].slice_labels, prob, 3)
                    N_start = ev3 + 1

            res = optimize_orbit_m(prob, N_start=N_start, w_init=w_init, max_iters=max_iters_map[m], N_hi=N_hi)
            if m in (3, 4):
                saved_w[m].append(res)
                saved_probs[m].append(prob)

            ev = res['eval']
            per_cfg.append({
                'rep': list(rep),
                't37': t37,
                'rank_lo': ev['rank_lo'],
                'LB': ev['LB'],
                'at_lo': ev['at_lo'],
                'at_hi': ev['at_hi'],
                'far': ev['far'],
                'synth_at_lo': ev['synth_at_lo'],
                'synth_at_hi': ev['synth_at_hi'],
                'iters': res['iters'],
                'time_s': res['time_s'],
                'weights': pack_weights(prob, res['ints']),
            })
            if len(configs) <= 9 or (idx + 1) % 6 == 0 or idx == 0:
                log(f"  [m={m:2d}] cfg {idx+1:2d}/{len(configs)} rep={rep} t37={t37} -> LB={ev['LB']} (u={baseline_LB}, +{ev['LB']-baseline_LB}) sp_lo={ev['at_lo'][1]} margin_lo={(S*S-ev['at_lo'][0])/S**2:.9f} it={res['iters']} ({res['time_s']:.2f}s)")

        dt_m = time.time() - tm
        worst = min(per_cfg, key=lambda x: (x['rank_lo'], -x['at_lo'][0]))
        gain = worst['LB'] - baseline_LB
        log(f"--> {label} m={m:2d} SUMMARY: LB={worst['LB']} (gain {gain:+d} vs uniform {baseline_LB}), worst=({worst['rep']}, t37={worst['t37']}), at_lo={worst['at_lo']}, at_hi={worst['at_hi']}, time={dt_m:.2f}s")

        # Keep full weight tables for the worst config (and all configs if <= 9)
        branch_res['by_m'][str(m)] = {
            'LB': worst['LB'],
            'rank_lo': worst['rank_lo'],
            'gain_vs_uniform': gain,
            'time_s': round(dt_m, 2),
            'worst_rep': worst['rep'],
            'worst_t37': worst['t37'],
            'at_lo': worst['at_lo'],
            'at_hi': worst['at_hi'],
            'margin_at_lo_frac': (S * S - worst['at_lo'][0]) / (S * S),
            'margin_at_hi_frac': (worst['at_hi'][0] - S * S) / (S * S),
            'far': worst['far'],
            'synth_at_lo': worst['synth_at_lo'],
            'synth_at_hi': worst['synth_at_hi'],
            'worst_weights': worst['weights'],
            'all_configs': [
                {k: v for k, v in c.items() if k != 'weights'} if len(configs) > 9 else c
                for c in per_cfg
            ],
        }

    branch_res['total_time_s'] = round(time.time() - t_branch, 2)
    return branch_res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--branches', nargs='+', default=['twelfth6', 'sixth_power', 'fourth_noncube', 'square_noncube'])
    ap.add_argument('--merge', action='store_true')
    ap.add_argument('--no-polish', action='store_true')
    ap.add_argument('--it3', type=int, default=100)
    ap.add_argument('--it4', type=int, default=120)
    ap.add_argument('--it12', type=int, default=140)
    args = ap.parse_args()

    t_all = time.time()
    log_path = OUT_DIR / 'power_reweighted_100k.log'
    json_path = OUT_DIR / 'power_reweighted_100k.json'

    if args.merge and json_path.exists():
        out = json.loads(json_path.read_text())
        mode = 'a'
    else:
        out = None
        mode = 'w'

    with log_path.open(mode) as log_fh:
        def log(msg):
            print(msg, flush=True)
            log_fh.write(msg + '\n')
            log_fh.flush()

        baseline = json.loads(BASELINE_PATH.read_text())
        raw40 = exact_tail(f.fl, 40000)[0]
        raw100 = exact_tail(f.fl, 100000)[0]
        th = {k: min(F(9, 10) * raw40[k], raw100[k]) for k in raw40}
        extra = tuple(sorted(tuple(x) for x in json.loads(EXTRA_PATH.read_text())))
        tail5 = f.tails_for(th)
        tail6 = translate_tails(th)
        R0 = f.finite_profiles(extra)
        P37 = f.profile(37, 36)
        bank = prior()
        log(f"Loaded all-groups 100k: extra={len(extra)} genuine primes, R0={len(R0)} profiles, S={S} ({time.time()-t_all:.2f}s) branches={args.branches} polish={not args.no_polish}")

        if out is None:
            out = {
                'extra_count': len(extra),
                'R0_count': len(R0),
                'S': S,
                'method': 'TR-stabilized cutting-plane LP with exact integer verification (scale=10^8, normalizer_sum=sum(ints))',
                'branches': {},
            }

        specs = {
            'twelfth6': ('twelfth6', '12th-power (6-anchor)', [((0, 3, 0, 9, 0, 0), None)], 18000),
            'sixth_power': ('sixth', '6th-power (2 orbits)', [((0, 3, 0, 9, 0), None), ((0, 3, 6, 9, 0), None)], 18000),
            'fourth_noncube': ('fourth_noncube', '4th-power noncube (9 pairs)', [((0, 3, j, 9, 0), t) for j, t in product(range(0, 12, 4), repeat=2)], 15000),
            'square_noncube': ('square_noncube', 'Square noncube (36 pairs)', [((0, 3, j, 9, 0), t) for j, t in product(range(0, 12, 2), repeat=2)], 15000),
        }

        # Temporarily patch optimize_orbit_m polish flag via global
        global _DO_POLISH
        _DO_POLISH = not args.no_polish

        for bkey in args.branches:
            kind, label, cfgs, n_hi = specs[bkey]
            out['branches'][bkey] = run_branch(
                kind, label, cfgs,
                R0, tail5, tail6, P37, bank,
                baseline[bkey]['LB'], log_fh,
                max_iters_map={3: args.it3, 4: args.it4, 12: args.it12},
                N_hi=n_hi,
            )
            json_path.write_text(json.dumps(out, indent=2))

        out['total_time_s'] = round(sum(v['total_time_s'] for v in out['branches'].values()), 2)
        json_path.write_text(json.dumps(out, indent=2))
        log(f"\nBATCH DONE in {time.time()-t_all:.2f}s (total branch time {out['total_time_s']:.2f}s). Saved {json_path}")


if __name__ == '__main__':
    main()
