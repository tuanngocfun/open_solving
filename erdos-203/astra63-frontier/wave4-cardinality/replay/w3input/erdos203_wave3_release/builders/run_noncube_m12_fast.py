"""Ultra-fast resumable 576/576 Pure/Noncube global slice-only sweep at N_slice=2250 (LB=2251).
Uses uniform where uniform passes, m=4 where m=4 passes, and m=12 (78 active slices) otherwise.
Within each rep (12 t37 values), reuses the last passing m=4 / m=12 weight vector as a 0-iter fast test
and warm-start, cutting total LP solves dramatically.
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import lcm
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

base = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(base / 'publish/replay/mod144'), str(base / 'mod3_next'), '/tmp']

import frontier_base as f
from verify144 import max_splits, S
from mech1_slices import load_mixed100k, setup_mod_m
from mech1_stabilized import map_weights

TARGET = 2250
S2 = S * S
CKPT_PATH = Path('/tmp/wave3/noncube_m12_2250_ckpt.jsonl')
OUT_PATH = Path('/tmp/wave3/noncube_m12_global_manifest.json')
LOG_PATH = Path('/tmp/wave3/noncube_m12_global.log')

_ROWS = None
_TAILS = None


def _init_worker():
    global _ROWS, _TAILS
    _ROWS, _TAILS, _, _ = load_mixed100k()


def check_uniform(rep, t37, N, rows, tails):
    x, y, src, totals, _ = setup_mod_m(rep, t37, 3)
    weight = src.sum(axis=0)
    total = sum(totals)

    @lru_cache(None)
    def mass(t):
        h, a, b = t
        vals = np.zeros(h, dtype=np.int64)
        np.add.at(vals, (a * x + b * y) % h, weight)
        return int(vals.max())

    def cap(t, c):
        return -(-(c.numerator * S * mass(t)) // (c.denominator * total))

    far = [max(cap(t, c) for t, c in tt) for tt in tails]
    G = [[cap(t, c) for t, c in rr] + [tf] * N for rr, tf in zip(rows, far)]
    return max_splits(G, N)


def make_oracle(rep, t37, m, rows, tails):
    x, y, src, totals, active_slices = setup_mod_m(rep, t37, m)
    dim = len(totals)
    tot_arr = np.asarray(totals, dtype=np.float64)

    @lru_cache(None)
    def matters(t):
        h, a, b = t
        idx = (a * x + b * y) % h
        mat = np.zeros((h, dim), dtype=np.int64)
        for i, v in enumerate(src):
            np.add.at(mat[:, i], idx, v)
        return mat

    @lru_cache(None)
    def norm_mat(t):
        return matters(t) / tot_arr

    def arrays(data):
        Q = [norm_mat(t) * float(c) for t, c in data]
        counts = np.array([len(v) for v in Q], dtype=np.int64)
        pos = np.cumsum(np.r_[0, counts])[:-1]
        return np.concatenate(Q), pos, np.repeat(np.arange(len(Q)), counts)

    mats = [arrays(v) for v in rows]
    tmat = [arrays(v) for v in tails]

    def oracle(w, N):
        G = []; U = []; V = []
        for (A, starts, id_), (T, _, __) in zip(mats, tmat):
            score = A @ w
            top = np.maximum.reduceat(score, starts)
            where = (score == top[id_]).nonzero()[0]
            rowsort = np.unique(id_[where], return_index=True)[1]
            AA = A[where[rowsort]]
            tscore = T @ w
            z = int(tscore.argmax())
            vv = float(tscore[z]); vvrow = T[z]
            W_vals = np.r_[top, np.repeat(vv, N)]
            order = np.argsort(-W_vals, kind='stable')[:N]
            P = np.vstack([AA, np.repeat(vvrow[None, :], N, axis=0)])[order]
            G.append(np.vstack([np.zeros((1, dim)), P.cumsum(axis=0)]))
            U.append(W_vals[order])
            V.append(np.r_[0.0, W_vals[order].cumsum()])
        best = -1.0; plane = None; split = None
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
            i = low; k = r - i
            z = b + (1.0 - b) * V[0][i] + V[2][k]
            if z > best:
                best = z
                plane = b + (1.0 - b) * G[0][i] + G[2][k]
                split = (i, j, k)
        return best, plane, split

    def exact_check(w, N):
        integers = [max(0, int(round(float(a) * 10**8))) for a in w]
        totalw = sum(integers)
        D = lcm(*totals)
        prim = [(D // t) * wi for t, wi in zip(totals, integers)]

        @lru_cache(None)
        def charge_mass(t):
            tab = matters(t)
            return max(sum(int(xv) * zv for xv, zv in zip(row, prim)) for row in tab)

        def exact_caps(seq):
            return [-(-(c.numerator * S * charge_mass(t)) // (c.denominator * D * totalw)) for t, c in seq]

        far = [max(exact_caps(tt)) for tt in tails]
        W_ex = [exact_caps(rr) + [tf] * N for rr, tf in zip(rows, far)]
        val, sp = max_splits(W_ex, N)
        return int(val), [int(v) for v in sp], integers

    return dim, tot_arr, totals, active_slices, oracle, exact_check


def solve_tr(oracle, exact_check, dim, tot_arr, N, w_init=None, max_iters=120, radius_init=0.08, target_stop=0.9996):
    w_center = (tot_arr / tot_arr.sum()) if w_init is None else w_init.copy()
    w = w_center.copy()
    cuts = []
    radius = radius_init
    val, plane, split = oracle(w, N)
    cuts.append(np.r_[plane, -1.0])
    ub_best = val
    it = 0
    for it in range(1, max_iters + 1):
        if target_stop is not None and ub_best < target_stop:
            break
        bounds = [(max(0.0, w_center[i] - radius), min(1.0, w_center[i] + radius)) for i in range(dim)] + [(0.0, None)]
        res = linprog(np.r_[np.zeros(dim), 1.0],
                      A_ub=np.asarray(cuts), b_ub=np.zeros(len(cuts)),
                      A_eq=[np.r_[np.ones(dim), 0.0]], b_eq=[1.0],
                      bounds=bounds, method='highs')
        if not res.success:
            radius = min(1.0, radius * 2.0)
            continue
        w_next = res.x[:dim]
        model_val = res.fun
        val, plane, split = oracle(w_next, N)
        cuts.append(np.r_[plane, -1.0])
        pred_drop = ub_best - model_val
        actual_drop = ub_best - val
        if val < ub_best:
            ub_best = val
            w_center = w_next.copy()
            if pred_drop > 1e-12 and actual_drop > 0.3 * pred_drop:
                radius = min(0.5, radius * 1.4)
        else:
            radius = max(1e-5, radius * 0.5)
        if pred_drop < 1e-6 and radius < 2e-4:
            break
    ex_val, ex_sp, ints = exact_check(w_center, N)
    return ub_best, ex_val, ex_sp, ints, w_center, it


def _solve_rep(args):
    rep, t37_list, target = args
    rep = tuple(rep)
    out = []
    last_w4 = None
    last_w12 = None
    for t37 in t37_list:
        # 1. Try uniform (fast)
        uval, usp = check_uniform(rep, t37, target, _ROWS, _TAILS)
        if uval < S2:
            out.append({
                'rep': list(rep),
                't37': int(t37),
                'mode': 'uniform_base',
                'charge_num': int(uval),
                'charge_den': int(S2),
                'split': [int(v) for v in usp],
            })
            continue

        # 2. Try m=4 (warm from last_w4 if available)
        dim4, tot4, totals4, act4, or4, ex4 = make_oracle(rep, t37, 4, _ROWS, _TAILS)
        ub4, exv4, exsp4, ints4, w4, it4 = solve_tr(or4, ex4, dim4, tot4, target, w_init=last_w4, max_iters=60, radius_init=0.06, target_stop=0.9996)
        if exv4 < S2:
            last_w4 = w4
            out.append({
                'rep': list(rep),
                't37': int(t37),
                'mode': 'm4_reweight',
                'slice_modulus': 4,
                'slice_labels': [[int(s // 4), int(s % 4)] for s in act4],
                'slice_base_totals': [int(t) for t in totals4],
                'slice_mass_integers': ints4,
                'normalizer_sum': int(sum(ints4)),
                'semantics': 'total_slice_mass_divided_by_normalizer_sum_uniform_within_slice',
                'charge_num': exv4,
                'charge_den': int(S2),
                'split': exsp4,
                'iters': int(it4),
            })
            continue
        last_w4 = w4

        # 3. Escalate to m=12 (warm from last_w12 if available, else map from w4)
        dim12, tot12, totals12, act12, or12, ex12 = make_oracle(rep, t37, 12, _ROWS, _TAILS)
        w12_init = last_w12 if (last_w12 is not None and len(last_w12) == dim12) else map_weights(w4, 4, act4, 12, act12, rep, t37)
        ub12, exv12, exsp12, ints12, w12, it12 = solve_tr(or12, ex12, dim12, tot12, target, w_init=w12_init, max_iters=180, radius_init=0.06, target_stop=0.9996)
        if exv12 >= S2:
            # Retry from mapped w4 with larger budget
            w12_init2 = map_weights(w4, 4, act4, 12, act12, rep, t37)
            ub12, exv12, exsp12, ints12, w12, it12_2 = solve_tr(or12, ex12, dim12, tot12, target, w_init=w12_init2, max_iters=280, radius_init=0.08, target_stop=0.9998)
            it12 += it12_2
        if exv12 < S2:
            last_w12 = w12
        out.append({
            'rep': list(rep),
            't37': int(t37),
            'mode': 'm12_reweight',
            'slice_modulus': 12,
            'slice_labels': [[int(s // 12), int(s % 12)] for s in act12],
            'slice_base_totals': [int(t) for t in totals12],
            'slice_mass_integers': ints12,
            'normalizer_sum': int(sum(ints12)),
            'semantics': 'total_slice_mass_divided_by_normalizer_sum_uniform_within_slice',
            'charge_num': exv12,
            'charge_den': int(S2),
            'split': exsp12,
            'iters': int(it12),
        })
    return out


def main():
    t0 = time.time()
    # Load existing checkpoint if any
    done = {}
    if CKPT_PATH.exists():
        for line in CKPT_PATH.read_text().splitlines():
            if not line.strip():
                continue
            e = json.loads(line)
            done[(tuple(e['rep']), e['t37'])] = e

    reps = [tuple(rep) for rep in f.orbit_reps(False)]
    todo = []
    for rep in reps:
        missing = [t37 for t37 in range(12) if (rep, t37) not in done or done[(rep, t37)]['charge_num'] >= S2]
        if missing:
            todo.append((rep, missing, TARGET))

    with LOG_PATH.open('a') as log_fp:
        def log(msg):
            print(msg, flush=True)
            log_fp.write(msg + '\n')
            log_fp.flush()

        log(f"=== Resume/Start N_slice={TARGET} (already done={len(done)}/576, reps_todo={len(todo)}) ===")
        if todo:
            with CKPT_PATH.open('a') as ck_fp, ProcessPoolExecutor(max_workers=2, initializer=_init_worker) as ex:
                for idx, batch in enumerate(ex.map(_solve_rep, todo), 1):
                    for e in batch:
                        done[(tuple(e['rep']), e['t37'])] = e
                        ck_fp.write(json.dumps(e) + '\n')
                    ck_fp.flush()
                    if idx % 4 == 0 or idx == len(todo):
                        u = sum(1 for e in done.values() if e['mode'] == 'uniform_base' and e['charge_num'] < S2)
                        m4 = sum(1 for e in done.values() if e['mode'] == 'm4_reweight' and e['charge_num'] < S2)
                        m12 = sum(1 for e in done.values() if e['mode'] == 'm12_reweight' and e['charge_num'] < S2)
                        fl = sum(1 for e in done.values() if e['charge_num'] >= S2)
                        log(f"  Reps {idx}/{len(todo)} | total={len(done)}/576 | uni={u} m4={m4} m12={m12} fail={fl} ({time.time()-t0:.1f}s)")

        if len(done) == 576:
            all_entries = sorted(done.values(), key=lambda e: (e['rep'], e['t37']))
            uni = [e for e in all_entries if e['mode'] == 'uniform_base']
            m4e = [e for e in all_entries if e['mode'] == 'm4_reweight']
            m12e = [e for e in all_entries if e['mode'] == 'm12_reweight']
            fails = [e for e in all_entries if e['charge_num'] >= S2]
            worst_all = max(all_entries, key=lambda e: e['charge_num'])
            out = {
                'schema': 'erdos203.wave3.noncube_m12_global_manifest.v1',
                'census': 'mixed100k',
                'N_slice': TARGET,
                'lower_bound_slice_only': TARGET + 1,
                'S': int(S),
                'S2': int(S2),
                'total_pairs': 576,
                'uniform_pass_count': sum(1 for e in uni if e['charge_num'] < S2),
                'm4_reweight_pass_count': sum(1 for e in m4e if e['charge_num'] < S2),
                'm12_reweight_pass_count': sum(1 for e in m12e if e['charge_num'] < S2),
                'fail_count': len(fails),
                'worst_uniform_pass': max(uni, key=lambda e: e['charge_num']) if uni else None,
                'worst_m4_pass': max(m4e, key=lambda e: e['charge_num']) if m4e else None,
                'worst_m12_pass': max(m12e, key=lambda e: e['charge_num']) if m12e else None,
                'worst_overall': worst_all,
                'elapsed_seconds': round(time.time() - t0, 2),
                'entries': all_entries,
            }
            OUT_PATH.write_text(json.dumps(out, indent=2))
            log(f"FINAL DONE -> {OUT_PATH} | uni={out['uniform_pass_count']} m4={out['m4_reweight_pass_count']} m12={out['m12_reweight_pass_count']} fail={len(fails)}")
            log(f"Worst overall: {worst_all['charge_num']}/{S2} at rep={worst_all['rep']} t37={worst_all['t37']} mode={worst_all['mode']} split={worst_all['split']}")


if __name__ == '__main__':
    main()
