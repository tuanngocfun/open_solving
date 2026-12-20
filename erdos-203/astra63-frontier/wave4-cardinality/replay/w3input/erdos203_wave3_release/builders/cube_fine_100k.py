import sys
import time
import json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
import numpy as np
from scipy.optimize import linprog

base = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(base/'publish/replay/mod144'), str(base/'mod3_next')]

import frontier_base as f
from tail144 import exact_tail
from verify144 import max_splits, S
from anchor_projection import solve

OUT_DIR = Path('/tmp/wave3')
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG_PATH = OUT_DIR / 'cube_fine_100k.log'
SUMMARY_PATH = OUT_DIR / 'cube_fine_100k_summary.json'

class TeeLogger:
    def __init__(self, path):
        self.f = open(path, 'w')
    def log(self, msg=''):
        print(msg, flush=True)
        self.f.write(msg + '\n')
        self.f.flush()
    def close(self):
        self.f.close()

logger = TeeLogger(LOG_PATH)

def diag_synth(W_real, far, split):
    out = []
    for g in range(3):
        vals = W_real[g]
        fg = far[g]
        n_gt = sum(1 for v in vals if v > fg)
        n_ge = sum(1 for v in vals if v >= fg)
        sp = split[g]
        synth_used = max(0, sp - n_ge)
        out.append({
            'split': int(sp),
            'real_total': int(len(vals)),
            'real_gt_far': int(n_gt),
            'real_ge_far': int(n_ge),
            'synth_used': int(synth_used),
            'far': int(fg),
        })
    return out

def verify_h_transport(R0, tail5, rep=(0, 0, 3, 0, 0), h=(3, 6)):
    """Verify H-transport invariance numerically on the full 144x144 grid."""
    t0 = time.time()
    M = f.M  # 144
    dx, dy = h
    assert dx % 3 == 0 and dy % 3 == 0, "h must be in H = (3Z/144Z)^2"
    orders = tuple(t[0] for t in f.base.values())
    oh = f.offset(dx, dy)
    rep_t = tuple((r + o) % mod for r, o, mod in zip(rep, oh, orders))

    # 1. Verify K = <(12, 24)> preserves (x%m, y%m) for m in {3, 4, 6, 12}
    grid = np.array(f.TORUS, dtype=np.int64)
    gx, gy = grid[:, 0], grid[:, 1]
    k_ok = {}
    for m in (3, 4, 6, 12):
        ok = True
        for kx, ky in f.K:
            if not (np.array_equal((gx + kx) % M % m, gx % m) and np.array_equal((gy + ky) % M % m, gy % m)):
                ok = False
                break
        k_ok[str(m)] = ok
        assert ok, f"K invariance failed for m={m}"

    # 2. Verify h + safe_T(rep) == safe_T(rep + offset(h)) on full 144x144 grid
    safe_r = {(x, y) for x, y in f.TORUS if (x % 3 or y % 3) and all(a != b for a, b in zip(f.offset(x, y), rep))}
    safe_rt = {(x, y) for x, y in f.TORUS if (x % 3 or y % 3) and all(a != b for a, b in zip(f.offset(x, y), rep_t))}
    translated = {((x + dx) % M, (y + dy) % M) for x, y in safe_r}
    assert translated == safe_rt, "h + safe_T(rep) != safe_T(rep + offset(h))"

    # 3. Verify mod-3 slice preservation under h
    mod3_preserved = all(((x + dx) % M % 3, (y + dy) % M % 3) == (x % 3, y % 3) for x, y in safe_r)
    assert mod3_preserved

    # 4. Non-uniform mod-12 measure mu on safe_T(rep), transported h_* mu on safe_T(rep_t)
    sr_list = sorted(safe_r)
    sr_x = np.array([p[0] for p in sr_list], dtype=np.int64)
    sr_y = np.array([p[1] for p in sr_list], dtype=np.int64)
    sr_s12 = (sr_x % 12) * 12 + (sr_y % 12)
    slice_w = np.array([100 + (s * 37 + 13) % 97 for s in range(144)], dtype=np.int64)
    mu_w = slice_w[sr_s12]

    srt_x = (sr_x + dx) % M
    srt_y = (sr_y + dy) % M
    profiles_to_check = sorted({(t, lock) for p, e, g, t, c, lock in R0} | {(t, False) for g, t, c in tail5})
    mismatches_unlocked = 0
    mismatches_locked = 0
    checked_unlocked = 0
    checked_locked = 0
    max_shift_check_ok = True
    for t, lock in profiles_to_check:
        g, a, b = t
        idx1 = (a * sr_x + b * sr_y) % g
        idx2 = (a * srt_x + b * srt_y) % g
        h1 = np.bincount(idx1, weights=mu_w, minlength=g).astype(np.int64)
        h2 = np.bincount(idx2, weights=mu_w, minlength=g).astype(np.int64)
        shift = (a * dx + b * dy) % g
        if lock and g % 3 == 0:
            assert shift % 3 == 0, f"Lock shift not divisible by 3: t={t}, h={h}, shift={shift}"
        adm = list(f.admissible(t, True, lock))
        m1 = int(h1[adm].max())
        m2 = int(h2[adm].max())
        if m1 != m2:
            if lock:
                mismatches_locked += 1
            else:
                mismatches_unlocked += 1
        if lock:
            checked_locked += 1
        else:
            checked_unlocked += 1
        if not np.array_equal(h2, np.roll(h1, shift)):
            max_shift_check_ok = False

    assert mismatches_unlocked == 0 and mismatches_locked == 0 and max_shift_check_ok

    # 5. Quotient Q x 12 == full 144x144 grid
    q_cells = f.safe_cells(True, rep)
    qx = np.array([p[0] for p in q_cells], dtype=np.int64)
    qy = np.array([p[1] for p in q_cells], dtype=np.int64)
    qs12 = (qx % 12) * 12 + (qy % 12)
    qw = slice_w[qs12]
    assert len(q_cells) * 12 == len(safe_r)
    assert int(qw.sum()) * 12 == int(mu_w.sum())
    q_mismatches = 0
    for t, lock in profiles_to_check:
        g, a, b = t
        idx_f = (a * sr_x + b * sr_y) % g
        idx_q = (a * qx + b * qy) % g
        hf = np.bincount(idx_f, weights=mu_w, minlength=g).astype(np.int64)
        hq = np.bincount(idx_q, weights=qw, minlength=g).astype(np.int64)
        if not np.array_equal(hf, 12 * hq):
            q_mismatches += 1
    assert q_mismatches == 0

    dt = time.time() - t0
    return {
        'rep': list(rep),
        'h': list(h),
        'offset_h': list(oh),
        'rep_transported': list(rep_t),
        'full_grid_safe_cells_rep': len(safe_r),
        'full_grid_safe_cells_transported': len(safe_rt),
        'quotient_safe_cells_rep': len(q_cells),
        'k_coset_slice_constant': k_ok,
        'mod3_slice_preserved': mod3_preserved,
        'exact_histogram_roll_identity': max_shift_check_ok,
        'profiles_checked_total': len(profiles_to_check),
        'profiles_checked_unlocked': checked_unlocked,
        'profiles_checked_locked': checked_locked,
        'mismatches_unlocked': mismatches_unlocked,
        'mismatches_locked': mismatches_locked,
        'quotient_x12_mismatches': q_mismatches,
        'time_s': round(dt, 2),
    }

def build_cube_orbit_model(rep, m, rows_by_g, tails_by_g):
    cells = f.safe_cells(True, rep)
    pts = np.asarray(cells, dtype=np.int64)
    x, y = pts.T
    s_idx = (x % m) * m + (y % m)
    active_slices = [int(s) for s in range(m * m) if np.any(s_idx == s)]
    dim = len(active_slices)
    src = np.asarray([(s_idx == s).astype(np.int64) for s in active_slices], dtype=np.int64)
    totals = [int(v.sum()) for v in src]
    tot_arr = np.asarray(totals, dtype=np.float64)
    n_cells = len(cells)

    @lru_cache(None)
    def matters(t, lock):
        h, a, b = t
        idx = (a * x + b * y) % h
        mat = np.zeros((h, dim), dtype=np.int64)
        for i, v in enumerate(src):
            np.add.at(mat[:, i], idx, v)
        adm = list(f.admissible(t, True, lock))
        return mat[adm]

    @lru_cache(None)
    def norm_mat(t, lock):
        return matters(t, lock) / tot_arr

    def arrays(data, locked_flag):
        Q = []
        for item in data:
            if locked_flag:
                t, c, lock = item
            else:
                t, c = item
                lock = False
            Q.append(norm_mat(t, lock) * float(c))
        counts = np.array([len(v) for v in Q], dtype=np.int64)
        pos = np.cumsum(np.r_[0, counts])[:-1]
        return np.concatenate(Q), pos, np.repeat(np.arange(len(Q)), counts)

    mats = [arrays(v, True) for v in rows_by_g]
    tmat = [arrays(v, False) for v in tails_by_g]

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

    def exact_verify_rank(integers, N_max=15000):
        totalw = sum(integers)
        assert min(integers) >= 0 and totalw > 0
        D = lcm(*totals)
        prim = [(D // t) * wi for t, wi in zip(totals, integers)]
        use_i64 = (max(prim) * n_cells < (1 << 62))
        prim_arr = np.asarray(prim, dtype=np.int64) if use_i64 else None
        @lru_cache(None)
        def charge_mass(t, lock):
            tab = matters(t, lock)
            if use_i64:
                return int((tab @ prim_arr).max())
            return max(sum(int(xv) * zv for xv, zv in zip(row, prim)) for row in tab)
        def exact_one(t, c, lock):
            return -(-(c.numerator * S * charge_mass(t, lock)) // (c.denominator * D * totalw))
        far = [max(exact_one(t, c, False) for t, c in tt) for tt in tails_by_g]
        W_real = [[exact_one(t, c, lock) for t, c, lock in rr] for rr in rows_by_g]
        W = [W_real[g] + [far[g]] * N_max for g in range(3)]
        assert max_splits(W, N_max)[0] >= S * S
        lo, hi = 0, N_max
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if max_splits(W, mid)[0] < S * S:
                lo = mid
            else:
                hi = mid
        at_lo = max_splits(W, lo)
        at_hi = max_splits(W, hi)
        return {
            'lo': int(lo),
            'hi': int(hi),
            'at_lo': (int(at_lo[0]), tuple(int(v) for v in at_lo[1])),
            'at_hi': (int(at_hi[0]), tuple(int(v) for v in at_hi[1])),
            'far': [int(v) for v in far],
            'synth_at_lo': diag_synth(W_real, far, at_lo[1]),
            'synth_at_hi': diag_synth(W_real, far, at_hi[1]),
            'D': int(D),
            'totalw': int(totalw),
            'int64_dot': use_i64,
        }

    def solve_tr(N, w_init=None, max_iters=120, radius0=0.08):
        w_center = (tot_arr / tot_arr.sum()) if w_init is None else w_init.copy()
        w_center = np.maximum(0.0, w_center)
        w_center /= w_center.sum()
        val, plane, split = oracle(w_center, N)
        cuts = [np.r_[plane, -1.0]]
        ub_best = val
        sp_best = split
        radius = radius0
        it = 0
        for it in range(1, max_iters + 1):
            bounds = [(max(0.0, w_center[i] - radius), min(1.0, w_center[i] + radius)) for i in range(dim)] + [(0.0, None)]
            res = linprog(
                np.r_[np.zeros(dim), 1.0],
                A_ub=np.asarray(cuts), b_ub=np.zeros(len(cuts)),
                A_eq=[np.r_[np.ones(dim), 0.0]], b_eq=[1.0],
                bounds=bounds, method='highs'
            )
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
                sp_best = split
                if pred_drop > 1e-12 and actual_drop > 0.3 * pred_drop:
                    radius = min(0.5, radius * 1.4)
            else:
                radius = max(1e-5, radius * 0.5)
            if pred_drop < 1e-6 and radius < 2e-4:
                break
        return w_center, ub_best, sp_best, it

    return {
        'active_slices': active_slices,
        'totals': totals,
        'tot_arr': tot_arr,
        'dim': dim,
        'oracle': oracle,
        'solve_tr': solve_tr,
        'exact_verify_rank': exact_verify_rank,
    }

def map_weights(w_coarse, m_coarse, active_coarse, m_fine, active_fine, totals_fine):
    coarse_idx = {s: i for i, s in enumerate(active_coarse)}
    sub_mass = [0] * len(active_coarse)
    parent = []
    for s in active_fine:
        xf, yf = s // m_fine, s % m_fine
        sc = (xf % m_coarse) * m_coarse + (yf % m_coarse)
        parent.append(coarse_idx[sc])
    for i, t in enumerate(totals_fine):
        sub_mass[parent[i]] += t
    w_fine = np.zeros(len(active_fine), dtype=np.float64)
    for i, t in enumerate(totals_fine):
        pi = parent[i]
        w_fine[i] = w_coarse[pi] * (t / sub_mass[pi])
    return w_fine / w_fine.sum()

def quantize(w, scale=10**8):
    ints = [max(0, int(round(float(a) * scale))) for a in w]
    if sum(ints) == 0:
        raise ValueError("All quantized weights are zero")
    return ints

def main():
    t_start = time.time()
    logger.log("=== WAVE 3: CUBE m=4 and m=12 TRANSPORTED SLICE REWEIGHTING (all-groups 100k) ===")
    raw40 = exact_tail(f.fl, 40000)[0]
    raw100 = exact_tail(f.fl, 100000)[0]
    th = {k: min(F(9, 10) * raw40[k], raw100[k]) for k in raw40}
    extra = tuple(sorted(tuple(x) for x in json.loads(Path('/tmp/extra_allgroups_100k.json').read_text())))
    tail5 = f.tails_for(th)
    R0 = f.finite_profiles(extra)
    logger.log(f"Loaded all-groups 100k: extra={len(extra)} genuine primes, R0={len(R0)} profiles, tail5={len(tail5)} ({time.time()-t_start:.2f}s)")

    rows_by_g = [[] for _ in range(3)]
    for p, e, g, t, c, lock in R0:
        rows_by_g[g].append((t, c, lock))
    tails_by_g = [[] for _ in range(3)]
    for g, t, c in tail5:
        tails_by_g[g].append((t, c))

    base_sum = json.loads(Path('/tmp/allgroups_100k_summary.json').read_text())
    base_m3_lb = base_sum['cube_reweight']['LB']
    logger.log(f"Baseline Cube 8-slice mod-3 LB = {base_m3_lb} (worst orbit {base_sum['cube_reweight']['worst_orbit']}, rank_lo={base_sum['cube_reweight']['rank_lo']})")

    # 1. Exact H-transport verification on full 144x144 grid
    logger.log("\n--- [1. H-TRANSPORT INVARIANCE VERIFICATION ON FULL 144x144 GRID] ---")
    h_ver = verify_h_transport(R0, tail5, rep=(0, 0, 3, 0, 0), h=(3, 6))
    logger.log(
        f"rep={h_ver['rep']}, h={h_ver['h']}, offset(h)={h_ver['offset_h']}, rep'={h_ver['rep_transported']}\n"
        f"  |safe_T(rep)|={h_ver['full_grid_safe_cells_rep']}, |safe_T(rep')|={h_ver['full_grid_safe_cells_transported']}, |Q_safe|={h_ver['quotient_safe_cells_rep']}\n"
        f"  K-coset slice constant (m=3,4,6,12): {h_ver['k_coset_slice_constant']}\n"
        f"  mod-3 slice preserved: {h_ver['mod3_slice_preserved']}, exact histogram roll: {h_ver['exact_histogram_roll_identity']}\n"
        f"  profiles checked: {h_ver['profiles_checked_total']} (unlocked={h_ver['profiles_checked_unlocked']}, locked={h_ver['profiles_checked_locked']})\n"
        f"  mismatches: unlocked={h_ver['mismatches_unlocked']}, locked={h_ver['mismatches_locked']}, Q*12={h_ver['quotient_x12_mismatches']} ({h_ver['time_s']:.2f}s)"
    )

    reps = list(f.orbit_reps(True))
    SCALE = 10**8
    summary = {
        'extra_count': len(extra),
        'R0_count': len(R0),
        'tail5_count': len(tail5),
        'S': S,
        'weight_scale': SCALE,
        'baseline_m3_LB': base_m3_lb,
        'h_transport_verification': h_ver,
        'm4': {'orbits': {}},
        'm12': {'orbits': {}},
    }

    # 2. Cube m=4 (16-slice)
    logger.log("\n--- [2. CUBE m=4 (16-SLICE) TR-STABILIZED REWEIGHTING: 16 ORBITS x 32 MASKS] ---")
    t_m4 = time.time()
    ranks_m4 = {}
    m3_cache = {}
    m4_cache = {}

    for idx, r in enumerate(reps, 1):
        to = time.time()
        mod3_ref = build_cube_orbit_model(r, 3, rows_by_g, tails_by_g)
        w3_opt, _, _, _ = mod3_ref['solve_tr'](5150, max_iters=60, radius0=0.10)
        ex3 = mod3_ref['exact_verify_rank'](quantize(w3_opt, SCALE))

        mod4 = build_cube_orbit_model(r, 4, rows_by_g, tails_by_g)
        target_N = 5500
        w4, ub4, sp4, it4 = mod4['solve_tr'](target_N, max_iters=100, radius0=0.08)
        ex4 = mod4['exact_verify_rank'](quantize(w4, SCALE))
        if abs((ex4['lo'] + 1) - target_N) > 50:
            w4_2, ub4_2, sp4_2, it4_2 = mod4['solve_tr'](ex4['lo'] + 1, w_init=w4, max_iters=80, radius0=0.05)
            ex4_2 = mod4['exact_verify_rank'](quantize(w4_2, SCALE))
            if (ex4_2['lo'], -ex4_2['at_lo'][0]) > (ex4['lo'], -ex4['at_lo'][0]):
                w4, ub4, sp4, it4, ex4 = w4_2, ub4_2, sp4_2, it4 + it4_2, ex4_2
        ints4 = quantize(w4, SCALE)
        ranks_m4[r] = ex4['lo']
        m3_cache[r] = (ex3['lo'], w3_opt, mod3_ref['active_slices'])
        m4_cache[r] = (ex4['lo'], w4, mod4['active_slices'])
        dt_o = time.time() - to
        logger.log(
            f"  [m=4 {idx:2d}/16] {r} (dim={mod4['dim']}, D={ex4['D']}): rank_lo={ex4['lo']} (m3={ex3['lo']}, {ex4['lo']-ex3['lo']:+d}) "
            f"| at_lo={ex4['at_lo']} | margin={S*S - ex4['at_lo'][0]} | it={it4} | {dt_o:.1f}s"
        )
        summary['m4']['orbits'][str(r)] = {
            'rep': list(r),
            'dim': mod4['dim'],
            'm3_rank_lo': ex3['lo'],
            'rank_lo': ex4['lo'],
            'rank_hi': ex4['hi'],
            'at_lo': [ex4['at_lo'][0], list(ex4['at_lo'][1])],
            'at_hi': [ex4['at_hi'][0], list(ex4['at_hi'][1])],
            'margin_lo': int(S * S - ex4['at_lo'][0]),
            'margin_hi': int(ex4['at_hi'][0] - S * S),
            'far': ex4['far'],
            'synth_at_lo': ex4['synth_at_lo'],
            'synth_at_hi': ex4['synth_at_hi'],
            'D': ex4['D'],
            'totalw': ex4['totalw'],
            'weights': {str(s): int(v) for s, v in zip(mod4['active_slices'], ints4)},
            'totals': {str(s): int(t) for s, t in zip(mod4['active_slices'], mod4['totals'])},
            'iters': it4,
            'time_s': round(dt_o, 2),
        }

    ans_m4, masks_m4 = solve(True, ranks_m4, keep5=False)
    dt_m4 = time.time() - t_m4
    worst_m4 = min(ranks_m4, key=ranks_m4.get)
    w_m4_data = summary['m4']['orbits'][str(worst_m4)]
    binding_m4 = [[int(m[0]), int(m[1]), str(m[2])] for m in masks_m4 if m[0] <= ans_m4[0] + 2]
    logger.log(f"\n>>> [CUBE m=4 RESULT] LB = {ans_m4[0] + 1} (vs m=3 {base_m3_lb}, {ans_m4[0] + 1 - base_m3_lb:+d}) | ans={ans_m4} | time={dt_m4:.2f}s")
    logger.log(f"  worst orbit: {worst_m4}, rank_lo={w_m4_data['rank_lo']}, at_lo={w_m4_data['at_lo']}, margin_lo={w_m4_data['margin_lo']}")
    logger.log(f"  binding masks (<= min+2): {binding_m4[:6]}")
    summary['m4'].update({
        'LB': int(ans_m4[0] + 1),
        'ans': [int(ans_m4[0]), int(ans_m4[1]), list(ans_m4[2]), list(ans_m4[3]), int(ans_m4[4])],
        'worst_orbit': list(worst_m4),
        'binding_masks': binding_m4[:10],
        'time_s': round(dt_m4, 2),
    })
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2))

    # 3. Cube m=12 (78-80 active slices)
    logger.log("\n--- [3. CUBE m=12 (MOD-12 SLICE) TR-STABILIZED REWEIGHTING: 16 ORBITS x 32 MASKS] ---")
    t_m12 = time.time()
    ranks_m12 = {}

    for idx, r in enumerate(reps, 1):
        to = time.time()
        m3_lo, w3_opt, act3 = m3_cache[r]
        m4_lo, w4_opt, act4 = m4_cache[r]

        mod12 = build_cube_orbit_model(r, 12, rows_by_g, tails_by_g)
        w12_from_3 = map_weights(w3_opt, 3, act3, 12, mod12['active_slices'], mod12['totals'])
        w12_from_4 = map_weights(w4_opt, 4, act4, 12, mod12['active_slices'], mod12['totals'])

        target_N = max(m3_lo, m4_lo) + 1
        v3 = mod12['oracle'](w12_from_3, target_N)[0]
        v4 = mod12['oracle'](w12_from_4, target_N)[0]
        w_init = w12_from_3 if v3 <= v4 else w12_from_4
        init_src = 'm3' if v3 <= v4 else 'm4'

        w12, ub12, sp12, it12 = mod12['solve_tr'](target_N, w_init=w_init, max_iters=110, radius0=0.06)
        ex12 = mod12['exact_verify_rank'](quantize(w12, SCALE))
        # One refinement pass at exact frontier ex12['lo'] + 1
        next_N = ex12['lo'] + 1
        w12_2, ub12_2, sp12_2, it12_2 = mod12['solve_tr'](next_N, w_init=w12, max_iters=90, radius0=0.04)
        ex12_2 = mod12['exact_verify_rank'](quantize(w12_2, SCALE))
        if (ex12_2['lo'], -ex12_2['at_lo'][0]) > (ex12['lo'], -ex12['at_lo'][0]):
            w12, ub12, sp12, it12, ex12 = w12_2, ub12_2, sp12_2, it12 + it12_2, ex12_2

        ints12 = quantize(w12, SCALE)
        ranks_m12[r] = ex12['lo']
        dt_o = time.time() - to
        logger.log(
            f"  [m=12 {idx:2d}/16] {r} (dim={mod12['dim']}, D={ex12['D']}, init={init_src}): rank_lo={ex12['lo']} "
            f"(m3={m3_lo}, m4={m4_lo}, {ex12['lo']-m3_lo:+d} vs m3) "
            f"| at_lo={ex12['at_lo']} | margin={S*S - ex12['at_lo'][0]} | it={it12} | {dt_o:.1f}s"
        )
        summary['m12']['orbits'][str(r)] = {
            'rep': list(r),
            'dim': mod12['dim'],
            'init_src': init_src,
            'm3_rank_lo': m3_lo,
            'm4_rank_lo': m4_lo,
            'rank_lo': ex12['lo'],
            'rank_hi': ex12['hi'],
            'at_lo': [ex12['at_lo'][0], list(ex12['at_lo'][1])],
            'at_hi': [ex12['at_hi'][0], list(ex12['at_hi'][1])],
            'margin_lo': int(S * S - ex12['at_lo'][0]),
            'margin_hi': int(ex12['at_hi'][0] - S * S),
            'far': ex12['far'],
            'synth_at_lo': ex12['synth_at_lo'],
            'synth_at_hi': ex12['synth_at_hi'],
            'D': ex12['D'],
            'totalw': ex12['totalw'],
            'weights': {str(s): int(v) for s, v in zip(mod12['active_slices'], ints12)},
            'totals': {str(s): int(t) for s, t in zip(mod12['active_slices'], mod12['totals'])},
            'iters': it12,
            'time_s': round(dt_o, 2),
        }
        SUMMARY_PATH.write_text(json.dumps(summary, indent=2))

    ans_m12, masks_m12 = solve(True, ranks_m12, keep5=False)
    dt_m12 = time.time() - t_m12
    worst_m12 = min(ranks_m12, key=ranks_m12.get)
    w_m12_data = summary['m12']['orbits'][str(worst_m12)]
    binding_m12 = [[int(m[0]), int(m[1]), str(m[2])] for m in masks_m12 if m[0] <= ans_m12[0] + 2]
    logger.log(f"\n>>> [CUBE m=12 RESULT] LB = {ans_m12[0] + 1} (vs m=3 {base_m3_lb}, {ans_m12[0] + 1 - base_m3_lb:+d}) | ans={ans_m12} | time={dt_m12:.2f}s")
    logger.log(f"  worst orbit: {worst_m12}, rank_lo={w_m12_data['rank_lo']}, at_lo={w_m12_data['at_lo']}, margin_lo={w_m12_data['margin_lo']}")
    logger.log(f"  binding masks (<= min+2): {binding_m12[:6]}")
    summary['m12'].update({
        'LB': int(ans_m12[0] + 1),
        'ans': [int(ans_m12[0]), int(ans_m12[1]), list(ans_m12[2]), list(ans_m12[3]), int(ans_m12[4])],
        'worst_orbit': list(worst_m12),
        'binding_masks': binding_m12[:10],
        'time_s': round(dt_m12, 2),
    })

    total_time = time.time() - t_start
    summary['total_time_s'] = round(total_time, 2)
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    logger.log(f"\nALL DONE in {total_time:.2f}s. Saved {SUMMARY_PATH} and {LOG_PATH}")
    logger.close()

if __name__ == '__main__':
    main()
