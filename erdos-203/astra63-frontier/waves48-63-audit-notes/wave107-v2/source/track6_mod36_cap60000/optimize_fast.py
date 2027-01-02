import argparse
import json
import math
import time
from collections import defaultdict
from fractions import Fraction as F
import numpy as np

from screen_smooth_47 import peel, require
from verify_mod36_smooth53 import (
    D, FIXED, POINTS, allowed, coefficients, evaluate,
    factor_int, labels, norm, orbit_representatives, profile
)
from optimize_mod36 import build_fast_data, fast_eval_obj, round_weights, solve_orbit_lp


def caps_from_weights(groups, weights):
    caps = {}
    for t in set().union(*groups):
        counts = [0] * t[0]
        for c, w in zip(labels(t), weights):
            counts[c] += w
        caps[t] = max(counts) / D
    return caps


def fast_optimize_one(rows, cap, init_anchors, init_weights, outer_rounds=2, inner_rounds=30, solve_final_lps=True):
    t0 = time.time()
    sub = {p: e for p, e in rows.items() if e <= cap}
    live, rounds = peel(sub)
    core = {p: sub[p] for p in sorted(live)}
    reps = orbit_representatives(core)
    pts_cache = {rep: [i for i in range(len(POINTS)) if allowed(i, rep)] for rep in reps}
    primes, p_info, all_qs, q_eligible, q_all = build_fast_data(core)

    anchors = defaultdict(list)
    used = set()
    for q in sorted(init_anchors):
        if q not in all_qs:
            continue
        dirs = set()
        for p in init_anchors[q]:
            if p in core and p not in FIXED and p not in used:
                if p_info[p][0] % q == 0 and p_info[p][0] % (q * q) != 0:
                    d = norm(p, p_info[p][0], q)
                    if d not in dirs and len(dirs) < q - 1:
                        dirs.add(d)
                        anchors[q].append(p)
                        used.add(p)

    # Also build p_dir
    p_dir = {}
    for p in primes:
        for q, a, d in p_info[p][3]:
            p_dir[(p, q)] = d

    # Initial caps from init_weights on worst orbit
    groups0 = coefficients(core, {q: ps for q, ps in anchors.items() if ps})
    init_vals = [float(evaluate(groups0, rep, w)) for rep, w in zip(reps, init_weights)]
    worst_idx = int(np.argmax(init_vals))
    caps_list = [caps_from_weights(groups0, w) for w in init_weights]
    print(f"[cap={cap}] init raw={len(sub)} live={len(core)} anc={sum(len(v) for v in anchors.values())} "
          f"worst_init_w={init_vals[worst_idx]:.12f} (orbit {worst_idx})", flush=True)

    # Also fix the bug in optimize_mod36 where a prime in another q's anchors wasn't re-evaluated cleanly
    # Actually we also want a second pass checking "move p from q1 to q2" and "k_q >= 2 greedy".
    def coord_descent(caps_target, max_ir):
        for ir in range(max_ir):
            improved = False
            for q in reversed(all_qs):
                other_meta = {}
                killed_other = set()
                for qq, ps in anchors.items():
                    if qq == q or not ps:
                        continue
                    killed_other.update(ps)
                    k = len(ps)
                    if k == 1:
                        other_meta[qq] = (1, p_dir[(ps[0], qq)], qq / (qq - 1.0))
                    else:
                        other_meta[qq] = (k, None, qq / (qq - k + 1.0))

                A_no = B_no = C_no = 0.0
                q_primes_abc = defaultdict(lambda: [0.0, 0.0, 0.0])
                q_elig_best = {}

                for p in primes:
                    if p in killed_other:
                        continue
                    e, t, grp, qs, base_c = p_info[p]
                    c = base_c
                    has_q = False
                    dq = None
                    aq = 0
                    for qq, a, d in qs:
                        if qq == q:
                            has_q = True
                            dq = d
                            aq = a
                            continue
                        m = other_meta.get(qq)
                        if m is not None:
                            k, d0, fac = m
                            if k > 1 or d == d0:
                                c *= fac
                    w = c * caps_target.get(t, 1.0)
                    if not has_q:
                        if grp == 0: A_no += w
                        elif grp == 1: B_no += w
                        else: C_no += w
                    else:
                        q_primes_abc[dq][grp] += w
                        if aq == 1:
                            abc = [0.0, 0.0, 0.0]
                            abc[grp] = w
                            cur = q_elig_best.get(dq)
                            if cur is None or w > cur[0]:
                                q_elig_best[dq] = (w, p, abc)

                tot_q = [0.0, 0.0, 0.0]
                for abc in q_primes_abc.values():
                    tot_q[0] += abc[0]
                    tot_q[1] += abc[1]
                    tot_q[2] += abc[2]

                def score_abc(A, B, C):
                    return A + B + C - A * B

                best_score = score_abc(A_no + tot_q[0], B_no + tot_q[1], C_no + tot_q[2])
                best_ps = []

                fac1 = q / (q - 1.0)
                for dq, (w, p, abc) in q_elig_best.items():
                    d_abc = q_primes_abc[dq]
                    A = A_no + (tot_q[0] - d_abc[0]) + (d_abc[0] - abc[0]) * fac1
                    B = B_no + (tot_q[1] - d_abc[1]) + (d_abc[1] - abc[1]) * fac1
                    C = C_no + (tot_q[2] - d_abc[2]) + (d_abc[2] - abc[2]) * fac1
                    sc = score_abc(A, B, C)
                    if sc < best_score - 1e-13:
                        best_score = sc
                        best_ps = [p]

                if len(q_elig_best) >= 2:
                    B_est = B_no + tot_q[1]
                    A_est = A_no + tot_q[0]
                    for _pass in range(2):
                        cand = []
                        for dq, (w, p, abc) in q_elig_best.items():
                            sc_p = (1.0 - B_est) * abc[0] + (1.0 - A_est) * abc[1] + abc[2]
                            cand.append((sc_p, p, abc))
                        cand.sort(reverse=True)
                        max_k = min(q - 1, len(cand))
                        sa = cand[0][2][0]; sb = cand[0][2][1]; sc_ = cand[0][2][2]
                        best_k_b = B_est
                        best_k_a = A_est
                        for k in range(2, max_k + 1):
                            abc = cand[k - 1][2]
                            sa += abc[0]; sb += abc[1]; sc_ += abc[2]
                            fack = q / (q - k + 1.0)
                            A = A_no + (tot_q[0] - sa) * fack
                            B = B_no + (tot_q[1] - sb) * fack
                            C = C_no + (tot_q[2] - sc_) * fack
                            sc = score_abc(A, B, C)
                            if sc < best_score - 1e-13:
                                best_score = sc
                                best_ps = [x[1] for x in cand[:k]]
                                best_k_a, best_k_b = A, B
                        A_est, B_est = best_k_a, best_k_b

                if set(best_ps) != set(anchors.get(q, [])):
                    anchors[q] = best_ps
                    improved = True
            if not improved:
                break

    for out_r in range(outer_rounds):
        # Optimize against the worst orbit's caps
        coord_descent(caps_list[worst_idx], inner_rounds)
        clean = {q: sorted(ps) for q, ps in sorted(anchors.items(), reverse=True) if ps}
        groups = coefficients(core, clean)
        vals = [fast_eval_obj(primes, p_info, clean, caps_list[k])[0] for k in range(len(reps))]
        worst_idx = int(np.argmax(vals))
        print(f"  outer {out_r+1} (old weights): anc={sum(len(v) for v in clean.values())} "
              f"worst={vals[worst_idx]:.12f} (orbit {worst_idx}) t={time.time()-t0:.1f}s", flush=True)

        if solve_final_lps and out_r == outer_rounds - 1:
            # Solve LP on worst orbit first, then if close or needed, all 12 orbits
            v0, c0, r0 = solve_orbit_lp(groups, reps[worst_idx], pts_cache, None)
            caps_list[worst_idx] = c0
            print(f"  LP worst orbit {worst_idx}: {v0:.12f} t={time.time()-t0:.1f}s", flush=True)

    # Final exact LP + exact Fraction evaluation on ALL 12 orbits
    clean = {q: sorted(ps) for q, ps in sorted(anchors.items(), reverse=True) if ps}
    groups = coefficients(core, clean)
    weights = []
    exact_vals = []
    for k, rep in enumerate(reps):
        if solve_final_lps:
            vk, ck, rk = solve_orbit_lp(groups, rep, pts_cache, None)
            w = round_weights(pts_cache[rep], rk)
        else:
            w = init_weights[k]
        ev = evaluate(groups, rep, w)
        weights.append(w)
        exact_vals.append(ev)
        print(f"    orbit {k:2d} {rep}: {float(ev):.12f}", flush=True)
    exact_worst = max(exact_vals)
    exact_idx = exact_vals.index(exact_worst)
    # Also report A, B, C breakdown on worst orbit
    caps_w = caps_from_weights(groups, weights[exact_idx])
    _, Aw, Bw, Cw = fast_eval_obj(primes, p_info, clean, caps_w)
    print(f"[cap={cap}] EXACT worst={float(exact_worst):.12f} ({exact_worst}) at orbit {exact_idx} "
          f"A={Aw:.6f} B={Bw:.6f} C={Cw:.6f} escape={float(1-exact_worst):.12f} t={time.time()-t0:.1f}s", flush=True)
    return {
        'cap': cap,
        'raw_primes': len(sub),
        'live_primes': len(core),
        'peel_levels': [len(r) for r in rounds],
        'anchors': clean,
        'weights': weights,
        'worst_exact_num': str(exact_worst.numerator),
        'worst_exact_den': str(exact_worst.denominator),
        'worst_float': float(exact_worst),
        'worst_orbit': list(reps[exact_idx]),
        'A_float': Aw,
        'B_float': Bw,
        'C_float': Cw,
        'n_anchors': sum(len(v) for v in clean.values()),
        'n_coords': len(clean),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('caps', nargs='+', type=int)
    ap.add_argument('--outer', type=int, default=2)
    ap.add_argument('--inner', type=int, default=30)
    ap.add_argument('--no-lp', action='store_true')
    args = ap.parse_args()

    rows = dict(map(int, line.split()) for line in open('order60000_pool.txt'))
    init_anc = {int(q): ps for q, ps in json.load(open('order35000_mod36.json'))['anchors'].items()}
    init_weights = json.load(open('smooth53_mod36.json'))['weights']

    for cap in args.caps:
        res = fast_optimize_one(rows, cap, init_anc, init_weights,
                                outer_rounds=args.outer, inner_rounds=args.inner,
                                solve_final_lps=not args.no_lp)
        out = f'opt_cap{cap}_mod36.json'
        json.dump(res, open(out, 'w'), separators=(',', ':'))
        print(f"Saved {out}", flush=True)
        init_anc = {int(q): ps for q, ps in res['anchors'].items()}
        init_weights = res['weights']


if __name__ == '__main__':
    main()
