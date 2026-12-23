#!/usr/bin/env python3
"""Wave 23C-01: Tighten Survivor-Complement LP (q=5,7) with Exact Degree-3
Conditional Moments on u at delta = 3/20.

Computes exact degree-3 conditional moment upper bounds on u:
    E_S[prod_k C(T_k, r_k)] <= sum_{triple} D0 * alpha_B0b(H) * |H| / 20736
using compute_exact_alpha_for_H with zero hidden independence, solves the
tightened LP using SciPy HiGHS, quantizes and shifts the dual vector to exact
fractions.Fraction, and certifies feasibility across all 16,128 columns.
"""
import itertools
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import linprog

LP_DIR = Path("/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/work/lp")
BASE_AUDIT = LP_DIR.parents[1]
W15B03_DIR = str(
    BASE_AUDIT.parent
    / "w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
)
W18A05_DIR = str(BASE_AUDIT / "w18/Erdos203_Wave18_Council_Results/02_division2_explorations")

sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18A05_DIR)
import w15b03_affine_intersections as aff
import w18a05_joint_q57_block as w18

OUT_DIR = Path("/working_dir/c_1b948680095783de")
OUT_JSON = OUT_DIR / "w23c01_deg3_survivor_lp_results.json"

ETA = F(2257, 5184)
D0 = F(5184, 2257)
N_TOT = 20736
DELTA = F(3, 20)
BASELINE_TOTAL_EXACT = F(
    487510572404618631002368736981,
    987228088994700000000000000000,
)
DUAL_SCALE = 10 ** 12


def kernel_points_multi(mod_base, grads):
    """Exact homogeneous intersection of any number of linear constraints mod mod_base."""
    active = [(m, u, v) for (m, u, v) in grads if m != 1]
    if not active:
        return tuple((k, l) for k in range(mod_base) for l in range(mod_base))
    # Deduplicate constraints for speed
    active = sorted(set(active))
    pts = []
    for k in range(mod_base):
        for l in range(mod_base):
            if all((u * k + v * l) % m == 0 for m, u, v in active):
                pts.append((k, l))
    return tuple(pts)


def solve_dual_cutting_plane(A, Gf, b_vec, bounds, states, N, max_iter=150, add_k=100):
    active = set(np.linspace(0, 2 * N - 1, 300, dtype=int))
    active |= {i for i in range(2 * N) if sum(states[i % N]) <= 2}
    for it in range(max_iter):
        ids = sorted(active)
        sol = linprog(b_vec, A_ub=-A[ids], b_ub=-Gf[ids], bounds=bounds, method="highs-ds")
        if not sol.success:
            sol = linprog(b_vec, A_ub=-A, b_ub=-Gf, bounds=bounds, method="highs-ds")
            if not sol.success:
                raise RuntimeError(f"Direct HiGHS fallback failed: {sol.message}")
            return sol, it + 1, 2 * N, True
        slacks = A @ sol.x - Gf
        if float(slacks.min()) >= -1e-9:
            return sol, it + 1, len(active), False
        bad = np.where(slacks < -1e-9)[0]
        active.update(map(int, bad[np.argsort(slacks[bad])[:add_k]]))
    raise RuntimeError(f"Cutting plane did not converge in {max_iter} iterations")


def verify_dual_exact(y, B, E, states, U0, cond_specs, alpha_exact, delta, eta, extra_safe):
    """Independent 100% exact Fraction dual check across all 2*N = 16,128 columns."""
    if len(y) != len(B):
        raise ValueError(f"Dual length mismatch: {len(y)} != {len(B)}")
    if any(v < 0 for v in y[E:]):
        raise ValueError("Negative multiplier on inequality constraint")
    low = None
    low_info = None
    for i, st in enumerate(states):
        def m(exps):
            return math.prod(math.comb(x, k) for x, k in zip(st, exps))

        both = sum((v * sign * m(spec) for v, (spec, sign) in zip(y[1:], U0) if v), F(0))
        live = y[0] + both + sum(
            (v * m(spec) for v, spec in zip(y[1 + len(U0):], cond_specs) if v), F(0)
        )
        live -= max(F(0), (alpha_exact[i] - delta) / (1 - delta)) / eta
        slack = min(both, live)
        if low is None or slack < low:
            low = slack
            low_info = (st, "both" if both <= live else "live")
    if low < 0:
        raise ValueError(f"Negative dual slack {low} at {low_info}")
    raw_val = sum((f * g for f, g in zip(y, B)), F(0))
    total_val = min(F(1), raw_val + extra_safe / (1 - delta))
    return raw_val, total_val, low, low_info


def main():
    t0 = perf_counter()
    j = json.loads((LP_DIR / "constraints.json").read_text())
    cm_old = json.loads((LP_DIR / "conditional_moments.json").read_text())
    extra_j = json.loads((LP_DIR / "extra_safe.json").read_text())
    replay_j = json.loads((LP_DIR / "survivor_lp_replay.json").read_text())

    extra_safe = F(extra_j["safe_aff"])
    states = list(itertools.product(range(7), range(9), range(8), range(4), range(4)))
    N = len(states)
    assert j["states"] == [list(t) for t in states] and N == 8064

    # Reproduce the exact 5 groups from w18.enumerate_q57
    rows, good, tail, _ = w18.enumerate_q57(w18.N_CUT)
    assert len(rows) == 1089 and len(good) == 228
    head_ab = [g for g in good if g[3] <= 4 and g[4] <= 2]
    p5_top = [g for g in head_ab if g[5] == 1 and g[6] == 0]
    p7_top = [g for g in head_ab if g[5] == 0 and g[6] == 1]
    pm_top = [g for g in head_ab if g[5] == 1 and g[6] == 1]
    p5_c2 = [g for g in head_ab if g[5] == 2 and g[6] == 0]
    p7_d2 = [g for g in head_ab if g[5] == 0 and g[6] == 2]
    grps = [p5_top, p7_top, pm_top, p5_c2, p7_d2]
    ng = len(grps)
    assert [len(g) for g in grps] == [6, 8, 7, 3, 3]

    # Memoized exact subgroup caches
    k2_cache = {}
    k3_cache = {}
    alpha_cache = {}

    def cond_density_ub(row_tuple):
        g2_key = tuple(sorted(set(g[7] for g in row_tuple if g[7][0] != 1)))
        g3_key = tuple(sorted(set(g[8] for g in row_tuple if g[8][0] != 1)))
        if g2_key not in k2_cache:
            k2_cache[g2_key] = kernel_points_multi(16, g2_key)
        if g3_key not in k3_cache:
            k3_cache[g3_key] = kernel_points_multi(9, g3_key)
        hs2 = k2_cache[g2_key]
        hs3 = k3_cache[g3_key]
        hk = (hs2, hs3)
        if hk not in alpha_cache:
            alpha_cache[hk] = aff.compute_exact_alpha_for_H(hs2, hs3)
        return alpha_cache[hk] * D0 * F(len(hs2) * len(hs3), N_TOT)

    # Sanity-check: reproduce all 20 existing degree-1 and degree-2 conditional moments
    t_m12 = perf_counter()
    old_specs = [tuple(s) for s in cm_old["specs"]]
    old_B = [F(x) for x in cm_old["B"]]
    for spec, b_ref in zip(old_specs, old_B):
        group_choices = [itertools.combinations(grps[i], spec[i]) for i in range(ng)]
        tot = F(0)
        for combo in itertools.product(*group_choices):
            flat = tuple(g for sub in combo for g in sub)
            tot += cond_density_ub(flat)
        assert tot == b_ref, f"Mismatch on {spec}: got {tot}, ref {b_ref}"
    print(f"[Sanity] Reproduced all 20 existing deg-1/2 conditional moments EXACTLY in {perf_counter()-t_m12:.2f}s", flush=True)

    # Compute all 35 exact degree-3 conditional moments
    t_m3 = perf_counter()
    deg3_specs = []
    deg3_B = []
    deg3_counts = []
    for i in range(ng):
        for jj in range(i, ng):
            for l in range(jj, ng):
                v = [0] * ng
                v[i] += 1
                v[jj] += 1
                v[l] += 1
                spec = tuple(v)
                group_choices = [itertools.combinations(grps[k], spec[k]) for k in range(ng)]
                tot = F(0)
                cnt = 0
                for combo in itertools.product(*group_choices):
                    flat = tuple(g for sub in combo for g in sub)
                    tot += cond_density_ub(flat)
                    cnt += 1
                deg3_specs.append(spec)
                deg3_B.append(tot)
                deg3_counts.append(cnt)
    t_m3_elapsed = perf_counter() - t_m3
    print(
        f"[Deg-3] Computed {len(deg3_specs)} exact deg-3 conditional moments "
        f"({sum(deg3_counts)} row triples, {len(alpha_cache)} unique (H2,H3) subgroups) "
        f"in {t_m3_elapsed:.2f}s",
        flush=True,
    )

    # Compare degree-3 conditional moments vs unconditional upper bounds
    ub_lookup = {tuple(spec): F(val) for (spec, sign), val in zip(j["ub_specs"], j["b_ub_exact"]) if sign == 1}
    print("\n--- Degree-3 Conditional Moment Bounds vs Unconditional (D0 * B_uncond) ---")
    deg3_summary = []
    for spec, b_cond, cnt in zip(deg3_specs, deg3_B, deg3_counts):
        b_unc = ub_lookup.get(spec)
        d0_unc = D0 * b_unc if b_unc is not None else None
        tighter = (b_cond < d0_unc) if d0_unc is not None else None
        deg3_summary.append({
            "spec": list(spec),
            "num_triples": cnt,
            "cond_B_exact": str(b_cond),
            "cond_B_float": float(b_cond),
            "eta_times_cond_B_exact": str(ETA * b_cond),
            "uncond_B_exact": str(b_unc) if b_unc is not None else None,
            "uncond_B_float": float(b_unc) if b_unc is not None else None,
            "vs_D0_uncond_ratio": float(b_cond / d0_unc) if d0_unc is not None and d0_unc > 0 else None,
            "strictly_tighter_than_uncond_cap": (ETA * b_cond < b_unc) if b_unc is not None else None,
        })
        if spec == (0, 3, 0, 0, 0) or (b_unc is not None and ETA * b_cond < b_unc):
            print(
                f"  spec={list(spec)} triples={cnt:3d}  eta*cond={float(ETA*b_cond):.6f}  "
                f"uncond={float(b_unc):.6f}  (ratio={float(ETA*b_cond/b_unc):.4f})"
            )

    # Build full tightened LP at delta = 3/20
    U0 = [(tuple(x), 1) for x in j["eq_specs"]] + [(tuple(x), s) for x, s in j["ub_specs"]]
    cond_specs = old_specs + deg3_specs
    cond_B = old_B + deg3_B

    B = [ETA] + list(map(F, j["b_eq_exact"] + j["b_ub_exact"])) + [ETA * v for v in cond_B]
    E = 1 + len(j["eq_specs"])
    V = len(B)
    alpha_exact = [F(a) for a in j["alpha_exact"]]

    print(
        f"\n[LP] Building tightened LP: E={E}, uncond_ub={len(j['ub_specs'])}, "
        f"cond_deg12={len(old_specs)}, cond_deg3={len(deg3_specs)}, "
        f"total_dual_vars={V}, primal_cols={2*N}",
        flush=True,
    )
    t_lp = perf_counter()
    base_mat = [
        [s * math.prod(math.comb(x, k) for x, k in zip(st, spec)) for spec, s in U0]
        for st in states
    ]
    cond_mat = [
        [math.prod(math.comb(x, k) for x, k in zip(st, spec)) for spec in cond_specs]
        for st in states
    ]
    live = [[1] + a + c for a, c in zip(base_mat, cond_mat)]
    dead = [[0] + a + [0] * len(cond_specs) for a in base_mat]
    rows_lp = live + dead
    A = np.asarray(rows_lp, dtype=np.float64)
    b_vec = np.array([float(x) for x in B], dtype=np.float64)
    G = [max(F(0), (a - DELTA) / (1 - DELTA)) / ETA for a in alpha_exact] + [F(0)] * N
    Gf = np.array([float(x) for x in G], dtype=np.float64)
    bounds = [(None, None)] * E + [(0.0, None)] * (V - E)

    sol, n_iter, n_active, used_fallback = solve_dual_cutting_plane(A, Gf, b_vec, bounds, states, N)
    t_solve = perf_counter() - t_lp
    print(
        f"[LP] HiGHS cutting-plane solved in {t_solve:.2f}s "
        f"(iters={n_iter}, active={n_active}, fallback={used_fallback}, float_obj={sol.fun:.16f})",
        flush=True,
    )

    # Also run direct dense HiGHS solve to confirm optimality gap
    t_dense = perf_counter()
    sol_dense = linprog(b_vec, A_ub=-A, b_ub=-Gf, bounds=bounds, method="highs-ds")
    t_dense_s = perf_counter() - t_dense
    if sol_dense.success:
        print(f"[LP] Direct dense HiGHS optimum = {sol_dense.fun:.16f} ({t_dense_s:.2f}s)", flush=True)
        best_sol = sol_dense if sol_dense.fun <= sol.fun else sol
    else:
        print(f"[LP] Direct dense HiGHS note: {sol_dense.message}", flush=True)
        best_sol = sol

    # Rational quantization + exact shared mass-intercept shift
    S = DUAL_SCALE
    y = [F(round(float(v) * S), S) for v in best_sol.x[:E]] + [
        F(max(0, round(float(v) * S)), S) for v in best_sol.x[E:]
    ]
    yi = [int(v * S) for v in y]
    vals = [F(sum(a * b for a, b in zip(rr, yi) if a and b), S) for rr in rows_lp]
    shift = max(F(0), max(g - x for g, x in zip(G, vals)))
    y[1] += shift  # shared mass intercept (sum u+v = 1)

    # Independent exact Fraction verification across all 16,128 columns
    t_ver = perf_counter()
    raw_exact, total_exact, min_slack, min_slack_info = verify_dual_exact(
        y, B, E, states, U0, cond_specs, alpha_exact, DELTA, ETA, extra_safe
    )
    t_ver_s = perf_counter() - t_ver

    # Also verify exact baseline from replay JSON
    base_entry = next(r for r in replay_j["table"] if r["delta"] == "3/20")
    base_raw = F(base_entry["raw"])
    base_total = F(base_entry["total"])
    assert base_total == BASELINE_TOTAL_EXACT

    diff_raw = raw_exact - base_raw
    diff_total = total_exact - base_total
    pct_total = float(diff_total / base_total) * 100.0
    extra_charge = extra_safe / (1 - DELTA)

    # Active dual multipliers breakdown
    active_eq = [{"index": i, "dual": str(y[i]), "dual_float": float(y[i])} for i in range(E) if y[i] != 0]
    active_uncond_ub = [
        {
            "index": i,
            "spec": list(U0[i - 1][0]),
            "sign": U0[i - 1][1],
            "rhs_exact": str(B[i]),
            "dual": str(y[i]),
            "dual_float": float(y[i]),
        }
        for i in range(E, 1 + len(U0))
        if y[i] > 0
    ]
    cond_offset = 1 + len(U0)
    active_cond_deg12 = [
        {
            "index": cond_offset + i,
            "spec": list(old_specs[i]),
            "rhs_exact": str(B[cond_offset + i]),
            "dual": str(y[cond_offset + i]),
            "dual_float": float(y[cond_offset + i]),
        }
        for i in range(len(old_specs))
        if y[cond_offset + i] > 0
    ]
    deg3_offset = cond_offset + len(old_specs)
    active_cond_deg3 = [
        {
            "index": deg3_offset + i,
            "spec": list(deg3_specs[i]),
            "rhs_exact": str(B[deg3_offset + i]),
            "dual": str(y[deg3_offset + i]),
            "dual_float": float(y[deg3_offset + i]),
        }
        for i in range(len(deg3_specs))
        if y[deg3_offset + i] > 0
    ]

    print(f"\n=== EXACT CERTIFICATION RESULTS (delta = 3/20) ===")
    print(f"  Verified columns     : {2*N} ({t_ver_s:.2f}s)")
    print(f"  Min dual slack       : {min_slack} (at {min_slack_info})")
    print(f"  Shift added to y[1]  : {shift} ({float(shift):.3e})")
    print(f"  Raw LP (float opt)   : {best_sol.fun:.16f}")
    print(f"  Raw LP (exact cert)  : {float(raw_exact):.16f}  ({raw_exact})")
    print(f"  Extra safe charge    : {float(extra_charge):.16f}  ({extra_charge})")
    print(f"  Total (exact cert)   : {float(total_exact):.16f}")
    print(f"  Baseline total       : {float(base_total):.16f}")
    print(f"  Exact improvement    : {float(diff_total):+.16f} ({pct_total:+.6f}%)")
    print(f"  Active uncond UB     : {len(active_uncond_ub)} / {len(j['ub_specs'])}")
    print(f"  Active cond deg-1/2  : {len(active_cond_deg12)} / {len(old_specs)}")
    print(f"  Active cond deg-3    : {len(active_cond_deg3)} / {len(deg3_specs)}")
    for item in sorted(active_cond_deg3, key=lambda x: -x["dual_float"]):
        print(f"    deg-3 {item['spec']}: dual={item['dual_float']:.8f}, rhs={float(F(item['rhs_exact'])):.8f}")
    print(f"  Total runtime        : {perf_counter()-t0:.2f}s")

    result = {
        "task": "Wave 23C-01 (Tighten Survivor-Complement LP q=5,7 with Degree-3 Conditional Moments on u)",
        "delta": str(DELTA),
        "eta": str(ETA),
        "D0": str(D0),
        "dual_scale": DUAL_SCALE,
        "n_states": N,
        "n_columns_certified": 2 * N,
        "n_eq": E,
        "n_uncond_ub": len(j["ub_specs"]),
        "n_cond_deg12": len(old_specs),
        "n_cond_deg3": len(deg3_specs),
        "n_total_dual_vars": V,
        "n_deg3_row_triples": sum(deg3_counts),
        "n_unique_H2_H3_subgroups": len(alpha_cache),
        "zero_hidden_independence": True,
        "sanity_deg12_exact_reproduction": True,
        "solver": {
            "method": "scipy.optimize.linprog highs-ds",
            "cutting_plane_iters": n_iter,
            "cutting_plane_active_cols": n_active,
            "cutting_plane_fallback_dense": used_fallback,
            "dense_success": bool(sol_dense.success),
            "float_raw_opt": float(best_sol.fun),
            "shift_added_to_y1": str(shift),
            "shift_float": float(shift),
            "rounding_gap": float(raw_exact) - float(best_sol.fun),
        },
        "certified": {
            "min_slack_exact": str(min_slack),
            "min_slack_state": list(min_slack_info[0]),
            "min_slack_copy": min_slack_info[1],
            "raw_lp_exact": str(raw_exact),
            "raw_lp_float": float(raw_exact),
            "extra_safe_m1_exact": str(extra_safe),
            "extra_safe_charge_exact": str(extra_charge),
            "extra_safe_charge_float": float(extra_charge),
            "total_exact": str(total_exact),
            "total_float": float(total_exact),
        },
        "comparison_vs_baseline": {
            "baseline_raw_exact": str(base_raw),
            "baseline_raw_float": float(base_raw),
            "baseline_total_exact": str(base_total),
            "baseline_total_float": float(base_total),
            "diff_raw_exact": str(diff_raw),
            "diff_raw_float": float(diff_raw),
            "diff_total_exact": str(diff_total),
            "diff_total_float": float(diff_total),
            "pct_change_total": pct_total,
        },
        "active_duals": {
            "eq": active_eq,
            "uncond_ub_count": len(active_uncond_ub),
            "uncond_ub": active_uncond_ub,
            "cond_deg12_count": len(active_cond_deg12),
            "cond_deg12": active_cond_deg12,
            "cond_deg3_count": len(active_cond_deg3),
            "cond_deg3": active_cond_deg3,
        },
        "deg3_conditional_moments": deg3_summary,
        "deg3_specs": [list(s) for s in deg3_specs],
        "deg3_B_exact": [str(v) for v in deg3_B],
        "cond_specs": [list(s) for s in cond_specs],
        "B_exact": [str(v) for v in B],
        "dual_exact": [str(v) for v in y],
        "runtime_seconds": perf_counter() - t0,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2))
    print(f"\nSaved results to {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
