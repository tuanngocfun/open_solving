#!/usr/bin/env python3
"""Wave 23C-02: Survivor-Complement LP rho_map Re-Check + Degree-3 Sweep Across delta.

1. Independently verifies the exact extra_safe saving from applying
   min(D0 * alpha_B0b(H), rho(min(a,4), min(b,2))) on the 201 remaining true rows
   (68 p_tiny + 133 rest_ab), under W18A-08's 248,832-orbit conditioned law
   (no independence assumption).
2. Computes exact degree-3 conditional moments on u (35 specs across the 5 groups),
   runs consistency checks against degree-1/2 conditional_moments.json and
   unconditional degree-3 upper bounds.
3. Solves + Fraction-certifies the tightened survivor-complement LP (deg 1+2+3
   conditional moments on u) at delta in {3/20, 1/4, 3/10, 1/2, 3/5}, keeping
   rho_map OFF and ON strictly separate.
"""
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import linprog

W15B03_DIR = "/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18A05_DIR = "/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/w18/Erdos203_Wave18_Council_Results/02_division2_explorations"
LP_DIR = Path("/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w21audit/work/lp")
RHO_PATH = Path("/working_dir/c_f1747e554a7d588a/ext_audit_pkg/w17audit/deliver/rho_table.json")
OUT_JSON = Path("/working_dir/c_338e54e117687cfe/w23c02_lp_rhomap_and_deg3_results.json")

sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18A05_DIR)
import w15b03_affine_intersections as aff
import w18a05_joint_q57_block as w18

ETA = F(2257, 5184)
D0 = F(5184, 2257)
N_TOT = 20736
MIN_SB = 9028
DUAL_SCALE = 10 ** 12


def need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def kernel_points_multi(mod_base, grads):
    """Exact homogeneous kernel points in (Z/mod_base Z)^2 satisfying ALL linear constraints in grads."""
    active = [(m, u, v) for (m, u, v) in grads if m != 1]
    if not active:
        return tuple((k, l) for k in range(mod_base) for l in range(mod_base))
    pts = []
    for k in range(mod_base):
        for l in range(mod_base):
            ok = True
            for m, u, v in active:
                if (u * k + v * l) % m != 0:
                    ok = False
                    break
            if ok:
                pts.append((k, l))
    return tuple(pts)


def solve_dual_cutting_plane(A, Gf, b_vec, E, V, states, seed_active, max_iter=120, add_k=100):
    bounds = [(None, None)] * E + [(0, None)] * (V - E)
    active = set(seed_active)
    N2 = len(Gf)
    for k in range(max_iter):
        ids = sorted(active)
        sol = linprog(b_vec, A_ub=-A[ids], b_ub=-Gf[ids], bounds=bounds, method="highs-ds")
        if not sol.success:
            sol = linprog(b_vec, A_ub=-A, b_ub=-Gf, bounds=bounds, method="highs-ds")
            if not sol.success:
                raise RuntimeError(sol.message)
            return sol.x, float(sol.fun), k + 1, N2
        slacks = A @ sol.x - Gf
        if slacks.min() >= -1e-9:
            return sol.x, float(sol.fun), k + 1, len(active)
        bad = np.where(slacks < -1e-9)[0]
        active.update(map(int, bad[np.argsort(slacks[bad])[:add_k]]))
    raise RuntimeError(f"Cutting-plane did not converge in {max_iter} iterations")


def main():
    t0 = perf_counter()

    # Load reference artifacts
    constraints_j = json.loads((LP_DIR / "constraints.json").read_text())
    cm_ref_j = json.loads((LP_DIR / "conditional_moments.json").read_text())
    extra_ref_j = json.loads((LP_DIR / "extra_safe.json").read_text())
    surv_ref_j = json.loads((LP_DIR / "survivor_lp_replay.json").read_text())
    replay_w20_j = json.loads((LP_DIR / "replay.json").read_text())
    rho_j = json.loads(RHO_PATH.read_text())
    rho_map = {(v["A"], v["B"]): F(v["rho_exact"]) for v in rho_j["buckets"].values()}

    # 1. Reproduce genuine row enumeration and partition
    rows, good, tail, _ = w18.enumerate_q57(w18.N_CUT)
    need(len(rows) == 1089 and len(good) == 228, "unexpected row enumeration counts")
    need(tail == F(349734742031534, 10 ** 18), f"unexpected tail: {tail}")

    head_ab = [g for g in good if g[3] <= 4 and g[4] <= 2]
    rest_ab = [g for g in good if g[3] > 4 or g[4] > 2]
    need(len(head_ab) == 95 and len(rest_ab) == 133, "unexpected head/rest split")

    p5_top = [g for g in head_ab if g[5] == 1 and g[6] == 0]
    p7_top = [g for g in head_ab if g[5] == 0 and g[6] == 1]
    pm_top = [g for g in head_ab if g[5] == 1 and g[6] == 1]
    p5_c2 = [g for g in head_ab if g[5] == 2 and g[6] == 0]
    p7_d2 = [g for g in head_ab if g[5] == 0 and g[6] == 2]
    used5 = {g[0] for g in (p5_top + p7_top + pm_top + p5_c2 + p7_d2)}
    p_tiny = [g for g in head_ab if g[0] not in used5]
    need(len(p5_top) == 6 and len(p7_top) == 8 and len(pm_top) == 7, "bad top sizes")
    need(len(p5_c2) == 3 and len(p7_d2) == 3 and len(p_tiny) == 68, "bad c2/d2/tiny sizes")
    grps = [p5_top, p7_top, pm_top, p5_c2, p7_d2]
    ng = len(grps)

    # Caches for kernel points and exact alpha_B0b(H2, H3)
    h2_cache = {}
    h3_cache = {}
    alpha_cache = {}

    def get_alpha_H(g2_list, g3_list):
        k2 = tuple(sorted(set(g for g in g2_list if g[0] != 1)))
        k3 = tuple(sorted(set(g for g in g3_list if g[0] != 1)))
        if k2 not in h2_cache:
            h2_cache[k2] = kernel_points_multi(16, k2)
        if k3 not in h3_cache:
            h3_cache[k3] = kernel_points_multi(9, k3)
        pts2, pts3 = h2_cache[k2], h3_cache[k3]
        hk = (pts2, pts3)
        if hk not in alpha_cache:
            alpha_cache[hk] = aff.compute_exact_alpha_for_H(pts2, pts3)
        return alpha_cache[hk], len(pts2) * len(pts3)

    # =========================================================================
    # PART 1: Verify exact extra_safe saving from rho_map on 201 remaining rows
    # =========================================================================
    p_tiny_off = F(0)
    p_tiny_on = F(0)
    rest_off = F(0)
    rest_on = F(0)
    improved_tiny = 0
    improved_rest = 0
    improved_rows_detail = []

    for label, group_rows in (("p_tiny", p_tiny), ("rest_ab", rest_ab)):
        for g in group_rows:
            p_val, e_val, i_val, a_val, b_val, c_val, d_val, g2, g3, _, _ = g
            al, h_sz = get_alpha_H([g2], [g3])
            A_b, B_b = min(a_val, 4), min(b_val, 2)
            dec_cap = D0 * al
            rho_cap = rho_map[(A_b, B_b)]
            min_cap = min(dec_cap, rho_cap)
            # Sanity: verify e_val = 2^a * 3^b * 5^c * 7^d
            need(e_val == (2 ** a_val) * (3 ** b_val) * (5 ** c_val) * (7 ** d_val), f"bad e for p={p_val}")
            # Sanity: verify base kernel size matches 20736 / (2^A_b * 3^B_b)
            need(h_sz == N_TOT // ((2 ** A_b) * (3 ** B_b)), f"bad h_sz for p={p_val}")
            term_off = dec_cap / F(e_val)
            term_on = min_cap / F(e_val)
            if label == "p_tiny":
                p_tiny_off += term_off
                p_tiny_on += term_on
                if term_on < term_off:
                    improved_tiny += 1
            else:
                rest_off += term_off
                rest_on += term_on
                if term_on < term_off:
                    improved_rest += 1
            if term_on < term_off and len(improved_rows_detail) < 10:
                improved_rows_detail.append({
                    "group": label,
                    "p": p_val,
                    "e": e_val,
                    "a": a_val, "b": b_val, "c": c_val, "d": d_val,
                    "bucket": f"({A_b},{B_b})",
                    "D0_alpha_exact": str(dec_cap),
                    "rho_exact": str(rho_cap),
                    "saving_m1_exact": str(term_off - term_on),
                    "saving_m1_float": float(term_off - term_on),
                })

    tail_d0 = tail * D0
    extra_off_total = tail_d0 + p_tiny_off + rest_off
    extra_on_total = tail_d0 + p_tiny_on + rest_on
    extra_saving_m1 = extra_off_total - extra_on_total
    need(extra_off_total == F(extra_ref_j["safe_aff"]), f"extra_safe mismatch: {extra_off_total} vs {extra_ref_j['safe_aff']}")

    D_015 = F(1, 1 - F(3, 20))
    saving_015_charge = extra_saving_m1 * D_015
    saving_015_tiny = (p_tiny_off - p_tiny_on) * D_015
    saving_015_rest = (rest_off - rest_on) * D_015

    # Bucket-level summary of min(D0*alpha(H), rho(A,B))
    bucket_comparison = []
    for (A_b, B_b), rho_v in sorted(rho_map.items()):
        rows_in_b = [g for g in (p_tiny + rest_ab) if min(g[3], 4) == A_b and min(g[4], 2) == B_b]
        n_rows = len(rows_in_b)
        n_tight = 0
        sav_m1 = F(0)
        for g in rows_in_b:
            al, _ = get_alpha_H([g[7]], [g[8]])
            dc = D0 * al
            if rho_v < dc:
                n_tight += 1
                sav_m1 += (dc - rho_v) / F(g[1])
        bucket_comparison.append({
            "bucket": f"({A_b},{B_b})",
            "rho_exact": str(rho_v),
            "rho_float": float(rho_v),
            "rows_count": n_rows,
            "rows_tightened": n_tight,
            "saving_m1_exact": str(sav_m1),
            "saving_m1_float": float(sav_m1),
            "saving_charge_d015_float": float(sav_m1 * D_015),
        })

    print("=== PART 1: extra_safe rho_map Re-Check (201 remaining rows) ===")
    print(f"  extra_safe OFF matches extra_safe.json EXACT: {extra_off_total} ({float(extra_off_total):.12f})")
    print(f"  extra_safe ON  (rho_map cap)                : {float(extra_on_total):.12f}")
    print(f"  m1 saving      : {float(extra_saving_m1):.12f} (p_tiny={float(p_tiny_off-p_tiny_on):.12f}, rest_ab={float(rest_off-rest_on):.12f})")
    print(f"  d=3/20 charge saving: {float(saving_015_charge):.12f} (p_tiny={float(saving_015_tiny):.12f}, rest_ab={float(saving_015_rest):.12f})")
    print(f"  rows tightened : p_tiny={improved_tiny}/68, rest_ab={improved_rest}/133")

    # =========================================================================
    # PART 2: Exact Conditional Moments (deg 1, 2 verified + deg 3 computed)
    # =========================================================================
    t_cm = perf_counter()
    # Degree 1 & 2 recomputation check
    deg12_specs = []
    deg12_B = []
    for i, grp in enumerate(grps):
        tot = F(0)
        for g in grp:
            al, h_sz = get_alpha_H([g[7]], [g[8]])
            tot += al * D0 * F(h_sz, N_TOT)
        v = [0] * ng
        v[i] = 1
        deg12_specs.append(tuple(v))
        deg12_B.append(tot)
        for j in range(i, ng):
            pairs = itertools.combinations(grp, 2) if i == j else ((g, h) for g in grp for h in grps[j])
            tot = F(0)
            for g, h in pairs:
                al, h_sz = get_alpha_H([g[7], h[7]], [g[8], h[8]])
                tot += al * D0 * F(h_sz, N_TOT)
            v = [0] * ng
            v[i] += 1
            v[j] += 1
            deg12_specs.append(tuple(v))
            deg12_B.append(tot)

    need(deg12_specs == [tuple(s) for s in cm_ref_j["specs"]], "deg12 spec mismatch")
    need(deg12_B == [F(x) for x in cm_ref_j["B"]], "deg12 RHS mismatch")
    print(f"\n=== PART 2: Conditional Moments (deg 1+2 verified EXACT against conditional_moments.json) ===")

    # Compute exact degree-3 conditional moments (35 specs)
    deg3_specs = []
    deg3_B = []
    deg3_uncond_ub_map = {}
    for spec_raw, rhs_str in zip(constraints_j["ub_specs"], constraints_j["b_ub_exact"]):
        rt, sign = spec_raw
        if sign == 1 and sum(rt) == 3:
            deg3_uncond_ub_map[tuple(rt)] = F(rhs_str)

    deg3_details = []
    n_triples_total = 0
    for i in range(ng):
        for j in range(i, ng):
            for k in range(j, ng):
                if i == j == k:
                    triples = itertools.combinations(grps[i], 3)
                elif i == j:
                    triples = ((g, h, f) for (g, h) in itertools.combinations(grps[i], 2) for f in grps[k])
                elif j == k:
                    triples = ((g, h, f) for g in grps[i] for (h, f) in itertools.combinations(grps[j], 2))
                else:
                    triples = ((g, h, f) for g in grps[i] for h in grps[j] for f in grps[k])
                tot = F(0)
                tot_uncond = F(0)
                cnt = 0
                for g, h, f in triples:
                    al, h_sz = get_alpha_H([g[7], h[7], f[7]], [g[8], h[8], f[8]])
                    tot += al * D0 * F(h_sz, N_TOT)
                    tot_uncond += F(h_sz, N_TOT)
                    cnt += 1
                v = [0] * ng
                v[i] += 1
                v[j] += 1
                v[k] += 1
                spec_t = tuple(v)
                n_triples_total += cnt
                # Consistency checks:
                # 1. eta * B_cond(spec) <= B_uncond_ub(spec)
                # 2. B_cond(spec) <= D0 * B_uncond_ub(spec)
                # 3. tot_uncond == deg3_uncond_ub_map[spec_t] (since zero-offset kernel count matches sum |H|/N_TOT)
                u_ub = deg3_uncond_ub_map[spec_t]
                need(tot_uncond == u_ub, f"uncond deg-3 mismatch for {spec_t}: {tot_uncond} vs {u_ub}")
                need(ETA * tot <= u_ub, f"eta * cond > uncond for {spec_t}: {ETA * tot} vs {u_ub}")
                need(tot <= D0 * u_ub, f"cond > D0 * uncond for {spec_t}")
                deg3_specs.append(spec_t)
                deg3_B.append(tot)
                deg3_details.append({
                    "spec": list(spec_t),
                    "triple_count": cnt,
                    "cond_B_exact": str(tot),
                    "cond_B_float": float(tot),
                    "eta_times_cond_B_exact": str(ETA * tot),
                    "uncond_ub_exact": str(u_ub),
                    "ratio_eta_cond_to_uncond": float((ETA * tot) / u_ub) if u_ub > 0 else None,
                })

    need(len(deg3_specs) == 35, f"expected 35 deg-3 specs, got {len(deg3_specs)}")
    print(f"  Computed {len(deg3_specs)} deg-3 specs ({n_triples_total} triples) in {perf_counter()-t_cm:.2f}s")
    print(f"  Distinct cached: H2={len(h2_cache)}, H3={len(h3_cache)}, alpha(H)={len(alpha_cache)}")
    print(f"  All 35 specs PASS consistency checks: tot_uncond == b_ub_exact AND eta*B_cond <= b_ub_exact")

    # =========================================================================
    # PART 3: Solve + Fraction-Certify Tightened LP (deg 1+2+3 on u)
    # =========================================================================
    states = list(itertools.product(range(7), range(9), range(8), range(4), range(4)))
    need(constraints_j["states"] == [list(t) for t in states], "state grid mismatch")
    N = len(states)
    U0 = [(x, 1) for x in constraints_j["eq_specs"]] + constraints_j["ub_specs"]
    C_specs = [(s, 1) for s in (deg12_specs + deg3_specs)]
    C_B = deg12_B + deg3_B

    B0 = list(map(F, constraints_j["b_eq_exact"] + constraints_j["b_ub_exact"]))
    B = [ETA] + B0 + [ETA * x for x in C_B]
    E = 1 + len(constraints_j["eq_specs"])
    V = len(B)

    print(f"\n=== PART 3: Tightened LP Sweep (deg 1+2+3 on u) ===")
    print(f"  N={N} states ({2*N} columns), E={E} eq, U0_ub={len(constraints_j['ub_specs'])}, C_deg12=20, C_deg3=35, total V={V}")

    base = [[s * math.prod(math.comb(x, k) for x, k in zip(st, spec)) for spec, s in U0] for st in states]
    cond = [[math.prod(math.comb(x, k) for x, k in zip(st, spec)) for spec, s in C_specs] for st in states]
    live = [[1] + a + c for a, c in zip(base, cond)]
    dead = [[0] + a + [0] * len(C_specs) for a in base]
    rows_lp = live + dead
    A = np.asarray(rows_lp, dtype=np.float64)
    b_vec = np.array([float(x) for x in B], dtype=np.float64)

    seed_active = set(np.linspace(0, 2 * N - 1, 300, dtype=int))
    seed_active |= {i for i in range(2 * N) if sum(states[i % N]) <= 2}

    ref_by_d = {r["delta"]: r for r in surv_ref_j["table"]}
    w20_by_d = {r["delta"]: r for r in replay_w20_j["table"]}
    target_deltas = [F(x) for x in ("3/20", "1/4", "3/10", "1/2", "3/5")]

    print(f"\n  {'delta':>5s} | {'raw_deg3':>10s} | {'raw_deg12':>10s} | {'d_raw':>10s} | {'tot_OFF':>10s} | {'tot_ON':>10s} | {'old_OFF':>10s} | {'vs_old_OFF':>10s} | {'it':>2s} | {'t':>5s}")
    print("  " + "-" * 108)

    sweep_table = []
    for d in target_deltas:
        t_d = perf_counter()
        D = F(1, 1 - d)
        G = [max(F(0), (F(a) - d) / (1 - d)) / ETA for a in constraints_j["alpha_exact"]] + [F(0)] * N
        Gf = np.array([float(x) for x in G], dtype=np.float64)

        x_sol, dual_obj_f, iters, n_active = solve_dual_cutting_plane(A, Gf, b_vec, E, V, states, seed_active)

        # Quantize dual vector to exact Fraction at DUAL_SCALE
        y = [F(round(float(v) * DUAL_SCALE), DUAL_SCALE) for v in x_sol[:E]] + [
            F(max(0, round(float(v) * DUAL_SCALE)), DUAL_SCALE) for v in x_sol[E:]
        ]
        yi = [int(v * DUAL_SCALE) for v in y]
        vals = [F(sum(a * b for a, b in zip(rr, yi) if a and b), DUAL_SCALE) for rr in rows_lp]
        shift = max(F(0), max(g - v for g, v in zip(G, vals)))
        y[1] += shift  # shared mass equality multiplier applies to both live and dead columns

        # Independent exact Fraction verification over ALL 16,128 columns
        min_slack = None
        for i, st in enumerate(states):
            def m_fn(exps):
                return math.prod(math.comb(xx, kk) for xx, kk in zip(st, exps))
            both = sum((v * sign * m_fn(spec) for v, (spec, sign) in zip(y[1:], U0) if v), F(0))
            live_v = y[0] + both + sum((v * m_fn(spec) for v, (spec, sign) in zip(y[1 + len(U0):], C_specs) if v), F(0))
            live_v -= max(F(0), (F(constraints_j["alpha_exact"][i]) - d) / (1 - d)) / ETA
            sl = min(both, live_v)
            min_slack = sl if min_slack is None else min(min_slack, sl)
        need(min_slack >= 0, f"Exact Fraction dual check FAILED at delta={d}: min_slack={min_slack}")
        need(all(v >= 0 for v in y[E:]), f"Negative inequality multiplier at delta={d}")

        raw_val = sum((f * g for f, g in zip(y, B)), F(0))
        extra_off_charge = extra_off_total * D
        extra_on_charge = extra_on_total * D
        total_off = min(F(1), raw_val + extra_off_charge)
        total_on = min(F(1), raw_val + extra_on_charge)

        old_r = ref_by_d[str(d)]
        old_raw = F(old_r["raw"])
        old_tot_off = F(old_r["total"])
        w20_tot = F(w20_by_d[str(d)]["cert_total_5g_lp_exact"])

        # Count active deg-3 dual multipliers
        deg3_start = 1 + len(U0) + len(deg12_specs)
        deg3_active = [
            {"spec": list(deg3_specs[idx]), "dual_float": float(y[deg3_start + idx]), "dual_exact": str(y[deg3_start + idx])}
            for idx in range(len(deg3_specs))
            if y[deg3_start + idx] > 0
        ]
        deg12_active_count = sum(1 for idx in range(len(deg12_specs)) if y[1 + len(U0) + idx] > 0)
        uncond_active_count = sum(1 for idx in range(len(constraints_j["ub_specs"])) if y[E + idx] > 0)

        dt = perf_counter() - t_d
        print(
            f"  {str(d):>5s} | {float(raw_val):10.7f} | {float(old_raw):10.7f} | {float(raw_val-old_raw):+10.7f} | "
            f"{float(total_off):10.7f} | {float(total_on):10.7f} | {float(old_tot_off):10.7f} | "
            f"{float(total_off-old_tot_off):+10.7f} | {iters:2d} | {dt:4.2f}s"
        )

        sweep_table.append({
            "delta": str(d),
            "delta_float": float(d),
            "D_exact": str(D),
            "D_float": float(D),
            "dual_cp_float_opt": dual_obj_f,
            "dual_cp_iterations": iters,
            "dual_cp_final_active": n_active,
            "rounding_gap_float": float(raw_val) - dual_obj_f,
            "dual_shift_exact": str(shift),
            "verified_columns": 2 * N,
            "min_slack_exact": str(min_slack),
            "raw_lp_deg3_exact": str(raw_val),
            "raw_lp_deg3_float": float(raw_val),
            "raw_lp_deg12_ref_exact": str(old_raw),
            "raw_lp_deg12_ref_float": float(old_raw),
            "raw_lp_deg3_minus_deg12_exact": str(raw_val - old_raw),
            "raw_lp_deg3_minus_deg12_float": float(raw_val - old_raw),
            "rhomap_OFF": {
                "extra_m1_exact": str(extra_off_total),
                "extra_charge_exact": str(extra_off_charge),
                "extra_charge_float": float(extra_off_charge),
                "total_exact": str(total_off),
                "total_float": float(total_off),
                "delta_vs_deg12_OFF_float": float(total_off - old_tot_off),
                "delta_vs_w20_float": float(total_off - w20_tot),
            },
            "rhomap_ON": {
                "extra_m1_exact": str(extra_on_total),
                "extra_charge_exact": str(extra_on_charge),
                "extra_charge_float": float(extra_on_charge),
                "total_exact": str(total_on),
                "total_float": float(total_on),
                "rho_map_saving_charge_exact": str(extra_off_charge - extra_on_charge),
                "rho_map_saving_charge_float": float(extra_off_charge - extra_on_charge),
                "delta_vs_deg12_OFF_float": float(total_on - old_tot_off),
                "delta_vs_w20_float": float(total_on - w20_tot),
            },
            "w20_5g_lp_ref_float": float(w20_tot),
            "active_dual_counts": {
                "uncond_ub_active": uncond_active_count,
                "cond_deg12_active": deg12_active_count,
                "cond_deg3_active": len(deg3_active),
            },
            "active_deg3_multipliers": deg3_active,
            "dual_exact": [str(v) for v in y],
            "solve_and_verify_seconds": round(dt, 3),
        })

    out = {
        "task": "Wave 23C-02: Survivor-Complement LP rho_map Re-Check + Degree-3 Sweep Across delta",
        "eta": str(ETA),
        "D0": str(D0),
        "MIN_SB": MIN_SB,
        "N_TOT": N_TOT,
        "dual_scale": str(DUAL_SCALE),
        "part1_rhomap_extra_safe_audit": {
            "soundness_proof_summary": (
                "Under W18A-08's unconditional 248,832-orbit B0b conditioned law (NO independence assumption), "
                "for any genuine row g with (a,b,c,d), base affine line L of type (A,B)=(min(a,4),min(b,2)), "
                "and any orbit t_B with |S(t_B)| >= 9028: "
                "mu(g | S(t_B)) = R(t_B, L) / e, where R(t_B, L) = (|S(t_B) intersect L| / |L|) / (|S(t_B)| / 20736). "
                "Both R(t_B, L) <= D0 * alpha_B0b(H) (decoupled bound, drops non-surjective anchors) and "
                "R(t_B, L) <= rho(A,B) (exact coupled max over all 248,832 orbits and all index-(2^A,3^B) affine lines, W18A-08) "
                "hold pointwise for the same (t_B, L), hence R(t_B, L) <= min(D0 * alpha_B0b(H), rho(A,B)) without independence."
            ),
            "tail_m1_exact": str(tail_d0),
            "tail_m1_float": float(tail_d0),
            "p_tiny_68_OFF_m1_exact": str(p_tiny_off),
            "p_tiny_68_ON_m1_exact": str(p_tiny_on),
            "rest_ab_133_OFF_m1_exact": str(rest_off),
            "rest_ab_133_ON_m1_exact": str(rest_on),
            "extra_safe_OFF_m1_exact": str(extra_off_total),
            "extra_safe_OFF_m1_float": float(extra_off_total),
            "matches_extra_safe_json": True,
            "extra_safe_ON_m1_exact": str(extra_on_total),
            "extra_safe_ON_m1_float": float(extra_on_total),
            "saving_m1_exact": str(extra_saving_m1),
            "saving_m1_float": float(extra_saving_m1),
            "saving_charge_d015_exact": str(saving_015_charge),
            "saving_charge_d015_float": float(saving_015_charge),
            "saving_charge_d015_p_tiny_float": float(saving_015_tiny),
            "saving_charge_d015_rest_ab_float": float(saving_015_rest),
            "rows_tightened_p_tiny": improved_tiny,
            "rows_tightened_rest_ab": improved_rest,
            "bucket_comparison": bucket_comparison,
            "sample_tightened_rows": improved_rows_detail,
        },
        "part2_conditional_moments_deg3": {
            "deg12_exact_match_conditional_moments_json": True,
            "deg3_spec_count": len(deg3_specs),
            "deg3_total_triples": n_triples_total,
            "cached_H2_count": len(h2_cache),
            "cached_H3_count": len(h3_cache),
            "cached_alpha_H_count": len(alpha_cache),
            "consistency_checks_all_passed": True,
            "deg3_specs": [list(s) for s in deg3_specs],
            "deg3_B_exact": [str(v) for v in deg3_B],
            "deg3_details": deg3_details,
        },
        "part3_tightened_lp_sweep": {
            "lp_dimensions": {
                "n_states": N,
                "n_columns": 2 * N,
                "n_eq": E,
                "n_uncond_ub": len(constraints_j["ub_specs"]),
                "n_cond_deg12": len(deg12_specs),
                "n_cond_deg3": len(deg3_specs),
                "total_dual_vars": V,
            },
            "table": sweep_table,
        },
        "runtime_seconds": round(perf_counter() - t0, 2),
    }

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {perf_counter()-t0:.2f}s")
    print(f"SHA-256 script: {sha256_file(__file__)}")
    print(f"SHA-256 json  : {sha256_file(OUT_JSON)}")


if __name__ == "__main__":
    main()
