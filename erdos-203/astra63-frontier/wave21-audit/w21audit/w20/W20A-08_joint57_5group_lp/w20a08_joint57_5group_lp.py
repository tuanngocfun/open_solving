#!/usr/bin/env python3
"""Wave 20A-08 (Goal 3): Stronger 5-Group Joint(q=5,7) Dual LP.

Breaks the W19A-05 5-group timeout (8,064 primal vars) using a dual-space
cutting-plane formulation (139 dual variables, seeded with dist0 support)
and tightens the LP with:
  1. Moving p7_d2 ((c,d)=(0,2), 3 primes) into the 5-group LP (out of p_tiny).
  2. Exact Hunter-MST tables for ALL 5 groups (h5, h7, hm, h5_2, h7_2).
  3. Full degree-2, degree-3, and degree-4 binomial-moment upper bounds across
     all 5 groups (all valid for EVERY per-prime (t_2, t_3) offset assignment).
  4. Exact transverse pair lower bounds (valid for EVERY (t_2, t_3)).
  5. Exact fractions.Fraction rational rounding & pointwise dual feasibility
     verification over ALL 8,064 states (ZERO floating-point trust).

Valid for ALL (t_2, t_3, t_5, t_7) and |S_B| >= 9028.
"""
import hashlib
import json
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

W15B03_DIR = "/working_dir/c_f1747e554a7d588a/wave16_workspace/w15_master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18A05_DIR = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations"
W19A05_JSON = Path("/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-05/w19a05_joint_q57_all_offsets_results.json")
RHO_PATH = Path("/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json")
W18_JSON = Path(W18A05_DIR) / "w18a05_joint_q57_results.json"
OUT_JSON = Path("/working_dir/c_c2b1887ccc94b3f0/w20a08_joint57_5group_results.json")

sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18A05_DIR)
import w15b03_affine_intersections as aff
import w18a05_joint_q57_block as w18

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


def f_round_dual(val, scale=DUAL_SCALE):
    return F(round(float(val) * scale), scale)


def exact_hunter_max_1p(primes, r, exp_val):
    """Exact max_{|S|=k} Hunter-MST bound over all subsets of pure-r primes with weight r^{-exp_val}."""
    m = len(primes)
    w = F(1, r ** exp_val)
    hk = [F(0)] * (m + 1)
    idx_g = 9 if r == 5 else 10
    for mask in range(1, 1 << m):
        k = mask.bit_count()
        items = [(w, primes[i][idx_g]) for i in range(m) if (mask >> i) & 1]
        v = w18.hunter_mst_exact(items, lambda a, b: w18.min_inter_1p_frac(a[1], b[1], r))
        if v > hk[k]:
            hk[k] = v
    return hk


def exact_hunter_max_mixed(primes):
    """Exact max_{|S|=k} Hunter-MST bound over all subsets of (c,d)=(1,1) mixed primes."""
    m = len(primes)
    w = F(1, 35)
    hm = [F(0)] * (m + 1)
    for mask in range(1, 1 << m):
        k = mask.bit_count()
        items = [(w, primes[i][9], primes[i][10]) for i in range(m) if (mask >> i) & 1]
        v = w18.hunter_mst_exact(
            items,
            lambda a, b: w18.min_inter_1p_frac(a[1], b[1], 5) * w18.min_inter_1p_frac(a[2], b[2], 7),
        )
        if v > hm[k]:
            hm[k] = v
    return hm


def count_hits_zero(primes):
    arr = [0] * N_TOT
    for g in primes:
        m2, u2, v2 = g[7]
        m3, u3, v3 = g[8]
        z2s = range(256) if m2 == 1 else [k * 16 + l for k in range(16) for l in range(16) if (u2 * k + v2 * l) % m2 == 0]
        z3s = range(81) if m3 == 1 else [k * 9 + l for k in range(9) for l in range(9) if (u3 * k + v3 * l) % m3 == 0]
        for z2 in z2s:
            base = z2 * 81
            for z3 in z3s:
                arr[base + z3] += 1
    return arr


def solve_dual_cutting_plane(A_dense, b_vec, obj_f, m_eq, m_ub, seed_active, max_iter=100, add_k=80):
    """Solve Dual LP: min b^T y s.t. A^T y >= obj_f, y_ub >= 0, y_eq free via cutting planes."""
    bounds = [(None, None)] * m_eq + [(0.0, None)] * m_ub
    active = set(seed_active)
    for it in range(max_iter):
        idx = sorted(active)
        A_sub = -A_dense[:, idx].T  # (|idx|, m_eq + m_ub)
        b_sub = -obj_f[idx]
        res = linprog(b_vec, A_ub=A_sub, b_ub=b_sub, bounds=bounds, method="highs-ds")
        need(res.success, f"Dual cutting-plane subproblem failed at iter {it}: {res.message}")
        y = res.x
        slacks = A_dense.T @ y - obj_f
        min_s = float(slacks.min())
        if min_s >= -1e-9:
            return y, float(res.fun), it + 1, len(active)
        viol = np.where(slacks < -1e-9)[0]
        worst = viol[np.argsort(slacks[viol])[:add_k]]
        for w in worst:
            active.add(int(w))
    raise RuntimeError(f"Dual cutting-plane did not converge in {max_iter} iterations")


def build_exact_rows(specs, states, ng):
    """Precompute exact integer nonzero entries (ci, signed_val) for every constraint row."""
    nz_by_row = []
    for spec in specs:
        rt, sign = spec if isinstance(spec[0], tuple) else (spec, 1)
        row_nz = []
        for ci, st in enumerate(states):
            v = 1
            for k in range(ng):
                rk = rt[k]
                if rk:
                    v *= math.comb(st[k], rk)
                    if v == 0:
                        break
            if v:
                row_nz.append((ci, sign * v))
        nz_by_row.append(row_nz)
    return nz_by_row


def main():
    t0 = perf_counter()
    rho_j = json.loads(RHO_PATH.read_text())
    rho_map = {(v["A"], v["B"]): F(v["rho_exact"]) for v in rho_j["buckets"].values()}
    w18_j = json.loads(W18_JSON.read_text())
    w19_j = json.loads(W19A05_JSON.read_text())

    # 1. Exact enumeration reproduction
    rows, good, tail, _ = w18.enumerate_q57(w18.N_CUT)
    need(len(rows) == 1089, f"expected 1089 candidate rows, got {len(rows)}")
    need(len(good) == 228, f"expected 228 genuine rows, got {len(good)}")
    need(tail == F(349734742031534, 10 ** 18), f"unexpected tail {tail}")
    head_ab = [g for g in good if g[3] <= 4 and g[4] <= 2]
    rest_ab = [g for g in good if g[3] > 4 or g[4] > 2]
    need(len(head_ab) == 95 and len(rest_ab) == 133, "unexpected head/rest split")

    # 2. Partition head_ab into 5 LP groups + p_tiny (68 rows)
    p5_top = [g for g in head_ab if g[5] == 1 and g[6] == 0]
    p7_top = [g for g in head_ab if g[5] == 0 and g[6] == 1]
    pm_top = [g for g in head_ab if g[5] == 1 and g[6] == 1]
    p5_c2 = [g for g in head_ab if g[5] == 2 and g[6] == 0]
    p7_d2 = [g for g in head_ab if g[5] == 0 and g[6] == 2]
    used5 = {g[0] for g in (p5_top + p7_top + pm_top + p5_c2 + p7_d2)}
    p_tiny = [g for g in head_ab if g[0] not in used5]
    need(len(p5_top) == 6 and len(p7_top) == 8 and len(pm_top) == 7, "unexpected top group sizes")
    need(len(p5_c2) == 3 and len(p7_d2) == 3 and len(p_tiny) == 68, "unexpected c2/d2/tiny sizes")

    # Exact M1_tiny_aff (68 rows) + M1_rest_aff (133 rows + tail)
    h2c, h3c, ac = {}, {}, {}
    m1_tiny_aff = F(0)
    for g in p_tiny:
        pi, ei, ii, ai, bi, ci, di, g2i, g3i, _, _ = g
        wi = F(1, (5 ** ci) * (7 ** di))
        den23 = (2 ** ai) * (3 ** bi)
        k2d = (g2i, (1, 0, 0)) if g2i <= (1, 0, 0) else ((1, 0, 0), g2i)
        k3d = (g3i, (1, 0, 0)) if g3i <= (1, 0, 0) else ((1, 0, 0), g3i)
        if k2d not in h2c:
            h2c[k2d] = aff.kernel_points(16, g2i, (1, 0, 0))
        if k3d not in h3c:
            h3c[k3d] = aff.kernel_points(9, g3i, (1, 0, 0))
        hk = (k2d, k3d)
        if hk not in ac:
            ac[hk] = aff.compute_exact_alpha_for_H(h2c[k2d], h3c[k3d])
        m1_tiny_aff += wi * min(ac[hk] * D0, rho_map[(ai, bi)]) / den23

    m1_rest_aff = F(w18_j["certified_all_offset_moments"]["m1_rest_aff_tot"])
    m1_extra_aff = m1_tiny_aff + m1_rest_aff

    # Exact Hunter-MST tables for ALL 5 groups
    h5 = exact_hunter_max_1p(p5_top, 5, 1)
    h7 = exact_hunter_max_1p(p7_top, 7, 1)
    hm = exact_hunter_max_mixed(pm_top)
    h5_2 = exact_hunter_max_1p(p5_c2, 5, 2)
    h7_2 = exact_hunter_max_1p(p7_d2, 7, 2)

    print(f"=== WAVE 20A-08: 5-GROUP JOINT(q=5,7) DUAL LP [{perf_counter()-t0:.2f}s] ===")
    print(f"  Groups: p5_top={len(p5_top)}, p7_top={len(p7_top)}, pm_top={len(pm_top)}, p5_c2={len(p5_c2)}, p7_d2={len(p7_d2)}, p_tiny={len(p_tiny)}")
    print(f"  m1_tiny_aff (68 rows)       = {float(m1_tiny_aff):.10f}")
    print(f"  m1_rest_aff (133 rows+tail) = {float(m1_rest_aff):.10f}")
    print(f"  TOTAL m1_extra_aff          = {float(m1_extra_aff):.10f}")
    print(f"  h5_2 (p5_c2 exact Hunter)   = {[str(x) for x in h5_2]}")
    print(f"  h7_2 (p7_d2 exact Hunter)   = {[str(x) for x in h7_2]}")

    grps = [p5_top, p7_top, pm_top, p5_c2, p7_d2]
    ng = len(grps)
    dims = [len(g) + 1 for g in grps]
    hit_vecs = [count_hits_zero(g) for g in grps]
    dist0 = Counter(zip(*hit_vecs))
    states = [
        (a, b, c, c2, d2)
        for a in range(dims[0])
        for b in range(dims[1])
        for c in range(dims[2])
        for c2 in range(dims[3])
        for d2 in range(dims[4])
    ]
    states_np = np.array(states, dtype=np.int32)
    nv = len(states)
    need(nv == 8064, f"expected 8064 states, got {nv}")
    st_to_idx = {st: i for i, st in enumerate(states)}

    # Build exact constraints (ALL valid for EVERY (t_2, t_3)!)
    eq_specs = [(0,) * ng]
    b_eq_exact = [F(1)]
    for gi, grp in enumerate(grps):
        v = [0] * ng
        v[gi] = 1
        eq_specs.append(tuple(v))
        b_eq_exact.append(sum((F(1, g[7][0] * g[8][0]) for g in grp), F(0)))

    ub_specs = []
    b_ub_exact = []
    seen_rt = set()

    def add_ub_exact(rt):
        if rt in seen_rt or any(rt[k] >= dims[k] for k in range(ng)):
            return
        seen_rt.add(rt)
        num = sum(math.prod(math.comb(st[k], rt[k]) for k in range(ng)) * cnt for st, cnt in dist0.items())
        ub_specs.append((rt, 1))
        b_ub_exact.append(F(num, N_TOT))

    # Full degree 2, degree 3, and degree 4 binomial-moment upper bounds across ALL 5 groups
    for i in range(ng):
        for j in range(i, ng):
            r = [0] * ng
            r[i] += 1
            r[j] += 1
            add_ub_exact(tuple(r))
    for i in range(ng):
        for j in range(i, ng):
            for l in range(j, ng):
                r = [0] * ng
                r[i] += 1
                r[j] += 1
                r[l] += 1
                add_ub_exact(tuple(r))
    for i in range(ng):
        for j in range(i, ng):
            for l in range(j, ng):
                for q in range(l, ng):
                    r = [0] * ng
                    r[i] += 1
                    r[j] += 1
                    r[l] += 1
                    r[q] += 1
                    add_ub_exact(tuple(r))

    # Exact transverse pair lower bounds
    for i in range(ng):
        for j in range(i, ng):
            tot = F(0)
            l1, l2 = grps[i], grps[j]
            for a in range(len(l1)):
                for b in range(a + 1 if i == j else 0, len(l2)):
                    tot += w18.min_inter_1p_frac(l1[a][7], l2[b][7], 2) * w18.min_inter_1p_frac(l1[a][8], l2[b][8], 3)
            if tot > 0:
                r = [0] * ng
                r[i] += 1
                r[j] += 1
                ub_specs.append((tuple(r), -1))
                b_ub_exact.append(-tot)

    m_eq = len(eq_specs)
    m_ub = len(ub_specs)
    all_specs = [(s, 1) for s in eq_specs] + list(ub_specs)
    A_dense = np.zeros((m_eq + m_ub, nv), dtype=np.float64)
    for ri, (rt, sign) in enumerate(all_specs):
        col = np.ones(nv, dtype=np.float64)
        for k in range(ng):
            rk = rt[k]
            if rk:
                vals = np.array([math.comb(x, rk) for x in range(dims[k])], dtype=np.float64)
                col *= vals[states_np[:, k]]
        A_dense[ri] = sign * col
    b_vec = np.array([float(x) for x in b_eq_exact] + [float(x) for x in b_ub_exact], dtype=np.float64)

    # Precompute exact integer nonzero row entries for ZERO-float dual verification
    eq_nz = build_exact_rows(eq_specs, states, ng)
    ub_nz = build_exact_rows(ub_specs, states, ng)

    # Seed active set with true dist0 support + low-degree states + uniform stride
    seed_active = {st_to_idx[st] for st in dist0.keys()}
    seed_active.update(np.where(states_np.sum(axis=1) <= 2)[0].tolist())
    seed_active.update(np.linspace(0, nv - 1, 50, dtype=int).tolist())

    # Precompute exact alpha(state) once
    alpha_exact = []
    for a, b, c1, c2, d2 in states:
        a5 = min(F(1), h5[a] + h5_2[c2])
        a7 = min(F(1), h7[b] + h7_2[d2])
        alpha_exact.append(min(F(1), 1 - (1 - a5) * (1 - a7) + hm[c1]))

    w19_by_d = {r["delta"]: F(r["cert_total_5g_lp_exact"]) for r in w19_j["certified_all_offset_5group_lp"]["table"]}
    w18_scarf_by_d = {r["delta"]: F(r["scarf_certified_all_offsets"]) for r in w18_j["certified_all_offset_scarf_table"]}

    deltas = [F(d, 100) for d in (15, 25, 30, 35, 40, 45, 50, 55, 60)]
    print(f"  LP dims={dims}, nv={nv}, eq={m_eq}, ub={m_ub}, total_dual_vars={m_eq+m_ub}, dist0_nnz={len(dist0)}")
    print(f"\n  {'delta':>5s} | {'D0*LP':>8s} | {'+D*ext':>8s} | {'W20_5g':>9s} | {'W19_4g':>9s} | {'diff':>9s} | {'%chg':>7s} | {'it':>2s} | {'time':>5s}")
    print("  " + "-" * 86)

    table = []
    for d in deltas:
        t_d = perf_counter()
        D = F(1, 1 - d)
        obj_exact = []
        obj_f = np.zeros(nv, dtype=np.float64)
        for ci, al in enumerate(alpha_exact):
            ch = (al - d) / (1 - d)
            if ch < 0:
                ch = F(0)
            obj_exact.append(ch)
            if ch > 0:
                obj_f[ci] = float(ch)

        y, dual_obj_f, iters, final_active = solve_dual_cutting_plane(A_dense, b_vec, obj_f, m_eq, m_ub, seed_active)

        # Round dual variables to exact Fraction at DUAL_SCALE
        mu = [f_round_dual(y[i]) for i in range(m_eq)]
        lam = [F(0) if y[m_eq + j] <= 0.0 else f_round_dual(y[m_eq + j]) for j in range(m_ub)]

        # EXACT integer-numerator dual feasibility verification over ALL 8,064 states
        lhs_num = [0] * nv
        for ri, row_nz in enumerate(ub_nz):
            l_int = lam[ri].numerator * (DUAL_SCALE // lam[ri].denominator)
            if l_int:
                for ci, sv in row_nz:
                    lhs_num[ci] += l_int * sv
        for ri, row_nz in enumerate(eq_nz):
            m_int = mu[ri].numerator * (DUAL_SCALE // mu[ri].denominator)
            if m_int:
                for ci, sv in row_nz:
                    lhs_num[ci] += m_int * sv

        min_slack = F(0)
        for ci in range(nv):
            slack = F(lhs_num[ci], DUAL_SCALE) - obj_exact[ci]
            if slack < min_slack:
                min_slack = slack

        shift = -min_slack if min_slack < 0 else F(0)
        mu[0] += shift

        # Exact certified dual upper bound on E_unif[obj]
        cert_lp_unif = sum((lam[j] * b_ub_exact[j] for j in range(m_ub)), F(0)) + sum(
            (mu[i] * b_eq_exact[i] for i in range(m_eq)), F(0)
        )
        need(float(cert_lp_unif) >= dual_obj_f - 1e-9, f"dual cert < dual_obj_f at delta={d}!")

        # Re-verify pointwise exact feasibility after mu[0] shift (spot-check ALL 8,064 states)
        shift_num = shift * DUAL_SCALE
        min_post = None
        for ci in range(nv):
            post_slack = F(lhs_num[ci], DUAL_SCALE) + shift - obj_exact[ci]
            if min_post is None or post_slack < min_post:
                min_post = post_slack
        need(min_post >= 0, f"Post-shift exact feasibility FAILED at delta={d}: min_post={min_post}")

        cert_lp_d0 = D0 * cert_lp_unif
        cert_extra = D * m1_extra_aff
        cert_total = min(F(1), cert_lp_d0 + cert_extra)
        w19_val = w19_by_d[str(d)]
        w18_val = w18_scarf_by_d[str(d)]
        diff_w19 = float(cert_total - w19_val)
        pct_w19 = (float(cert_total) / float(w19_val) - 1.0) * 100.0
        dt = perf_counter() - t_d

        table.append({
            "delta": str(d),
            "delta_f": float(d),
            "D": str(D),
            "D_f": float(D),
            "dual_cp_float_unif": dual_obj_f,
            "dual_cp_iterations": iters,
            "dual_cp_final_active": final_active,
            "dual_shift_exact": str(shift),
            "dual_shift_f": float(shift),
            "min_post_shift_slack_exact": str(min_post),
            "cert_lp_unif_exact": str(cert_lp_unif),
            "cert_lp_unif_f": float(cert_lp_unif),
            "cert_D0_lp_exact": str(cert_lp_d0),
            "cert_D0_lp_f": float(cert_lp_d0),
            "cert_D_extra_aff_exact": str(cert_extra),
            "cert_D_extra_aff_f": float(cert_extra),
            "cert_total_5g_lp_exact": str(cert_total),
            "cert_total_5g_lp_f": float(cert_total),
            "w19_4g_lp_exact": str(w19_val),
            "w19_4g_lp_f": float(w19_val),
            "w18_scarf_exact": str(w18_val),
            "w18_scarf_f": float(w18_val),
            "diff_vs_w19_4g_f": diff_w19,
            "improvement_vs_w19_4g_pct": pct_w19,
            "improvement_vs_w18_scarf_pct": (float(cert_total) / float(w18_val) - 1.0) * 100.0,
            "solve_and_verify_seconds": round(dt, 3),
        })
        print(
            f"  {float(d):5.2f} | {float(cert_lp_d0):8.6f} | {float(cert_extra):8.6f} | "
            f"{float(cert_total):9.6f} | {float(w19_val):9.6f} | {diff_w19:+9.6f} | {pct_w19:+6.2f}% | {iters:2d} | {dt:4.2f}s"
        )

    elapsed = perf_counter() - t0
    r050 = next(r for r in table if r["delta"] == "1/2")
    r060 = next(r for r in table if r["delta"] == "3/5")

    out = {
        "task": "Wave 20A-08 (Goal 3): Stronger 5-Group Joint(q=5,7) Dual LP",
        "method": "Dual-space cutting-plane LP (highs-ds) + exact Fraction rational rounding & pointwise 8,064-state dual feasibility verification",
        "validity": "ALL (t_2, t_3, t_5, t_7) offsets and |S_B| >= 9028",
        "cutoff_e": w18.N_CUT,
        "D0": str(D0),
        "MIN_SB": MIN_SB,
        "dual_scale": str(DUAL_SCALE),
        "groups": {
            "p5_top_c1": len(p5_top),
            "p7_top_d1": len(p7_top),
            "pm_top_11": len(pm_top),
            "p5_c2": len(p5_c2),
            "p7_d2": len(p7_d2),
            "p_tiny": len(p_tiny),
        },
        "lp_dimensions": {
            "dims": dims,
            "num_primal_vars": nv,
            "num_eq": m_eq,
            "num_ub": m_ub,
            "total_dual_vars": m_eq + m_ub,
            "dist0_nonzeros": len(dist0),
            "constraints": "All degree-2, degree-3, and degree-4 binomial-moment upper bounds across all 5 groups + exact transverse pair lower bounds",
        },
        "exact_hunter_tables": {
            "h5_c1": [str(x) for x in h5],
            "h7_d1": [str(x) for x in h7],
            "hm_11": [str(x) for x in hm],
            "h5_c2": [str(x) for x in h5_2],
            "h7_d2": [str(x) for x in h7_2],
        },
        "extra_moments": {
            "m1_tiny_aff": str(m1_tiny_aff),
            "m1_tiny_aff_f": float(m1_tiny_aff),
            "m1_rest_aff_tot": str(m1_rest_aff),
            "m1_rest_aff_tot_f": float(m1_rest_aff),
            "m1_extra_aff_tot": str(m1_extra_aff),
            "m1_extra_aff_tot_f": float(m1_extra_aff),
        },
        "summary_targets": {
            "delta_050": {
                "w20_5g_exact": r050["cert_total_5g_lp_exact"],
                "w20_5g_f": r050["cert_total_5g_lp_f"],
                "w19_4g_exact": r050["w19_4g_lp_exact"],
                "w19_4g_f": r050["w19_4g_lp_f"],
                "diff_f": r050["diff_vs_w19_4g_f"],
                "improvement_pct": r050["improvement_vs_w19_4g_pct"],
                "beats_w19": r050["cert_total_5g_lp_f"] < r050["w19_4g_lp_f"],
            },
            "delta_060": {
                "w20_5g_exact": r060["cert_total_5g_lp_exact"],
                "w20_5g_f": r060["cert_total_5g_lp_f"],
                "w19_4g_exact": r060["w19_4g_lp_exact"],
                "w19_4g_f": r060["w19_4g_lp_f"],
                "diff_f": r060["diff_vs_w19_4g_f"],
                "improvement_pct": r060["improvement_vs_w19_4g_pct"],
                "beats_w19": r060["cert_total_5g_lp_f"] < r060["w19_4g_lp_f"],
            },
        },
        "table": table,
        "runtime_seconds": round(elapsed, 2),
    }

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s total.")
    print(f"SHA-256 script: {sha256_file(__file__)}")
    print(f"SHA-256 json  : {sha256_file(OUT_JSON)}")


if __name__ == "__main__":
    main()
