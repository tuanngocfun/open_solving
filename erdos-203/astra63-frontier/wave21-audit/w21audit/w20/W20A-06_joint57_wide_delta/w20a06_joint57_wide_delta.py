#!/usr/bin/env python3
"""Wave 20A-06 (Goal 3): Joint(q=5,7) Wide-Delta Exact Dual-LP Sweep.

Systematically sweeps delta in [0.10, 0.75] using the exact Wave 19A-05
4-group (p5_top_c1, p7_top_d1, pm_top_11, p5_c2) binomial-moment LP formulation,
which is rigorously valid for ALL (t_2, t_3, t_5, t_7) and ALL |S_B| >= 9028.

Zero floating-point trust in any upper bound:
  - HiGHS is used purely to propose a candidate dual vector (lam, mu).
  - Candidates are rounded to exact fractions.Fraction at DUAL_SCALE = 10^12
    (with lam clamped >= 0).
  - Exact integer-numerator feasibility is checked over all 2,016 states against
    exact Fraction objectives.
  - mu[0] is shifted upward by max(0, -min_slack) so dual feasibility holds
    EXACTLY for every state.
  - Post-shift dual feasibility is independently re-verified pointwise in exact
    Fraction arithmetic (lam >= 0, min_slack_post_shift >= 0, zero violations).
"""
import hashlib
import json
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

from scipy.optimize import linprog
from scipy.sparse import csc_matrix

W15B03_DIR = "/working_dir/c_f1747e554a7d588a/wave16_workspace/w15_master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W18A05_DIR = "/working_dir/c_f1747e554a7d588a/wave18_pkg/02_division2_explorations"
RHO_PATH = Path("/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json")
W18_JSON = Path(W18A05_DIR) / "w18a05_joint_q57_results.json"
W19_JSON = Path("/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-05/w19a05_joint_q57_all_offsets_results.json")

OUT_DIR = Path("/working_dir/c_59c9a77150789b77")
OUT_JSON = OUT_DIR / "w20a06_joint57_wide_delta_results.json"

sys.path.insert(0, W15B03_DIR)
sys.path.insert(0, W18A05_DIR)
import w15b03_affine_intersections as aff
import w18a05_joint_q57_block as w18

D0 = F(5184, 2257)
N_TOT = 20736
MIN_SB = 9028
DUAL_SCALE = 10 ** 12

DELTAS = [
    F(10, 100),
    F(15, 100),
    F(20, 100),
    F(25, 100),
    F(30, 100),
    F(35, 100),
    F(40, 100),
    F(45, 100),
    F(50, 100),
    F(525, 1000),
    F(55, 100),
    F(575, 1000),
    F(60, 100),
    F(625, 1000),
    F(65, 100),
    F(70, 100),
    F(75, 100),
]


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
        z2s = (
            range(256)
            if m2 == 1
            else [k * 16 + l for k in range(16) for l in range(16) if (u2 * k + v2 * l) % m2 == 0]
        )
        z3s = (
            range(81)
            if m3 == 1
            else [k * 9 + l for k in range(9) for l in range(9) if (u3 * k + v3 * l) % m3 == 0]
        )
        for z2 in z2s:
            base = z2 * 81
            for z3 in z3s:
                arr[base + z3] += 1
    return arr


def solve_and_certify_wide_delta(grps, h_tables, deltas, m1_extra_aff, w19_ref_by_d):
    """Build 4-group binomial-moment LP and certify every delta in exact Fraction arithmetic."""
    ng = len(grps)
    dims = [len(g) + 1 for g in grps]
    hit_vecs = [count_hits_zero(g) for g in grps]
    dist0 = Counter(zip(*hit_vecs))

    states = [
        (a, b, c, d)
        for a in range(dims[0])
        for b in range(dims[1])
        for c in range(dims[2])
        for d in range(dims[3])
    ]
    nv = len(states)

    # Exact equality constraints: normalization + all exact first moments
    eq_specs = [(0,) * ng]
    b_eq_exact = [F(1)]
    for gi, grp in enumerate(grps):
        vec = [0] * ng
        vec[gi] = 1
        eq_specs.append(tuple(vec))
        b_eq_exact.append(sum((F(1, g[7][0] * g[8][0]) for g in grp), F(0)))

    # Upper-bound binomial-moment constraints (valid for EVERY (t_2, t_3))
    ub_specs = []
    b_ub_exact = []

    def add_ub_exact(rt):
        if any(rt[k] >= dims[k] for k in range(ng)):
            return
        num = sum(
            math.prod(math.comb(st[k], rt[k]) for k in range(ng)) * cnt
            for st, cnt in dist0.items()
        )
        ub_specs.append((rt, 1))
        b_ub_exact.append(F(num, N_TOT))

    seen_rt = set()
    for i in range(ng):
        for j in range(i, ng):
            r = [0] * ng
            r[i] += 1
            r[j] += 1
            rt = tuple(r)
            if rt not in seen_rt:
                seen_rt.add(rt)
                add_ub_exact(rt)
    for i in range(3):
        for j in range(i, 3):
            for l in range(j, 3):
                r = [0] * ng
                r[i] += 1
                r[j] += 1
                r[l] += 1
                rt = tuple(r)
                if rt not in seen_rt:
                    seen_rt.add(rt)
                    add_ub_exact(rt)
    for i in range(2):
        for j in range(i, 2):
            for l in range(j, 2):
                for m in range(l, 2):
                    r = [0] * ng
                    r[i] += 1
                    r[j] += 1
                    r[l] += 1
                    r[m] += 1
                    rt = tuple(r)
                    if rt not in seen_rt:
                        seen_rt.add(rt)
                        add_ub_exact(rt)

    # Exact transverse pair lower bounds (valid for EVERY (t_2, t_3))
    for i in range(ng):
        for j in range(i, ng):
            tot = F(0)
            l1, l2 = grps[i], grps[j]
            for a in range(len(l1)):
                for b in range(a + 1 if i == j else 0, len(l2)):
                    tot += w18.min_inter_1p_frac(l1[a][7], l2[b][7], 2) * w18.min_inter_1p_frac(
                        l1[a][8], l2[b][8], 3
                    )
            if tot > 0:
                r = [0] * ng
                r[i] += 1
                r[j] += 1
                ub_specs.append((tuple(r), -1))
                b_ub_exact.append(-tot)

    def build_sparse_and_cols(specs):
        rows_i, cols_j, data = [], [], []
        nz_by_row = []
        for ri, spec in enumerate(specs):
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
                    sv = sign * v
                    rows_i.append(ri)
                    cols_j.append(ci)
                    data.append(float(sv))
                    row_nz.append((ci, sv))
            nz_by_row.append(row_nz)
        return csc_matrix((data, (rows_i, cols_j)), shape=(len(specs), nv)), nz_by_row

    A_eq_sp, eq_nz = build_sparse_and_cols(eq_specs)
    A_ub_sp, ub_nz = build_sparse_and_cols(ub_specs)
    b_eq_f = [float(x) for x in b_eq_exact]
    b_ub_f = [float(x) for x in b_ub_exact]

    # Precompute alpha[ci] in exact Fraction once (independent of delta)
    h5, h7, hm = h_tables
    alpha_exact = []
    for a, b, c, c2 in states:
        a5 = min(F(1), h5[a] + F(c2, 25))
        a7 = h7[b]
        alpha_exact.append(min(F(1), 1 - (1 - a5) * (1 - a7) + hm[c]))

    table = []
    print(
        f"  {'delta':>6s} | {'D':>7s} | {'D0*LP':>9s} | {'+D*extra':>9s} | "
        f"{'CERT_TOT':>9s} | {'shift':>9s} | {'post_slk':>9s} | {'viol':>4s} | {'time':>6s}"
    )
    print("  " + "-" * 86)

    for d in deltas:
        t_d = perf_counter()
        D = F(1, 1 - d)
        obj_exact = []
        obj_f = []
        for alpha in alpha_exact:
            ch = (alpha - d) / (1 - d)
            if ch < 0:
                ch = F(0)
            obj_exact.append(ch)
            obj_f.append(-float(ch))

        res = linprog(
            obj_f,
            A_ub=A_ub_sp,
            b_ub=b_ub_f,
            A_eq=A_eq_sp,
            b_eq=b_eq_f,
            bounds=(0, None),
            method="highs",
        )
        need(res.success, f"HiGHS failed at delta={d}: {res.message}")

        lam = [F(0) if v >= 0.0 else f_round_dual(-v) for v in res.ineqlin.marginals]
        mu = [f_round_dual(-v) for v in res.eqlin.marginals]
        need(all(x >= 0 for x in lam), f"negative lambda at delta={d}")

        # Exact integer-numerator accumulation at DUAL_SCALE
        lhs_num = [0] * nv
        for ri, row_nz in enumerate(ub_nz):
            need(DUAL_SCALE % lam[ri].denominator == 0, "lambda denominator mismatch")
            l_int = lam[ri].numerator * (DUAL_SCALE // lam[ri].denominator)
            if l_int:
                for ci, sv in row_nz:
                    lhs_num[ci] += l_int * sv
        for ri, row_nz in enumerate(eq_nz):
            need(DUAL_SCALE % mu[ri].denominator == 0, "mu denominator mismatch")
            m_int = mu[ri].numerator * (DUAL_SCALE // mu[ri].denominator)
            if m_int:
                for ci, sv in row_nz:
                    lhs_num[ci] += m_int * sv

        min_slack_pre = None
        for ci in range(nv):
            slack = F(lhs_num[ci], DUAL_SCALE) - obj_exact[ci]
            if min_slack_pre is None or slack < min_slack_pre:
                min_slack_pre = slack

        shift = -min_slack_pre if min_slack_pre < 0 else F(0)
        mu[0] += shift

        # Independent post-shift exact Fraction verification over ALL nv states
        lhs_check = [F(0)] * nv
        for ri, row_nz in enumerate(ub_nz):
            lv = lam[ri]
            if lv:
                for ci, sv in row_nz:
                    lhs_check[ci] += lv * sv
        for ri, row_nz in enumerate(eq_nz):
            mv = mu[ri]
            if mv:
                for ci, sv in row_nz:
                    lhs_check[ci] += mv * sv

        violations = 0
        min_slack_post = None
        for ci in range(nv):
            sl = lhs_check[ci] - obj_exact[ci]
            if sl < 0:
                violations += 1
            if min_slack_post is None or sl < min_slack_post:
                min_slack_post = sl

        need(violations == 0, f"{violations} exact dual feasibility violations at delta={d}")
        need(min_slack_post >= 0, f"negative post-shift slack at delta={d}: {min_slack_post}")
        need(all(x >= 0 for x in lam), f"negative lambda post-shift at delta={d}")

        cert_lp_unif = sum((lam[j] * b_ub_exact[j] for j in range(len(lam))), F(0)) + sum(
            (mu[i] * b_eq_exact[i] for i in range(len(mu))), F(0)
        )
        need(float(cert_lp_unif) >= -res.fun - 1e-9, f"dual < primal at delta={d}")

        cert_lp_d0 = D0 * cert_lp_unif
        cert_extra = D * m1_extra_aff
        cert_total = min(F(1), cert_lp_d0 + cert_extra)
        duality_gap_f = float(cert_lp_unif) - (-res.fun)

        w19_match = None
        ds = str(d)
        if ds in w19_ref_by_d:
            ref_exact = F(w19_ref_by_d[ds])
            w19_match = (cert_total == ref_exact)

        dt = perf_counter() - t_d
        row = {
            "delta": ds,
            "delta_f": float(d),
            "D": str(D),
            "D_f": float(D),
            "primal_highs_unif_f": -res.fun,
            "duality_gap_unif_f": duality_gap_f,
            "dual_min_slack_pre_shift_exact": str(min_slack_pre),
            "dual_shift_exact": str(shift),
            "dual_shift_f": float(shift),
            "dual_min_slack_post_shift_exact": str(min_slack_post),
            "dual_min_slack_post_shift_f": float(min_slack_post),
            "dual_lam_nonneg": True,
            "dual_state_violations": violations,
            "states_checked": nv,
            "cert_lp_unif_exact": str(cert_lp_unif),
            "cert_lp_unif_f": float(cert_lp_unif),
            "cert_D0_lp_exact": str(cert_lp_d0),
            "cert_D0_lp_f": float(cert_lp_d0),
            "cert_D_extra_aff_exact": str(cert_extra),
            "cert_D_extra_aff_f": float(cert_extra),
            "cert_total_4g_lp_exact": str(cert_total),
            "cert_total_4g_lp_f": float(cert_total),
            "matches_w19a05_exact": w19_match,
            "solve_and_verify_seconds": round(dt, 2),
        }
        table.append(row)
        print(
            f"  {float(d):6.3f} | {str(D):>7s} | {float(cert_lp_d0):9.6f} | {float(cert_extra):9.6f} | "
            f"{float(cert_total):9.6f} | {float(shift):9.2e} | {float(min_slack_post):9.2e} | "
            f"{violations:4d} | {dt:5.2f}s"
        )

    return {
        "dims": dims,
        "num_vars": nv,
        "num_eq": len(eq_specs),
        "num_ub": len(ub_specs),
        "dist0_nonzeros": len(dist0),
        "dual_scale": str(DUAL_SCALE),
        "all_dual_checks_passed": all(
            r["dual_lam_nonneg"] and r["dual_state_violations"] == 0 for r in table
        ),
        "table": table,
    }


def main():
    t0 = perf_counter()
    rho_j = json.loads(RHO_PATH.read_text())
    rho_map = {(v["A"], v["B"]): F(v["rho_exact"]) for v in rho_j["buckets"].values()}
    w18_j = json.loads(W18_JSON.read_text())
    w19_j = json.loads(W19_JSON.read_text())

    w19_ref_by_d = {
        r["delta"]: r["cert_total_5g_lp_exact"]
        for r in w19_j["certified_all_offset_5group_lp"]["table"]
    }

    # Exact enumeration reproduction
    rows, good, tail, _ = w18.enumerate_q57(w18.N_CUT)
    need(len(rows) == 1089, f"expected 1089 candidate rows, got {len(rows)}")
    need(len(good) == 228, f"expected 228 genuine rows, got {len(good)}")
    need(tail == F(349734742031534, 10 ** 18), f"unexpected tail {tail}")
    head_ab = [g for g in good if g[3] <= 4 and g[4] <= 2]
    rest_ab = [g for g in good if g[3] > 4 or g[4] > 2]
    need(len(head_ab) == 95 and len(rest_ab) == 133, "unexpected head/rest split")

    # 4-group partition + p_tiny (exact W19A-05 formulation)
    p5_top = [g for g in head_ab if g[5] == 1 and g[6] == 0]
    p7_top = [g for g in head_ab if g[5] == 0 and g[6] == 1]
    pm_top = [g for g in head_ab if g[5] == 1 and g[6] == 1]
    p5_c2 = [g for g in head_ab if g[5] == 2 and g[6] == 0]
    used = {g[0] for g in (p5_top + p7_top + pm_top + p5_c2)}
    p_tiny = [g for g in head_ab if g[0] not in used]
    need(len(p5_top) == 6 and len(p7_top) == 8 and len(pm_top) == 7, "unexpected top group sizes")
    need(len(p5_c2) == 3 and len(p_tiny) == 71, "unexpected c2/tiny sizes")

    # Exact M1_tiny_aff (71 rows) + M1_rest_aff (133 rows + tail)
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
    need(
        m1_extra_aff == F(w19_j["extra_moments"]["m1_extra_aff_tot"]),
        "M1_extra_aff mismatch vs W19A-05",
    )

    print(f"=== WAVE 20A-06: JOINT(q=5,7) WIDE-DELTA EXACT DUAL-LP SWEEP ===")
    print(f"  head_ab={len(head_ab)}, rest_ab={len(rest_ab)}, groups=[6,8,7,3], p_tiny={len(p_tiny)}")
    print(f"  M1_extra_aff = {float(m1_extra_aff):.10f} (EXACT match to W19A-05)")
    print(f"  Sweeping {len(DELTAS)} deltas in [0.10, 0.75] with exact Fraction dual verification:\n")

    h5 = exact_hunter_max_1p(p5_top, 5, 1)
    h7 = exact_hunter_max_1p(p7_top, 7, 1)
    hm = exact_hunter_max_mixed(pm_top)

    lp_res = solve_and_certify_wide_delta(
        [p5_top, p7_top, pm_top, p5_c2],
        (h5, h7, hm),
        DELTAS,
        m1_extra_aff,
        w19_ref_by_d,
    )

    best_row = min(lp_res["table"], key=lambda r: F(r["cert_total_4g_lp_exact"]))
    elapsed = perf_counter() - t0

    out = {
        "task": "Wave 20A-06 (Goal 3): Joint(q=5,7) Wide-Delta Exact Dual-LP Sweep",
        "reference_script": "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-05/w19a05_joint_q57_all_offsets.py",
        "reference_json": str(W19_JSON),
        "cutoff_e": w18.N_CUT,
        "D0": str(D0),
        "MIN_SB": MIN_SB,
        "groups": {
            "p5_top_c1": len(p5_top),
            "p7_top_d1": len(p7_top),
            "pm_top_11": len(pm_top),
            "p5_c2": len(p5_c2),
            "p_tiny": len(p_tiny),
        },
        "extra_moments": {
            "m1_tiny_aff": str(m1_tiny_aff),
            "m1_rest_aff_tot": str(m1_rest_aff),
            "m1_extra_aff_tot": str(m1_extra_aff),
            "m1_extra_aff_tot_f": float(m1_extra_aff),
            "matches_w19a05_exact": True,
        },
        "sweep_deltas": [str(d) for d in DELTAS],
        "sweep_deltas_f": [float(d) for d in DELTAS],
        "exact_dual_lp_sweep": lp_res,
        "optimal": {
            "delta": best_row["delta"],
            "delta_f": best_row["delta_f"],
            "D": best_row["D"],
            "cert_lp_unif_exact": best_row["cert_lp_unif_exact"],
            "cert_lp_unif_f": best_row["cert_lp_unif_f"],
            "cert_D0_lp_exact": best_row["cert_D0_lp_exact"],
            "cert_D0_lp_f": best_row["cert_D0_lp_f"],
            "cert_D_extra_aff_exact": best_row["cert_D_extra_aff_exact"],
            "cert_D_extra_aff_f": best_row["cert_D_extra_aff_f"],
            "cert_total_4g_lp_exact": best_row["cert_total_4g_lp_exact"],
            "cert_total_4g_lp_f": best_row["cert_total_4g_lp_f"],
            "dual_shift_exact": best_row["dual_shift_exact"],
            "dual_min_slack_post_shift_exact": best_row["dual_min_slack_post_shift_exact"],
            "dual_state_violations": best_row["dual_state_violations"],
        },
        "w19a05_cross_checks": {
            r["delta"]: {
                "matches_w19a05_exact": r["matches_w19a05_exact"],
                "w20a06_f": r["cert_total_4g_lp_f"],
            }
            for r in lp_res["table"]
            if r["matches_w19a05_exact"] is not None
        },
        "runtime_seconds": round(elapsed, 2),
    }

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n=== SUMMARY ===")
    print(f"  All dual feasibility checks passed: {lp_res['all_dual_checks_passed']} (0 violations across all {len(DELTAS)} deltas x {lp_res['num_vars']} states)")
    print(f"  Optimal delta = {best_row['delta']} ({best_row['delta_f']:.3f}), D = {best_row['D']}")
    print(f"  Optimal bound = {best_row['cert_total_4g_lp_f']:.10f}")
    print(f"  Exact rational = {best_row['cert_total_4g_lp_exact']}")
    print(f"  Total runtime = {elapsed:.2f}s")
    print(f"  SHA-256 script: {sha256_file(__file__)}")
    print(f"  SHA-256 json  : {sha256_file(OUT_JSON)}")


if __name__ == "__main__":
    main()
