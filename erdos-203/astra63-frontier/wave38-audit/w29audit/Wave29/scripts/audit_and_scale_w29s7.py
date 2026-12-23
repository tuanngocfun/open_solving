"""W29-S7: Direction-aware & support-aware factorial geometry audit and scaling.
Pure exact int / fractions.Fraction arithmetic (zero float literals, python3 -O safe).
Read-only access to /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sys
import time

S = 10**24
DELTA = F(3, 20)
D_CAP = 1 / (1 - DELTA)  # 20/17


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def cdiv(x):
    return -(-x.numerator // x.denominator)


def fdiv(x):
    return x.numerator // x.denominator


def h_uncapped(y, d=DELTA):
    return max(F(0), (y - d) / (1 - d))


def coeff_dir(q, d=DELTA):
    a = q * d
    k = a.numerator // a.denominator + 1
    need(k >= 2, f"delta*q < 1 for q={q}")
    nstar = max(k, (2 * a).numerator // (2 * a).denominator)
    C = (nstar - a) / (q * (1 - d) * comb(nstar, 2))
    # Verify C matches exact max over s in [2, q]
    C_check = max(h_uncapped(F(s, q), d) / comb(s, 2) for s in range(2, q + 1))
    need(C == C_check, f"C mismatch for q={q}: {C} vs {C_check}")
    N = cdiv(4 / (q * (1 - d) * C)) + 1
    best = None
    for n in range(2, N + 1):
        for m in range(2, n + 1):
            val = (C * comb(n, 2) - h_uncapped(F(n * q - (m - 1), q * q), d)) / comb(m, 2)
            cand = (val, n, m)
            if best is None or cand < best:
                best = cand
    D, n0, m0 = best
    need(F(0) <= D <= C / 2, f"tail gate failed for q={q}: D={D}, C={C}")
    # Also verify tail inequality at n = N, N+1, N+50 for worst m=n
    for nt in (N, N + 1, N + 50):
        lhs = C - F(2, 1) / (q * (1 - d) * (nt - 1))
        need(lhs >= C / 2, f"tail formula check failed at n={nt}")
        actual_min = (C * comb(nt, 2) - h_uncapped(F(nt * q - (nt - 1), q * q), d)) / comb(nt, 2)
        need(actual_min >= lhs >= C / 2, f"actual tail failed at n={nt}")
    return C, D, n0, m0, N


def audit_pairlaw():
    # Exact q=11 witness check
    q = 11
    alpha = F(1, q)
    u = F(1, q * q)
    actual = F(1, q * q - q)
    linear = u * (1 + D_CAP * alpha)
    old = D_CAP * u
    need(actual / u == F(11, 10), "actual mult")
    need(linear / u == F(207, 187), "linear mult")
    need(old / u == F(20, 17), "old mult")
    need(u < actual < linear < old, "ordering")
    # Algebraic check of 1/(1-t) <= 1 + t/(1-delta) for t in [0, delta]
    for k in range(301):
        t = DELTA * F(k, 300)
        need(F(1) / (1 - t) <= 1 + t * D_CAP <= D_CAP, f"ineq at t={t}")
    # Check minimal number of distinct lines at prime r >= 11 needed to reach or exceed delta=3/20
    # Each line has uniform mass 1/r. k lines with disjoint/non-overlapping or general position mass:
    # k lines in F_r^2 cover at least k*r - comb(k,2) cells, so alpha >= k/r - comb(k,2)/r^2.
    reach = {}
    for r in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 97):
        k = 1
        while F(k * r - comb(k, 2), r * r) < DELTA:
            k += 1
        # With k genuine lines in general position, alpha >= delta => multiplier attains D = 20/17
        reach[r] = {
            "k_lines_to_saturate_delta": k,
            "alpha_lower_bound": str(F(k * r - comb(k, 2), r * r)),
            "single_line_alpha": str(F(1, r)),
            "single_line_exact_mult": str(F(r, r - 1)),
            "single_line_linear_mult": str(1 + D_CAP * F(1, r)),
        }
    return reach


def main():
    base_root = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
    for name in ("w17a01_heavy16_m385.py", "w15b03_heavy16.py", "w21a02_modelb_heavy16.py"):
        p = next(p for p in (base_root / "redteam_w28" / "prior_w21").rglob(name) if not ("staging" in str(p) or "pkgs" in str(p)))
        sys.path.insert(0, str(p.parent.resolve()))

    src_path = base_root / "wave28_bundle" / "w28b01_q43_47_53_modelb_100m.py"
    src = src_path.read_text()

    def replace(a, b):
        nonlocal src
        need(src.count(a) == 1, "unexpected producer text: " + a[:60])
        src = src.replace(a, b)

    replace("items = []\n    vq_counts = Counter()",
            "items = []\n    direction_by_item = {}\n    xhi = 0\n    xcount = 0\n    vq_counts = Counter()")
    replace("items.append((g2, g3, a, b, odd_dict, odd_list, mask, has_57, n_ge11, vq, d, d_odd_no_q))",
            """item=(g2, g3, a, b, odd_dict, odd_list, mask, has_57, n_ge11, vq, d, d_odd_no_q)
        items.append(item)
        if vq==1:
            u,v,_=mb.get_direction_at_prime_power(p,e,q,1)
            direction_by_item[id(item)]=(u,v)""")
    replace("tot_off_dp1_hi += comb_dp1_hi\n",
            """tot_off_dp1_hi += comb_dp1_hi
                        if vq1==vq2==1:
                            u,v=direction_by_item[id(lst1[ii])]
                            a_,b_=direction_by_item[id(lst_other[jj])]
                            if (u*b_-v*a_)%q:
                                xhi+=comb_mb_hi
                                xcount+=mult
""")
    replace('"off_dp1_hi_S": tot_off_dp1_hi,',
            '"off_dp1_hi_S": tot_off_dp1_hi, "cross_unit_hi_S": xhi, "cross_unit_count_ordered": xcount,')

    scope = {"__name__": "w29_s7_probe"}
    exec(compile(src, "w28b01-patched", "exec"), scope)

    rho_path = base_root / "redteam_w28" / "prior_w21" / "w17audit" / "deliver" / "rho_table.json"
    rho = {(v["A"], v["B"]): F(v["rho_exact"]) for v in json.loads(rho_path.read_text())["buckets"].values()}

    print("=== 1. HEAVY-16 EXACT COEFFICIENTS (C_2, D_q, n0, m0, N) ===")
    heavy16 = [29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
    coeff_table = {}
    for q in heavy16:
        C, D, n0, m0, N = coeff_dir(q)
        ratio = D / C
        coeff_table[q] = {
            "C": str(C), "D": str(D),
            "D_over_C_pct_floor": fdiv(ratio * 10000),
            "n0": n0, "m0": m0, "N": N,
        }
        print(f"q={q:2d} C={str(C):>12s} D={str(D):>12s} n0={n0:2d} m0={m0:2d} N={N:3d} D/C~={fdiv(ratio*10000)}/10000")

    print("\n=== 2. PAIRLAW SUPPORT-AWARE AUDIT ===")
    reach = audit_pairlaw()
    for r, info in reach.items():
        print(f"r={r:2d} k_sat={info['k_lines_to_saturate_delta']:2d} alpha_lb={info['alpha_lower_bound']:>10s} 1-line_exact={info['single_line_exact_mult']:>8s} 1-line_lin={info['single_line_linear_mult']:>10s}")

    print("\n=== 3. MODEL B TRANSVERSE SCALING AT CUTOFF 5,000,000 (NO DP1) ===")
    cutoff = 5_000_000
    stages = [29, 31, 37, 41, 43]
    pilot_results = {}
    total_saving_frac = F(0)
    total_saving_floor_S = 0
    for q in stages:
        t0 = time.monotonic()
        data = scope["compute_head_modelb_mr"](q, 385, cutoff, 5000, rho)
        surv = data[-2]
        sxs = scope["compute_sxs_modelb_dp1_exact_fast"](q, surv, rho, {}, {}, {})
        off_mb = int(sxs["off_mb_hi_S"])
        cross = int(sxs["cross_unit_hi_S"])
        xcount = int(sxs["cross_unit_count_ordered"])
        need(0 <= cross <= off_mb, f"cross out of range for q={q}")
        C, D, n0, m0, N = coeff_dir(q)
        saving_exact = F(q * q, 2 * S) * D * cross
        saving_floor_S = fdiv(saving_exact * S)
        # Share of off_mb_hi_S that is transverse v=1
        share_bp = (cross * 10000) // off_mb if off_mb > 0 else 0
        elapsed_ms = int((time.monotonic() - t0) * 1000)
        pilot_results[q] = {
            "cutoff": cutoff,
            "n_surv": len(surv),
            "off_mb_hi_S": str(off_mb),
            "cross_unit_hi_S": str(cross),
            "cross_unit_count_ordered": xcount,
            "cross_share_bp": share_bp,
            "C": str(C),
            "D": str(D),
            "saving_exact_fraction": str(saving_exact),
            "saving_floor_S": str(saving_floor_S),
            "elapsed_ms": elapsed_ms,
        }
        total_saving_frac += saving_exact
        total_saving_floor_S += saving_floor_S
        print(f"q={q:2d} n_surv={len(surv):4d} off_mb_S={off_mb} cross_S={cross} ({share_bp}/10000) xord={xcount} saving_floor_S={saving_floor_S} time_ms={elapsed_ms}")

    # Verify q=29 5M exact match with redteam_w28/geometry/modelb_direction_probe.json
    ref_q29_saving = F(4958354830898348258913, 6800000000000000000000000)
    need(F(pilot_results[29]["saving_exact_fraction"]) == ref_q29_saving, "q=29 5M saving mismatch!")
    print(f"\nEXACT PARITY PASS: q=29 5M saving == {ref_q29_saving}")
    print(f"SUM (q=29,31,37,41,43 at 5M) saving_floor_S = {total_saving_floor_S}")
    print(f"SUM exact numerator/denominator check floor_S(sum) = {fdiv(total_saving_frac * S)}")

    out = {
        "heavy16_coeffs": coeff_table,
        "pairlaw_saturation": reach,
        "modelb_5m_scaling": pilot_results,
        "sum_5m_saving_floor_S": str(total_saving_floor_S),
        "sum_5m_saving_exact_floor_S": str(fdiv(total_saving_frac * S)),
    }
    Path("/working_dir/c_0a40eb218927b884/w29_s7_results.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
