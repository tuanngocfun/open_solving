"""W30-S4: Heavy-16 Upper (q=47,53,59,61,67,71,73,79,83,89,97) Transverse Geometry Scaling at 5M.
Pure exact int / fractions.Fraction arithmetic (zero float literals, python3 -B -O safe).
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
GAP_Q97_NUM = 2803861176583532440473
UPPER_QS = [47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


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
    for nt in (N, N + 1, N + 50):
        lhs = C - F(2, 1) / (q * (1 - d) * (nt - 1))
        need(lhs >= C / 2, f"tail formula check failed at n={nt}")
        actual_min = (C * comb(nt, 2) - h_uncapped(F(nt * q - (nt - 1), q * q), d)) / comb(nt, 2)
        need(actual_min >= lhs >= C / 2, f"actual tail failed at n={nt}")
    return C, D, n0, m0, N


def build_patched_scope(base_root):
    for name in ("w17a01_heavy16_m385.py", "w15b03_heavy16.py", "w21a02_modelb_heavy16.py"):
        p = next(
            p
            for p in (base_root / "redteam_w28" / "prior_w21").rglob(name)
            if not ("staging" in str(p) or "pkgs" in str(p))
        )
        sys.path.insert(0, str(p.parent.resolve()))

    src_path = base_root / "wave28_bundle" / "w28b01_q43_47_53_modelb_100m.py"
    src = src_path.read_text()

    def replace(a, b):
        nonlocal src
        need(src.count(a) == 1, "unexpected producer text: " + a[:60])
        src = src.replace(a, b)

    replace(
        "items = []\n    vq_counts = Counter()",
        "items = []\n    direction_by_item = {}\n    xhi = 0\n    xcount = 0\n    vq_counts = Counter()",
    )
    replace(
        "items.append((g2, g3, a, b, odd_dict, odd_list, mask, has_57, n_ge11, vq, d, d_odd_no_q))",
        """item=(g2, g3, a, b, odd_dict, odd_list, mask, has_57, n_ge11, vq, d, d_odd_no_q)
        items.append(item)
        if vq==1:
            u,v,_=mb.get_direction_at_prime_power(p,e,q,1)
            direction_by_item[id(item)]=(u,v)""",
    )
    replace(
        "tot_off_dp1_hi += comb_dp1_hi\n",
        """tot_off_dp1_hi += comb_dp1_hi
                        if vq1==vq2==1:
                            u,v=direction_by_item[id(lst1[ii])]
                            a_,b_=direction_by_item[id(lst_other[jj])]
                            if (u*b_-v*a_)%q:
                                xhi+=comb_mb_hi
                                xcount+=mult
""",
    )
    replace(
        '"off_dp1_hi_S": tot_off_dp1_hi,',
        '"off_dp1_hi_S": tot_off_dp1_hi, "cross_unit_hi_S": xhi, "cross_unit_count_ordered": xcount,',
    )

    scope = {"__name__": "w30_s4_probe"}
    exec(compile(src, "w28b01-patched", "exec"), scope)
    return scope


def main():
    base_root = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
    scope = build_patched_scope(base_root)
    rho_path = base_root / "redteam_w28" / "prior_w21" / "w17audit" / "deliver" / "rho_table.json"
    rho = {(v["A"], v["B"]): F(v["rho_exact"]) for v in json.loads(rho_path.read_text())["buckets"].values()}

    w29_s7 = json.loads((base_root / "wave29_bundle" / "scripts" / "w29_s7_results.json").read_text())
    s3_5m_frac = sum((F(v["saving_exact_fraction"]) for v in w29_s7["modelb_5m_scaling"].values()), F(0))
    s3_5m_floor_sum = sum(int(v["saving_floor_S"]) for v in w29_s7["modelb_5m_scaling"].values())

    cutoff = 5_000_000
    results = {}
    tot_saving_frac = F(0)
    tot_saving_floor_S = 0
    t_all = time.monotonic()

    print("=== W30-S4 HEAVY-16 UPPER (q=47..97) AT CUTOFF 5,000,000 (RESTORED MODEL B, NO DP1) ===")
    for q in UPPER_QS:
        t0 = time.monotonic()
        data = scope["compute_head_modelb_mr"](q, 385, cutoff, 5000, rho)
        surv = data[-2]
        stats = data[-1]
        sxs = scope["compute_sxs_modelb_dp1_exact_fast"](q, surv, rho, {}, {}, {})
        off_mb = int(sxs["off_mb_hi_S"])
        cross = int(sxs["cross_unit_hi_S"])
        xcount = int(sxs["cross_unit_count_ordered"])
        need(0 <= cross <= off_mb, f"cross out of range for q={q}")
        C, D, n0, m0, N = coeff_dir(q)
        need(str(C) == w29_s7["heavy16_coeffs"][str(q)]["C"], f"C mismatch vs w29_s7 for q={q}")
        need(str(D) == w29_s7["heavy16_coeffs"][str(q)]["D"], f"D mismatch vs w29_s7 for q={q}")
        saving_exact = F(q * q, 2 * S) * D * cross
        saving_floor_S = fdiv(saving_exact * S)
        share_bp = (cross * 10000) // off_mb if off_mb > 0 else 0
        elapsed_ms = int((time.monotonic() - t0) * 1000)
        results[str(q)] = {
            "cutoff": cutoff,
            "n_gen": stats["n_gen"],
            "n_adm": stats["n_adm"],
            "n_bad": stats["n_bad"],
            "n_surv": stats["n_surv"],
            "off_mb_hi_S": str(off_mb),
            "cross_unit_hi_S": str(cross),
            "cross_unit_count_ordered": xcount,
            "cross_share_bp": share_bp,
            "C": str(C),
            "D": str(D),
            "n0": n0,
            "m0": m0,
            "N": N,
            "saving_exact_fraction": str(saving_exact),
            "saving_floor_S": str(saving_floor_S),
            "elapsed_ms": elapsed_ms,
        }
        tot_saving_frac += saving_exact
        tot_saving_floor_S += saving_floor_S
        print(
            f"q={q:2d} gen={stats['n_gen']:5d} adm={stats['n_adm']:5d} bad={stats['n_bad']:5d} "
            f"surv={stats['n_surv']:4d} off_mb_S={off_mb} cross_S={cross} ({share_bp}/10000) "
            f"xord={xcount} save_S={saving_floor_S} ms={elapsed_ms}"
        )

    total_ms = int((time.monotonic() - t_all) * 1000)
    combined_frac = s3_5m_frac + tot_saving_frac
    combined_floor_S = fdiv(combined_frac * S)
    gap_frac = F(GAP_Q97_NUM, S)
    remaining_after_5m = gap_frac - combined_frac

    print(f"\nS4 (11 primes at 5M) sum(floor_S)   = {tot_saving_floor_S}")
    print(f"S4 (11 primes at 5M) floor_S(sum)   = {fdiv(tot_saving_frac * S)}")
    print(f"S3 (5 primes at 5M)  sum(floor_S)   = {s3_5m_floor_sum}")
    print(f"S3+S4 (16 primes 5M) floor_S(sum)   = {combined_floor_S}")
    print(f"Gap q<=97                           = {GAP_Q97_NUM} / S")
    print(f"Remaining gap after S3+S4 @ 5M      = {fdiv(remaining_after_5m * S)} / S (exact_floor)")
    print(f"Total runtime_ms                    = {total_ms}")

    out = {
        "wave": "W30-S4",
        "cutoff": cutoff,
        "delta": str(DELTA),
        "D_prior_5_7_and_ge11": "20/17",
        "model": "restored Model B (NO DP1), true row-support {5,7}",
        "results": results,
        "s4_sum_floor_S": str(tot_saving_floor_S),
        "s4_exact_floor_S": str(fdiv(tot_saving_frac * S)),
        "s4_exact_fraction": str(tot_saving_frac),
        "s3_5m_exact_floor_S": str(fdiv(s3_5m_frac * S)),
        "combined_s3_s4_5m_exact_floor_S": str(combined_floor_S),
        "gap_q97_S": str(GAP_Q97_NUM),
        "remaining_after_s3_s4_5m_floor_S": str(fdiv(remaining_after_5m * S)),
        "total_runtime_ms": total_ms,
    }
    Path("/working_dir/c_d1536b5d2d7ea189/w30_s4_5m_results.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
