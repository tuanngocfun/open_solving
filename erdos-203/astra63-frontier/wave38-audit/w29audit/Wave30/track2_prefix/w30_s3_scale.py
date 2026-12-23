"""W30-S3: Heavy-16 Lower (q=29, 31, 37, 41, 43) Transverse Geometry Scaling (Track 2).

Pure exact int / fractions.Fraction arithmetic (zero float literals, python3 -B -O safe).
Read-only access to /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/.
Uses restored Model B caps (NO DP1) and true row-support {5,7} weights (single D=20/17).
Strictly separate from factorial/ mixed-depth savings.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import argparse
import json
import sys
import time

S = 10 ** 24
DELTA = F(3, 20)
D_CAP = 1 / (1 - DELTA)  # 20/17
STAGES = [29, 31, 37, 41, 43]
BASE_ROOT = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate")
OUT_DIR = Path("/working_dir/c_c7ceba6274f6cf4d")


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


def load_w28b01_patched():
    for name in ("w17a01_heavy16_m385.py", "w15b03_heavy16.py", "w21a02_modelb_heavy16.py"):
        p = next(
            p for p in (BASE_ROOT / "redteam_w28" / "prior_w21").rglob(name)
            if not ("staging" in str(p) or "pkgs" in str(p))
        )
        sys.path.insert(0, str(p.parent.resolve()))

    src_path = BASE_ROOT / "wave28_bundle" / "w28b01_q43_47_53_modelb_100m.py"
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

    scope = {"__name__": "w30_s3_probe"}
    exec(compile(src, "w28b01-patched", "exec"), scope)
    return scope


def load_reference_100m():
    refs = {}
    d29 = json.loads((BASE_ROOT / "wave27_bundle/w27c01_q29_modelb_100m_results.json").read_text())
    st29 = d29["extended_100M_modelb"]["stats"]
    refs[29] = {
        "n_gen": st29["n_gen"],
        "n_adm": st29["n_adm"],
        "n_bad": st29["n_bad"],
        "n_surv": st29["n_surv"],
        "off_mb_hi_S": str(d29["extended_100M_modelb"]["m2_decomposition"]["off_mb_hi_S"]),
        "source": "wave27_bundle/w27c01_q29_modelb_100m_results.json",
    }
    d31 = json.loads((BASE_ROOT / "wave27_bundle/w27c02_q31_modelb_100m_results.json").read_text())
    st31 = d31["extended_100M"]["stats"]
    refs[31] = {
        "n_gen": st31["n_gen"],
        "n_adm": st31["n_adm"],
        "n_bad": st31["n_bad"],
        "n_surv": st31["n_surv"],
        "off_mb_hi_S": str(d31["extended_100M"]["m2_decomposition"]["off_mb_hi"]["exact_S"]),
        "source": "wave27_bundle/w27c02_q31_modelb_100m_results.json",
    }
    d3741 = json.loads((BASE_ROOT / "wave27_bundle/w27c03_q37_41_modelb_100m_results.json").read_text())
    for q in (37, 41):
        r = d3741["results"][str(q)]
        st = r["stats"]
        refs[q] = {
            "n_gen": st["n_gen"],
            "n_adm": st["n_adm"],
            "n_bad": st["n_bad"],
            "n_surv": st["n_surv"],
            "off_mb_hi_S": str(r["m2_decomposition"]["off_mb_hi"]["exact_S"]),
            "source": "wave27_bundle/w27c03_q37_41_modelb_100m_results.json",
        }
    d43 = json.loads((BASE_ROOT / "wave28_bundle/w28b01_q43_47_53_modelb_100m_results.json").read_text())
    r43 = d43["results"]["43"]["extended_100m"]
    st43 = r43["stats"]
    refs[43] = {
        "n_gen": st43["n_gen"],
        "n_adm": st43["n_adm"],
        "n_bad": st43["n_bad"],
        "n_surv": st43["n_surv"],
        "off_mb_hi_S": str(r43["m2_decomposition"]["off_mb_hi_S"]["exact_S"]),
        "source": "wave28_bundle/w28b01_q43_47_53_modelb_100m_results.json",
    }
    return refs


def load_reference_30m():
    refs = {}
    d31 = json.loads((BASE_ROOT / "wave27_bundle/w27c02_q31_modelb_100m_results.json").read_text())
    st31 = d31["baseline_30M_verified"]["stats"]
    refs[31] = {
        "n_gen": st31["n_gen"],
        "n_adm": st31["n_adm"],
        "n_bad": st31["n_bad"],
        "n_surv": st31["n_surv"],
        "off_mb_hi_S": str(d31["baseline_30M_verified"]["m2_decomposition"]["off_mb_hi"]["exact_S"]),
        "source": "wave27_bundle/w27c02_q31_modelb_100m_results.json",
    }
    d43 = json.loads((BASE_ROOT / "wave28_bundle/w28b01_q43_47_53_modelb_100m_results.json").read_text())
    p43 = d43["results"]["43"]["parity_30m_verified"]
    st43 = p43["stats"]
    refs[43] = {
        "n_gen": st43["n_gen"],
        "n_adm": st43["n_adm"],
        "n_bad": st43["n_bad"],
        "n_surv": st43["n_surv"],
        "off_mb_hi_S": str(p43["m2_decomposition"]["off_mb_hi_S"]["exact_S"]),
        "source": "wave28_bundle/w28b01_q43_47_53_modelb_100m_results.json",
    }
    return refs


def run_cutoff(cutoff, scope, rho, refs_30m, refs_100m):
    print(f"\n=== W30-S3 MODEL B TRANSVERSE SCALING AT CUTOFF {cutoff:,} (NO DP1) ===", flush=True)
    results = {}
    total_saving_frac = F(0)
    total_saving_floor_S = 0
    total_off_mb_S = 0
    total_cross_S = 0
    t_all = time.monotonic()

    ref_map = refs_100m if cutoff == 100_000_000 else (refs_30m if cutoff == 30_000_000 else {})

    for q in STAGES:
        t0 = time.monotonic()
        data = scope["compute_head_modelb_mr"](q, 385, cutoff, 5000, rho)
        t_head = time.monotonic()
        surv = data[-2]
        stats = data[-1]
        sxs = scope["compute_sxs_modelb_dp1_exact_fast"](q, surv, rho, {}, {}, {})
        t_sxs = time.monotonic()

        off_mb = int(sxs["off_mb_hi_S"])
        cross = int(sxs["cross_unit_hi_S"])
        xcount = int(sxs["cross_unit_count_ordered"])
        need(0 <= cross <= off_mb, f"cross out of range for q={q}")

        C, D, n0, m0, N = coeff_dir(q)
        saving_exact = F(q * q, 2 * S) * D * cross
        saving_floor_S = fdiv(saving_exact * S)
        share_bp = (cross * 10000) // off_mb if off_mb > 0 else 0

        head_ms = int((t_head - t0) * 1000)
        sxs_ms = int((t_sxs - t_head) * 1000)
        elapsed_ms = int((t_sxs - t0) * 1000)

        parity = None
        if q in ref_map:
            rf = ref_map[q]
            parity_ok = (
                stats["n_gen"] == rf["n_gen"]
                and stats["n_adm"] == rf["n_adm"]
                and stats["n_bad"] == rf["n_bad"]
                and len(surv) == rf["n_surv"]
                and str(off_mb) == rf["off_mb_hi_S"]
            )
            parity = {
                "pass": parity_ok,
                "ref_source": rf["source"],
                "n_gen_match": stats["n_gen"] == rf["n_gen"],
                "n_adm_match": stats["n_adm"] == rf["n_adm"],
                "n_bad_match": stats["n_bad"] == rf["n_bad"],
                "n_surv_match": len(surv) == rf["n_surv"],
                "off_mb_hi_S_match": str(off_mb) == rf["off_mb_hi_S"],
            }
            need(parity_ok, f"Parity mismatch for q={q} at {cutoff}: got {stats} off_mb={off_mb} vs ref {rf}")

        results[str(q)] = {
            "cutoff": cutoff,
            "n_gen": stats["n_gen"],
            "n_adm": stats["n_adm"],
            "n_bad": stats["n_bad"],
            "n_bad_c1_coprime35": stats.get("n_bad_c1_coprime35"),
            "n_bad_c2_div5or7": stats.get("n_bad_c2_div5or7"),
            "n_surv": len(surv),
            "tail_d_odd_orders": stats.get("tail_d_odd_orders"),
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
            "head_ms": head_ms,
            "sxs_ms": sxs_ms,
            "elapsed_ms": elapsed_ms,
            "parity": parity,
        }
        total_saving_frac += saving_exact
        total_saving_floor_S += saving_floor_S
        total_off_mb_S += off_mb
        total_cross_S += cross

        p_tag = "PARITY_PASS" if (parity and parity["pass"]) else "NO_REF"
        print(
            f"q={q:2d} gen={stats['n_gen']:5d} adm={stats['n_adm']:5d} bad={stats['n_bad']:5d} surv={len(surv):4d} "
            f"off_mb_S={off_mb} cross_S={cross} ({share_bp}/10000) xord={xcount} "
            f"save_floor_S={saving_floor_S} head_ms={head_ms} sxs_ms={sxs_ms} [{p_tag}]",
            flush=True,
        )

    total_ms = int((time.monotonic() - t_all) * 1000)
    total_share_bp = (total_cross_S * 10000) // total_off_mb_S if total_off_mb_S > 0 else 0
    exact_sum_floor_S = fdiv(total_saving_frac * S)
    print(
        f"TOTAL cutoff={cutoff:,}: off_mb_S={total_off_mb_S} cross_S={total_cross_S} ({total_share_bp}/10000) "
        f"sum_floor_S={total_saving_floor_S} exact_sum_floor_S={exact_sum_floor_S} total_ms={total_ms}",
        flush=True,
    )
    return {
        "cutoff": cutoff,
        "stages": results,
        "total_off_mb_hi_S": str(total_off_mb_S),
        "total_cross_unit_hi_S": str(total_cross_S),
        "total_cross_share_bp": total_share_bp,
        "sum_saving_floor_S": str(total_saving_floor_S),
        "sum_saving_exact_fraction": str(total_saving_frac),
        "sum_saving_exact_floor_S": str(exact_sum_floor_S),
        "total_elapsed_ms": total_ms,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cutoff", type=int, default=30_000_000)
    parser.add_argument("--out", type=str, default=str(OUT_DIR / "w30_s3_results.json"))
    args = parser.parse_args()

    scope = load_w28b01_patched()
    rho_path = BASE_ROOT / "redteam_w28" / "prior_w21" / "w17audit" / "deliver" / "rho_table.json"
    rho = {(v["A"], v["B"]): F(v["rho_exact"]) for v in json.loads(rho_path.read_text())["buckets"].values()}

    refs_30m = load_reference_30m()
    refs_100m = load_reference_100m()

    res = run_cutoff(args.cutoff, scope, rho, refs_30m, refs_100m)

    # Compare against 5M pilot from w29_s7_results.json
    w29 = json.loads((BASE_ROOT / "wave29_bundle/scripts/w29_s7_results.json").read_text())
    pilot_5m_sum_floor = int(w29["sum_5m_saving_floor_S"])
    pilot_5m_exact_floor = int(w29["sum_5m_saving_exact_floor_S"])
    delta_vs_5m_sum_floor = int(res["sum_saving_floor_S"]) - pilot_5m_sum_floor
    delta_vs_5m_exact_floor = int(res["sum_saving_exact_floor_S"]) - pilot_5m_exact_floor

    out = {
        "task": "W30-S3 Heavy-16 Lower Transverse Geometry Scaling (Track 2)",
        "arithmetic": "exact int / fractions.Fraction (zero float literals, python3 -B -O safe)",
        "model": "restored Model B caps (NO DP1), true row-support {5,7} single D=20/17",
        "delta": str(DELTA),
        "D_cap": str(D_CAP),
        "scale_S": str(S),
        "separation_note": "Strictly separate from factorial/ mixed-depth savings; DO NOT add without unified coefficient derivation.",
        "pilot_5m_ref": {
            "sum_5m_saving_floor_S": str(pilot_5m_sum_floor),
            "sum_5m_saving_exact_floor_S": str(pilot_5m_exact_floor),
            "source": "wave29_bundle/scripts/w29_s7_results.json",
        },
        "delta_vs_5m": {
            "sum_floor_S_diff": str(delta_vs_5m_sum_floor),
            "exact_sum_floor_S_diff": str(delta_vs_5m_exact_floor),
        },
        "run": res,
    }
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
