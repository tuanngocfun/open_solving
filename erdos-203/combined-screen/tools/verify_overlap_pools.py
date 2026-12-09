"""Standalone stdlib exact-rational verifier for product-measure overlap bounds
on OrderCap_20000_complete, Smooth_41_le100000, and Smooth_43_le100000 from
combined_screen_results.json (both the 479-survivor subset and all survivors).

All three pools pass the four baseline tests in combined_screen_report.md.
This script independently verifies (using ONLY the Python standard library):
  1. The 479-prime survivor subset from order_cap_10000_data.json satisfies every
     Lemma 4 peeling threshold internally, and yields < 1 overlap bounds for
     Smooth_41_le100000 and OrderCap_20000_complete.
  2. Using all surviving rows in overlap_full_survivors_data.json, verifies internal
     peeling thresholds, exact W_peel match, and full-survivor {2, 3} | {>= 5} bounds:
     - OrderCap_20000_complete (950 survivors):  < 1 (excluded)
     - Smooth_41_le100000     (1,855 survivors): < 1 (excluded)
     - Smooth_43_le100000     (2,040 survivors): > 1 (overlap test inconclusive; excluded by verify_smooth_43_exclusion.py)
"""
from __future__ import annotations

import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
RESULTS_PATH = HERE / "data" / "combined_screen_results.json"
CAP10K_PATH = HERE.parent / "binomial-hybrids" / "data" / "order_cap_10000_data.json"
FULL_SURV_PATH = HERE / "data" / "overlap_full_survivors_data.json"


def min_peel_j(r: int) -> int:
    if r == 2:
        return 5
    if r == 3:
        return 3
    return 1


def weight_under_strat(row: dict, strat: dict[int, tuple], rem_rs: set[int]) -> Fraction:
    w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
    if w == 0:
        return Fraction(0)
    for r_str, slope in row["odd_slopes"].items():
        r = int(r_str)
        if r not in rem_rs:
            continue
        kind, kset, s0 = strat[r]
        if row["p"] in kset:
            return Fraction(0)
        if kind == "1line" and tuple(slope) == s0:
            w *= Fraction(r, r - 1)
        elif kind == "2line":
            w *= Fraction(r, r - 1)
    return w


def main() -> None:
    results = {r["name"]: r for r in json.loads(RESULTS_PATH.read_text())["results"]}
    cap10k = json.loads(CAP10K_PATH.read_text())

    # 1. Reconstruct the 479 survivors of order_cap_10000_data.json and check internal peeling thresholds
    surv479 = list(cap10k["rows"])
    for rnd in cap10k["peel_rounds"]:
        by_r = {r: j for r, j, _ in rnd}
        surv479 = [
            row
            for row in surv479
            if not any(int(rs) in by_r and b >= by_r[int(rs)] for rs, b in row["fd"].items())
        ]
    assert len(surv479) == 479
    by_p = {row["p"]: row for row in surv479}

    rpcnt: Counter[tuple[int, int]] = Counter()
    for row in surv479:
        for r_str, b in row["fd"].items():
            r = int(r_str)
            for j in range(min_peel_j(r), b + 1):
                rpcnt[(r, j)] += 1
    for (r, j), count in rpcnt.items():
        assert count >= r, f"Subset failed internal threshold at ({r}, {j}): {count} < {r}"
    print(f"Verified 479-prime survivor subset meets all {len(rpcnt)} internal peeling thresholds (count >= r).")

    for pool_name in ("Smooth_41_le100000", "OrderCap_20000_complete"):
        info = results[pool_name]
        assert info["pass"]["ALL"] is True
        orig = Fraction(info["W_peel"]["num"], info["W_peel"]["den"])
        rem_rs = set(info["peel_meta"]["rem_rs"])
        assert {5, 7, 11, 13, 17, 19, 23, 29, 31}.issubset(rem_rs)
        strat = {
            int(k): (v[0], v[1], tuple(v[2]) if v[2] else None)
            for k, v in info["peel_meta"]["strat"].items()
        }

        print(f"\n=== {pool_name} ===")
        print(f"  Original W_peel (combined_screen.py): {orig} ({float(orig):.10f}) [passes all four baseline tests]")

        w71 = weight_under_strat(by_p[71], strat, rem_rs)
        assert by_p[71]["e"] == 35 and w71 == Fraction(1, 35)

        if pool_name == "Smooth_41_le100000":
            s_4 = sum((weight_under_strat(by_p[p], strat, rem_rs) for p in (13, 37, 97)), Fraction(0))
            assert s_4 == Fraction(1, 6)
            corr_4 = w71 * s_4
            bound_4 = orig - corr_4
            assert corr_4 == Fraction(1, 210)
            assert bound_4 == Fraction(8535627662903444657, 8537331916713600000) and bound_4 < 1
            print(f"  Overlap 1 (p=71 [w=1/35] vs {{13,37,97}} [S=1/6]):")
            print(f"    correction = -{corr_4} -> bound = {bound_4} ({float(bound_4):.10f} < 1)")
        else:
            cop35 = [
                (row["p"], weight_under_strat(row, strat, rem_rs))
                for row in surv479
                if math.gcd(row["e"], 35) == 1
            ]
            pos_cop35 = [(p, w) for p, w in cop35 if w > 0]
            s_cop35 = sum((w for _, w in pos_cop35), Fraction(0))
            corr_35 = w71 * s_cop35
            bound_35 = orig - corr_35
            assert len(pos_cop35) == 163
            assert s_cop35 == Fraction(12066617, 26611200)
            assert corr_35 == Fraction(12066617, 931392000)
            assert bound_35 == Fraction(402478236463843, 402763705344000) and bound_35 < 1
            print(f"  Overlap 1 (p=71 [w=1/35] vs 163 primes with orders coprime to 35 [S={s_cop35}]):")
            print(f"    correction = -{corr_35} -> bound = {bound_35} ({float(bound_35):.10f} < 1)")

        # Full {2, 3} | {>= 5} bipartition on the 479-survivor subset
        s_a = sum(
            (weight_under_strat(row, strat, rem_rs) for row in surv479 if not row["odd_slopes"]),
            Fraction(0),
        )
        s_b = sum(
            (
                weight_under_strat(row, strat, rem_rs)
                for row in surv479
                if row["e"] % 2 != 0 and row["e"] % 3 != 0
            ),
            Fraction(0),
        )
        assert s_a < 1 and s_b < 1
        corr_ab = s_a * s_b
        bound_ab = orig - corr_ab
        assert bound_ab < 1
        print(f"  Overlap 2 ({{2,3}} [S_A={s_a}] | {{>=5}} [S_B={s_b}] on 479-survivor subset):")
        print(f"    correction = -{corr_ab} -> bound = {bound_ab} ({float(bound_ab):.10f} < 1)")

    # 3. Full-survivor {2, 3} | {>= 5} bipartition across ALL survivors of 20k, 41-smooth, and 43-smooth
    full_data = json.loads(FULL_SURV_PATH.read_text())
    full_by_p = {row["p"]: row for row in full_data["rows"]}
    expected_full_bounds = {
        "OrderCap_20000_complete": Fraction(318215458446739162241, 320148814103838720000),
        "Smooth_41_le100000": Fraction(116490010424109735795953, 118020076416648806400000),
        "Smooth_43_le100000": Fraction(119190184411356185140903, 118020076416648806400000),
    }

    print("\n=== Full-Survivor {2,3} | {>=5} Overlap Checks ===")
    for pool_name, exp_bound in expected_full_bounds.items():
        info = results[pool_name]
        orig = Fraction(info["W_peel"]["num"], info["W_peel"]["den"])
        rem_rs = set(info["peel_meta"]["rem_rs"])
        strat = {
            int(k): (v[0], v[1], tuple(v[2]) if v[2] else None)
            for k, v in info["peel_meta"]["strat"].items()
        }
        pool_surv = [full_by_p[p] for p in full_data["pool_survivors"][pool_name]]
        assert len(pool_surv) == info["peel_meta"]["surviving_count"]

        full_cnt: Counter[tuple[int, int]] = Counter()
        for row in pool_surv:
            for r_str, b in row["fd"].items():
                r = int(r_str)
                for j in range(min_peel_j(r), b + 1):
                    full_cnt[(r, j)] += 1
        for (r, j), count in full_cnt.items():
            assert count >= r, f"{pool_name} failed internal peeling threshold at ({r}, {j}): {count} < {r}"

        tot_w = sum((weight_under_strat(row, strat, rem_rs) for row in pool_surv), Fraction(0))
        assert tot_w == orig

        s_a_full = sum(
            (weight_under_strat(row, strat, rem_rs) for row in pool_surv if not row["odd_slopes"]),
            Fraction(0),
        )
        s_b_full = sum(
            (
                weight_under_strat(row, strat, rem_rs)
                for row in pool_surv
                if row["e"] % 2 != 0 and row["e"] % 3 != 0
            ),
            Fraction(0),
        )
        assert s_a_full < 1 and s_b_full < 1
        bound_full = orig - s_a_full * s_b_full
        assert bound_full == exp_bound
        verdict = (
            "EXCLUDED (< 1)"
            if bound_full < 1
            else "Overlap test inconclusive (>= 1); see verify_smooth_43_exclusion.py"
        )
        print(f"  {pool_name} ({len(pool_surv)} survivors):")
        print(f"    W_peel = {orig} ({float(orig):.10f})")
        print(f"    S_A = {s_a_full} ({float(s_a_full):.10f}), S_B = {s_b_full} ({float(s_b_full):.10f})")
        print(f"    overlap bound = {bound_full} ({float(bound_full):.10f}) -> {verdict}")


if __name__ == "__main__":
    main()
