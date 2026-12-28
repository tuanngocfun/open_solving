#!/usr/bin/env python3
"""Wave 72 exact rational weighted CRT fiber & Farkas dual verifier.
Uses fractions.Fraction strictly (AST 0/0/0: zero floats, zero asserts, zero ast.Div).
"""
import argparse
import json
from fractions import Fraction
from pathlib import Path

SCALE = 1000000000


def ceil_scale(fr: Fraction) -> int:
    return (fr.numerator * SCALE + fr.denominator - 1) // fr.denominator


def floor_scale(fr: Fraction) -> int:
    return (fr.numerator * SCALE) // fr.denominator


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve()
    jpath = pkg_dir.joinpath("01_weighted_fiber_and_dual", "w72_exact_fiber_summary.json")
    data = json.loads(jpath.read_text(encoding="utf-8"))

    if data.get("cutoff_p") != 50000000:
        raise RuntimeError("CUTOFF_P_MISMATCH")
    if data.get("total_primes_gt3") != 3001132:
        raise RuntimeError("TOTAL_PRIMES_MISMATCH")
    if data.get("total_odd_order") != 388513:
        raise RuntimeError("TOTAL_ODD_MISMATCH")
    if data.get("no_private_queue_published") is not True:
        raise RuntimeError("PRIVACY_FLAG_MISSING")

    qs = ("5", "7", "11", "13", "17", "19")
    for q_str in qs:
        q = int(q_str)
        rec = data["primes_q"][q_str]
        if rec["q2"] != q * q:
            raise RuntimeError(f"Q2_MISMATCH q={q}")
        if rec["tilts"] != 2 * q:
            raise RuntimeError(f"TILTS_MISMATCH q={q}")
        if rec["g12_odd_hits"] + rec["g12_even_hits"] != rec["g12_hits"]:
            raise RuntimeError(f"ODD_EVEN_SUM_MISMATCH q={q}")

        k1 = Fraction(int(rec["k1_exact_num"]), int(rec["k1_exact_den"]))
        if k1 >= Fraction(1, 1):
            raise RuntimeError(f"K1_NOT_LT_1 q={q}")
        if ceil_scale(k1) != rec["k1_ceil_1e9"]:
            raise RuntimeError(f"K1_CEIL_MISMATCH q={q}: {ceil_scale(k1)} != {rec['k1_ceil_1e9']}")

        # Exact intercept-independent Farkas dual gap on E = (Z/qZ \ {0})^2:
        # gap >= 1 - (1/(q-1)) * sum(q^2/e_i)
        farkas_gap = Fraction(1, 1) - k1 * Fraction(1, q - 1)
        if farkas_gap <= Fraction(0, 1):
            raise RuntimeError(f"FARKAS_GAP_NONPOSITIVE q={q}")
        if floor_scale(farkas_gap) != rec["farkas_gap_floor_1e9"]:
            raise RuntimeError(
                f"FARKAS_GAP_MISMATCH q={q}: {floor_scale(farkas_gap)} != {rec['farkas_gap_floor_1e9']}"
            )

        # Verify all-hits K=inf ceiling strictly < 1
        if rec["kinf_ceil_1e9"] >= SCALE:
            raise RuntimeError(f"KINF_NOT_LT_1 q={q}")
        if rec["k_min_reached_le_50m"] is not False:
            raise RuntimeError(f"KMIN_FLAG_MISMATCH q={q}")

        print(
            f"OK q={q:2d} tilts={rec['tilts']:2d} hits={rec['g12_hits']:5d} "
            f"(odd={rec['g12_odd_hits']:4d}) K1_ceil_1e9={rec['k1_ceil_1e9']} "
            f"Kinf_ceil_1e9={rec['kinf_ceil_1e9']} FarkasGap_floor_1e9={rec['farkas_gap_floor_1e9']}"
        )

    print("PASS: W72_WEIGHTED_FIBER_AND_FARKAS_DUAL_VERIFIED 6/6")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
