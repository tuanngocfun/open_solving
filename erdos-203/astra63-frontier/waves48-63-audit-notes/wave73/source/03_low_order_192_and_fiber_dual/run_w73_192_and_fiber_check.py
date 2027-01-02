#!/usr/bin/env python3
"""Wave 73 live 192-order exact GCD certificate replay + remediated fiber/dual checker.
Pins verify_low_order.py & low_order_certificate.json before live execution.
Enforces strict schema/monotonicity checks (fixing Wave 72 Stage-3 weakness).
AST 0/0/0 compliant.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

SCALE = 1000000000
BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")
VERIFY_LOW_ORDER_PIN = (
    "wave72/review/tail/verify_low_order.py",
    "60f05e7bdf9d3ed19b7870453bb8180c228456557b3f2eff2d3baeea1f26884e",
)
CERT_JSON_PIN = (
    "wave72/review/tail/low_order_certificate.json",
    "175f0087d175b63138d2f715924dc36c6583a7f51f0a91804493e09bcd7106eb",
)


def ceil_scale(fr: Fraction) -> int:
    return (fr.numerator * SCALE + fr.denominator - 1) // fr.denominator


def floor_scale(fr: Fraction) -> int:
    return (fr.numerator * SCALE) // fr.denominator


def check_pin(base: Path, rel: str, expected: str) -> Path:
    fp = base.joinpath(*rel.split("/"))
    raw = fp.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise RuntimeError(f"PIN_MISMATCH: {rel}")
    return fp


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve()
    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)

    # 1. Live replay of pinned 192-order exact GCD certificate
    vscript = check_pin(base, *VERIFY_LOW_ORDER_PIN)
    check_pin(base, *CERT_JSON_PIN)
    res = subprocess.run(
        [sys.executable, "-B", "-O", str(vscript)],
        cwd=str(vscript.parent),
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0 or "PASS all 192 exact gcd factorizations" not in res.stdout:
        raise RuntimeError(f"LOW_ORDER_192_REPLAY_FAIL rc={res.returncode}")
    print("OK LIVE_192_ORDER_CERT: PASS all 192 exact gcd factorizations")

    # 2. Strict schema, monotonicity, exact Fraction, and both K=1 & K=inf dual gap checks
    jpath = pkg_dir.joinpath("03_low_order_192_and_fiber_dual", "w73_fiber_and_192_summary.json")
    data = json.loads(jpath.read_text(encoding="utf-8"))
    hit_sum = 0
    for q_str in ("5", "7", "11", "13", "17", "19"):
        q = int(q_str)
        r = data["primes_q"][q_str]
        hit_sum += r["g12_hits"]
        if r["g12_odd_hits"] + r["g12_even_hits"] != r["g12_hits"]:
            raise RuntimeError(f"ODD_EVEN_SUM_FAIL q={q}")
        if not (0 <= r["k1_ceil_1e9"] <= r["kinf_floor_1e9"] <= r["kinf_ceil_1e9"] < SCALE):
            raise RuntimeError(f"K1_KINF_RANGE_FAIL q={q}")
        if r["kinf_ceil_1e9"] - r["kinf_floor_1e9"] > 1:
            raise RuntimeError(f"KINF_INTERVAL_TOO_WIDE q={q}")
        if not (0 <= r["odd_floor_1e9"] <= r["odd_ceil_1e9"] <= r["kinf_ceil_1e9"]):
            raise RuntimeError(f"ODD_RANGE_FAIL q={q}")
        if r["odd_ceil_1e9"] - r["odd_floor_1e9"] > 1:
            raise RuntimeError(f"ODD_INTERVAL_TOO_WIDE q={q}")

        k1 = Fraction(int(r["k1_exact_num"]), int(r["k1_exact_den"]))
        if ceil_scale(k1) != r["k1_ceil_1e9"]:
            raise RuntimeError(f"K1_CEIL_MISMATCH q={q}")
        k1_gap = Fraction(1, 1) - k1 * Fraction(1, q - 1)
        if floor_scale(k1_gap) != r["k1_farkas_gap_floor_1e9"]:
            raise RuntimeError(f"K1_FARKAS_MISMATCH q={q}")

        # Conservative all-hits K=inf Farkas dual lower floor from kinf_ceil_1e9
        kinf_upper = Fraction(r["kinf_ceil_1e9"], SCALE)
        kinf_gap_lb = Fraction(1, 1) - kinf_upper * Fraction(1, q - 1)
        if floor_scale(kinf_gap_lb) != r["kinf_farkas_gap_lower_floor_1e9"]:
            raise RuntimeError(
                f"KINF_FARKAS_MISMATCH q={q}: {floor_scale(kinf_gap_lb)} != {r['kinf_farkas_gap_lower_floor_1e9']}"
            )

        b192 = Fraction(r["cert192_g12_bound_num"], r["cert192_g12_bound_den"])
        if b192 >= Fraction(1, 1):
            raise RuntimeError(f"CERT192_NOT_LT_1 q={q}")
        if r["cert192_kmin_dual_peeled"] < r["cert192_kmin_dual"]:
            raise RuntimeError(f"CERT192_PEEL_REGRESSION q={q}")

        print(
            f"OK FIBER_192 q={q:2d} odd=[{r['odd_floor_1e9']},{r['odd_ceil_1e9']}] "
            f"gap_K1={r['k1_farkas_gap_floor_1e9']} gap_Kinf={r['kinf_farkas_gap_lower_floor_1e9']} "
            f"cert192={b192} Kmin={r['cert192_kmin_dual']}->{r['cert192_kmin_dual_peeled']}"
        )

    if hit_sum != data["total_g12_hits"] or hit_sum != 75249:
        raise RuntimeError(f"HIT_SUM_MISMATCH {hit_sum}")
    print("PASS: W73_192_ORDER_AND_FIBER_DUAL_VERIFIED 6/6")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
