"""Portable audit wrapper for the C++17+GMP joint-order census and 5M engine."""

from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys
from typing import Any


EXPECTED_5M_CASES: tuple[dict[str, Any], ...] = (
    {"label": "Q<=100000", "population": 670, "singleton": 392, "H": 3895, "B": 3180},
    {"label": "Q<=500000", "population": 1170, "singleton": 877, "H": 4415, "B": 3700},
    {"label": "Q<=1000000", "population": 1424, "singleton": 1124, "H": 4678, "B": 3963},
    {"label": "Q<=2000000", "population": 1721, "singleton": 1419, "H": 4977, "B": 4262},
    {"label": "Q<=5000000", "population": 2190, "singleton": 1888, "H": 5446, "B": 4731},
    {"label": "ord<=100_L", "population": 24, "singleton": 0, "H": 2357, "B": 1759},
    {"label": "ord<=200_L", "population": 43, "singleton": 0, "H": 2669, "B": 2008},
)

EXPECTED_GLOBAL_CAPS: dict[int, dict[str, int]] = {
    100: {"primes": 29, "H": 2580, "B": 1896},
    200: {"primes": 59, "H": 3058, "B": 2277},
}


def fraction_to_decimal_str(frac: Fraction, digits: int = 18) -> str:
    """Format an exact Fraction as a fixed-precision decimal string."""
    getcontext().prec = max(32, digits + 10)
    val = Decimal(frac.numerator) / Decimal(frac.denominator)
    return f"{val:.{digits}f}"


def compute_density_metrics(primes: list[dict[str, Any]], cap: int) -> dict[str, Any]:
    """Compute exact sum(1/e_p) and sum(1/p) for all primes with e_p <= cap."""
    selected = [row for row in primes if int(row["e"]) <= cap]
    sum_inv_e = sum((Fraction(1, int(row["e"])) for row in selected), Fraction(0, 1))
    sum_inv_p = sum((Fraction(1, int(row["p"])) for row in selected), Fraction(0, 1))
    return {
        "prime_count": len(selected),
        "sum_inv_e_exact": f"{sum_inv_e.numerator}/{sum_inv_e.denominator}",
        "sum_inv_e_dec": fraction_to_decimal_str(sum_inv_e, 15),
        "sum_inv_p_exact": f"{sum_inv_p.numerator}/{sum_inv_p.denominator}",
        "sum_inv_p_dec": fraction_to_decimal_str(sum_inv_p, 15),
        "density_ratio_e_over_p": fraction_to_decimal_str(
            sum_inv_e / sum_inv_p if sum_inv_p != 0 else Fraction(0, 1), 6
        ),
    }


def verify_reconciliation(engine_data: dict[str, Any]) -> None:
    """Verify exact 5M cutoff reconciliation and global order caps."""
    rec_cases = engine_data["reconciliation_5m"]["cases"]
    if len(rec_cases) != len(EXPECTED_5M_CASES):
        raise RuntimeError(
            f"Expected {len(EXPECTED_5M_CASES)} 5M cases, got {len(rec_cases)}"
        )
    for got, exp in zip(rec_cases, EXPECTED_5M_CASES):
        for key in ("label", "population", "singleton", "H", "B"):
            if got[key] != exp[key]:
                raise RuntimeError(
                    f"Mismatch in {exp['label']} field {key}: got={got[key]} exp={exp[key]}"
                )

    census = engine_data["global_census"]
    if not census.get("all_products_and_orders_verified", False):
        raise RuntimeError("Global census product/order verification failed")

    snapshots_by_m = {int(row["M"]): row for row in census["snapshots"]}
    for cap, exp in EXPECTED_GLOBAL_CAPS.items():
        if cap not in snapshots_by_m:
            raise RuntimeError(f"Missing global snapshot for M={cap}")
        snap = snapshots_by_m[cap]
        g1 = snap["grid_1x1_2000"]
        if snap["primes"] != exp["primes"] or g1["H"] != exp["H"] or g1["B"] != exp["B"]:
            raise RuntimeError(
                f"Global cap mismatch at M={cap}: got primes={snap['primes']} "
                f"H={g1['H']} B={g1['B']} expected={exp}"
            )


def verify_reference_global_json(
    ref_path: Path, primes: list[dict[str, Any]]
) -> dict[str, Any]:
    """Compare global prime sets at M=100 and M=200 against reference JSON."""
    ref_data = json.loads(ref_path.read_text(encoding="utf-8"))
    checks: dict[str, Any] = {}
    for cap_str in ("100", "200"):
        cap = int(cap_str)
        got_pool = sorted(int(row["p"]) for row in primes if int(row["e"]) <= cap)
        exp_pool = ref_data[cap_str]["pool"]
        checks[cap_str] = {
            "count": len(got_pool),
            "exact_pool_match": got_pool == exp_pool,
        }
        if got_pool != exp_pool:
            raise RuntimeError(f"Global prime pool mismatch vs reference at M={cap}")
    return checks


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Run and verify the C++17+GMP joint-order census and 5M cutoff engine."
    )
    parser.add_argument(
        "--engine",
        type=Path,
        default=script_dir / "w105_joint_order_engine",
        help="Path to the compiled C++17+GMP engine binary.",
    )
    parser.add_argument(
        "--tsv",
        type=Path,
        default=None,
        help="Optional 5M pool TSV path for cross-verification.",
    )
    parser.add_argument(
        "--ref-global-order",
        type=Path,
        default=None,
        help="Optional reference global_order_cap.json for pool equality check.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=script_dir / "track6_joint_order_report.json",
        help="Output JSON report path.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not args.engine.is_file():
        raise FileNotFoundError(f"Engine binary not found: {args.engine}")

    cmd = [str(args.engine)]
    if args.tsv is not None and args.tsv.is_file():
        cmd.extend(["--tsv", str(args.tsv)])

    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    engine_data = json.loads(proc.stdout)

    verify_reconciliation(engine_data)

    primes = engine_data["global_census"]["primes"]
    ref_check: dict[str, Any] | None = None
    if args.ref_global_order is not None:
        if not args.ref_global_order.is_file():
            raise FileNotFoundError(
                f"Reference global-order JSON not found: {args.ref_global_order}"
            )
        ref_check = verify_reference_global_json(args.ref_global_order, primes)

    snapshots_enriched: list[dict[str, Any]] = []
    for snap in engine_data["global_census"]["snapshots"]:
        cap = int(snap["M"])
        density = compute_density_metrics(primes, cap)
        enriched = dict(snap)
        enriched["density"] = density
        snapshots_enriched.append(enriched)

    m_crit_g1 = int(engine_data["global_census"]["M_crit_grid_1x1_2000"])
    m_crit_40 = int(engine_data["global_census"]["M_crit_40x50"])
    bracket_density = {
        str(m): compute_density_metrics(primes, m)
        for m in sorted({m_crit_g1 - 1, m_crit_g1, m_crit_40 - 1, m_crit_40})
        if m >= 1
    }

    report: dict[str, Any] = {
        "schema_version": "w105-track6-joint-order-v1",
        "python_flags": {"optimize": sys.flags.optimize, "dont_write_bytecode": sys.flags.dont_write_bytecode},
        "engine_timing_sec": engine_data["timing_sec"],
        "tsv_verification": engine_data["tsv_verification"],
        "reference_global_order_check": ref_check,
        "reconciliation_5m": engine_data["reconciliation_5m"],
        "global_census_summary": {
            "max_order": engine_data["global_census"]["max_order"],
            "total_primes": engine_data["global_census"]["total_primes"],
            "all_products_and_orders_verified": engine_data["global_census"][
                "all_products_and_orders_verified"
            ],
            "center_states_grid1": engine_data["global_census"]["center_states_grid1"],
            "center_states_40x50": engine_data["global_census"]["center_states_40x50"],
            "M_crit_grid_1x1_2000": m_crit_g1,
            "M_crit_40x50": m_crit_40,
            "m_crit_bracket_grid1": engine_data["global_census"]["m_crit_bracket_grid1"],
            "m_crit_bracket_40x50": engine_data["global_census"]["m_crit_bracket_40x50"],
            "m_crit_density": bracket_density,
            "snapshots": snapshots_enriched,
        },
        "global_primes_le_300": primes,
        "verification_status": "PASS",
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"PASS | total={engine_data['timing_sec']['total']:.3f}s | "
        f"5m={engine_data['timing_sec']['reconciliation_5m']:.3f}s | "
        f"B_1M=3963 B_5M=4731 | "
        f"M_crit(grid1)={m_crit_g1} M_crit(40x50)={m_crit_40} | "
        f"primes(<=300)={len(primes)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
