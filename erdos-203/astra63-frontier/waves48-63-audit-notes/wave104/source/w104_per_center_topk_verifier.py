#!/usr/bin/env python3
"""Wave 104 Track 1: Per-Center Top-K Residual Verifier & Universal K_max Engine Wrapper."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

GRID_I = 40
GRID_J = 50
GRID_N = GRID_I * GRID_J


def compile_or_locate_engine(engine_arg: str | None, tmp_dir: Path) -> Tuple[Path, bool]:
    if engine_arg:
        p = Path(engine_arg)
        if p.is_file() and os.access(p, os.X_OK):
            return p, False
        raise RuntimeError(f"Engine binary not executable: {p}")
    here = Path(__file__).resolve().parent
    sibling_bin = here / "w104_per_center_topk_engine"
    if sibling_bin.is_file() and os.access(sibling_bin, os.X_OK):
        return sibling_bin, False
    cpp_src = here / "w104_per_center_topk_engine.cpp"
    if not cpp_src.is_file():
        raise RuntimeError(f"Missing C++ engine source: {cpp_src}")
    out_bin = tmp_dir / "w104_per_center_topk_engine"
    cmd = [
        "g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
        str(cpp_src), "-o", str(out_bin), "-lgmp",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Engine compile failed: {proc.stderr}")
    return out_bin, True


def run_engine(bin_path: Path, cfg_text: str) -> Dict[str, Any]:
    proc = subprocess.run(
        [str(bin_path)],
        input=cfg_text,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Engine failed (rc={proc.returncode}): {proc.stderr.strip()}")
    return json.loads(proc.stdout)


def format_list(name: str, vals: List[int]) -> str:
    return f"{name} {len(vals)} " + " ".join(str(x) for x in vals) + "\n"


def get_heavy_cands(bin_path: Path, base_pool: List[int], q_min: int, q_max: int) -> Dict[str, Any]:
    cfg = (
        f"grid {GRID_I} {GRID_J}\n"
        f"mode filter_heavy\n"
        f"sieve_range {q_min + 1} {q_max}\n"
        + format_list("base_pool", base_pool)
        + "END\n"
    )
    return run_engine(bin_path, cfg)


def run_at_center(
    bin_path: Path,
    base_pool: List[int],
    core_primes: List[int],
    center_r: List[int],
    fixed_q: List[int],
) -> Dict[str, Any]:
    cfg = (
        f"grid {GRID_I} {GRID_J}\n"
        f"mode at_center\n"
        + format_list("base_pool", base_pool)
        + format_list("core", core_primes)
        + format_list("center_r", center_r)
        + format_list("fixed_q", fixed_q)
        + "END\n"
    )
    return run_engine(bin_path, cfg)


def run_fixed_list(
    bin_path: Path,
    base_pool: List[int],
    core_primes: List[int],
    fixed_q: List[int],
) -> Dict[str, Any]:
    cfg = (
        f"grid {GRID_I} {GRID_J}\n"
        f"mode fixed_list\n"
        + format_list("base_pool", base_pool)
        + format_list("core", core_primes)
        + format_list("fixed_q", fixed_q)
        + "END\n"
    )
    return run_engine(bin_path, cfg)


def run_sweep_topk(
    bin_path: Path,
    base_pool: List[int],
    core_primes: List[int],
    cand_pool: List[int],
    k_min: int,
    k_max: int,
) -> Dict[str, Any]:
    cfg = (
        f"grid {GRID_I} {GRID_J}\n"
        f"mode sweep_topk\n"
        f"k_range {k_min} {k_max}\n"
        + format_list("base_pool", base_pool)
        + format_list("core", core_primes)
        + format_list("cand_pool", cand_pool)
        + "END\n"
    )
    return run_engine(bin_path, cfg)


def extract_k_max_univ(sweep_out: Dict[str, Any], n: int) -> Tuple[int, int, int]:
    best_k = -1
    best_b = -1
    first_fail_b = -1
    for row in sweep_out["results"]:
        k_val = int(row["K"])
        b_val = int(row["B"])
        if b_val < n:
            best_k = k_val
            best_b = b_val
        elif first_fail_b < 0:
            first_fail_b = b_val
    return best_k, best_b, first_fail_b


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Wave 104 Per-Center Top-K Residual Verifier")
    parser.add_argument("--fixtures", default=None, help="Path to w104_track1_fixtures.json")
    parser.add_argument("--engine", default=None, help="Optional path to compiled w104_per_center_topk_engine binary")
    parser.add_argument("--out", default=None, help="Optional output JSON report path")
    args = parser.parse_args(argv)

    here = Path(__file__).resolve().parent
    fixtures_path = Path(args.fixtures) if args.fixtures else (here / "w104_track1_fixtures.json")
    fixtures = json.loads(fixtures_path.read_text(encoding="utf-8"))
    pinned_pools = fixtures["pinned_pools"]
    hybrid_cases = fixtures["hybrid_cases"]
    ce = fixtures["codex_50_counterexample"]

    t0 = time.monotonic()
    with tempfile.TemporaryDirectory() as td:
        bin_path, compiled_fresh = compile_or_locate_engine(args.engine, Path(td))

        p_10004400 = pinned_pools[str(ce["L"])]["pool_primes"]
        c_10004400 = pinned_pools[str(ce["L"])]["core_primes"]
        heavy_10004400 = get_heavy_cands(bin_path, p_10004400, ce["q_min"], ce["q_cap"])
        prefix_50 = [int(x) for x in heavy_10004400["primes"][: ce["K"]]]

        at_center_prefix = run_at_center(bin_path, p_10004400, c_10004400, ce["center_residues"], prefix_50)
        at_center_alt = run_at_center(bin_path, p_10004400, c_10004400, ce["center_residues"], ce["alternative_Q"])
        fixed_prefix_50 = run_fixed_list(bin_path, p_10004400, c_10004400, prefix_50)
        fixed_alt_50 = run_fixed_list(bin_path, p_10004400, c_10004400, ce["alternative_Q"])

        ce_ok = (
            int(fixed_prefix_50["B"]) == int(ce["prefix_B"])
            and int(at_center_prefix["ext_sum"]) == int(ce["prefix_residual_sum"])
            and int(at_center_alt["ext_sum"]) == int(ce["alternative_residual_sum"])
            and int(at_center_alt["B"]) == int(ce["alternative_B_lower_bound"])
            and int(fixed_alt_50["B"]) >= int(ce["alternative_B_lower_bound"])
        )

        case_reports: List[Dict[str, Any]] = []
        all_fixed_match = True
        all_univ_le_prefix = True
        heavy_cache: Dict[Tuple[int, int, int], Dict[str, Any]] = {}

        for case in hybrid_cases:
            L = int(case["L"])
            q_min = int(case["q_min"])
            q_cap = int(case["q_cap"])
            trunc_pool = sorted(pinned_pools[str(L)]["pool_primes"])
            core = pinned_pools[str(L)]["core_primes"]
            full_pool = sorted(set(trunc_pool) | set(case["w101_omitted_primes"]))

            fixed_trunc = run_fixed_list(bin_path, trunc_pool, core, case["Q_ext_fixed"])
            fixed_full = run_fixed_list(bin_path, full_pool, core, case["Q_ext_fixed"])

            trunc_ok = int(fixed_trunc["B"]) == int(case["w103_truncated_coupled_B"])
            full_ok = int(fixed_full["B"]) == int(case["codex_full_pool_fixed_ext_bound"])
            if not (trunc_ok and full_ok):
                all_fixed_match = False

            key_trunc = (L, q_min, 0)
            if key_trunc not in heavy_cache:
                heavy_cache[key_trunc] = get_heavy_cands(bin_path, trunc_pool, q_min, q_cap)
            heavy_trunc = heavy_cache[key_trunc]

            key_full = (L, q_min, 1)
            if key_full not in heavy_cache:
                heavy_cache[key_full] = get_heavy_cands(bin_path, full_pool, q_min, q_cap)
            heavy_full = heavy_cache[key_full]

            k_hi = int(case["w103_prefix_K_max"]) + 5
            sweep_trunc = run_sweep_topk(bin_path, trunc_pool, core, heavy_trunc["primes"], 0, k_hi)
            sweep_full = run_sweep_topk(bin_path, full_pool, core, heavy_full["primes"], 0, k_hi)

            kmax_u_trunc, b_at_u_trunc, b_fail_trunc = extract_k_max_univ(sweep_trunc, GRID_N)
            kmax_u_full, b_at_u_full, b_fail_full = extract_k_max_univ(sweep_full, GRID_N)

            if kmax_u_trunc > int(case["w103_prefix_K_max"]) or kmax_u_full > kmax_u_trunc:
                all_univ_le_prefix = False

            case_reports.append({
                "L": L,
                "q_min": q_min,
                "q_cap": q_cap,
                "scope": "UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL",
                "truncated_pool_size": len(trunc_pool),
                "w101_omitted_count": len(case["w101_omitted_primes"]),
                "full_pool_size": len(full_pool),
                "heavy_cand_count_trunc": int(heavy_trunc["heavy_count"]),
                "heavy_cand_count_full": int(heavy_full["heavy_count"]),
                "fixed_K": int(case["fixed_K"]),
                "fixed_list_trunc_B": int(fixed_trunc["B"]),
                "expected_w103_trunc_B": int(case["w103_truncated_coupled_B"]),
                "fixed_list_full_B": int(fixed_full["B"]),
                "expected_codex_full_B": int(case["codex_full_pool_fixed_ext_bound"]),
                "fixed_list_match": bool(trunc_ok and full_ok),
                "w103_ranked_prefix_K_max": int(case["w103_prefix_K_max"]),
                "universal_K_max_trunc": kmax_u_trunc,
                "universal_B_at_K_max_trunc": b_at_u_trunc,
                "universal_B_at_K_max_plus1_trunc": b_fail_trunc,
                "universal_K_max_full_w101": kmax_u_full,
                "universal_B_at_K_max_full_w101": b_at_u_full,
                "universal_B_at_K_max_plus1_full_w101": b_fail_full,
                "prefix_vs_universal_gap_trunc": int(case["w103_prefix_K_max"]) - kmax_u_trunc,
                "prefix_vs_universal_gap_full": int(case["w103_prefix_K_max"]) - kmax_u_full,
            })

        elapsed = round(time.monotonic() - t0, 3)
        status_ok = bool(ce_ok and all_fixed_match and all_univ_le_prefix)
        report = {
            "wave": 104,
            "track": 1,
            "status": "PASS" if status_ok else "FAIL",
            "optimize_flag": int(sys.flags.optimize),
            "compiled_fresh": compiled_fresh,
            "grid": {"I": GRID_I, "J": GRID_J, "n": GRID_N},
            "scope": "UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL",
            "scope_disclaimer": (
                "All universal K_max^univ values hold for EVERY K-subset Q of primes in (q_min, 200000] \\ P_L. "
                "They are conditional on this finite candidate pool and do NOT establish a global cutoff-free "
                "obstruction without the complete heavy-prime set H(S) and an independent upper bound on K."
            ),
            "codex_50prime_counterexample": {
                "L": ce["L"],
                "q_min": ce["q_min"],
                "q_cap": ce["q_cap"],
                "K": ce["K"],
                "center_residues": ce["center_residues"],
                "prefix_50_B_global": int(fixed_prefix_50["B"]),
                "prefix_50_ext_at_center": int(at_center_prefix["ext_sum"]),
                "alternative_50_ext_at_center": int(at_center_alt["ext_sum"]),
                "alternative_50_B_at_center": int(at_center_alt["B"]),
                "alternative_50_B_global": int(fixed_alt_50["B"]),
                "reproduced_exact": ce_ok,
            },
            "cases": case_reports,
            "all_fixed_list_matched": all_fixed_match,
            "all_universal_le_prefix": all_univ_le_prefix,
            "elapsed_seconds": elapsed,
        }

    if args.out:
        Path(args.out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(report, indent=2))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
