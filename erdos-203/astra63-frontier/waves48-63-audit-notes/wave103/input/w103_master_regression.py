#!/usr/bin/env python3
"""Wave 103 Portable Clean-Room Master Regression Harness.

Zero assert statements, zero bare excepts, zero hardcoded absolute paths,
and exact -B / -BO child-flag propagation across every subprocess.
"""

from __future__ import annotations

import argparse
import ast
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any


FORBIDDEN_PREFIXES = ("/" + "tmp/", "/" + "working_dir/")
FORBIDDEN_PRIMALITY_TOKENS = ("is_probable_" + "prime", "mpz_probab_" + "prime_p", "random." + "randrange")


def child_python_flags() -> list[str]:
    return ["-BO"] if not __debug__ else ["-B"]


def run_cmd(cmd: list[str], cwd: Path) -> dict[str, Any]:
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = round(time.perf_counter() - t0, 3)
    return {
        "cmd": cmd,
        "rc": proc.returncode,
        "elapsed_s": elapsed,
        "stdout_tail": proc.stdout[-500:],
        "stderr_tail": proc.stderr[-500:],
    }


def static_code_hygiene_audit(pkg_dir: Path) -> dict[str, Any]:
    py_files = sorted(pkg_dir.glob("*.py"))
    asserts = 0
    bare_excepts = 0
    hardcoded_hits: list[str] = []
    prob_hits: list[str] = []
    for pyf in py_files:
        src = pyf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=pyf.name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                asserts += 1
            elif isinstance(node, ast.ExceptHandler) and node.type is None:
                bare_excepts += 1
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                for bad in FORBIDDEN_PREFIXES:
                    if bad in node.value:
                        hardcoded_hits.append(f"{pyf.name}:{getattr(node, 'lineno', 0)}")
        for tok in FORBIDDEN_PRIMALITY_TOKENS:
            if tok in src:
                prob_hits.append(f"{pyf.name}:{tok}")
    pycache_dirs = [str(p.relative_to(pkg_dir)) for p in pkg_dir.rglob("__pycache__")]
    ok = (
        asserts == 0
        and bare_excepts == 0
        and not hardcoded_hits
        and not prob_hits
        and not pycache_dirs
    )
    return {
        "ok": ok,
        "py_file_count": len(py_files),
        "assert_count": asserts,
        "bare_except_count": bare_excepts,
        "hardcoded_path_hits": hardcoded_hits,
        "forbidden_primality_hits": prob_hits,
        "pycache_dirs": pycache_dirs,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 103 clean-room master regression.")
    parser.add_argument("--pkg-dir", default="", help="Package directory (default: script directory).")
    parser.add_argument("--out", default="", help="Optional JSON report output path.")
    args = parser.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve() if args.pkg_dir else Path(__file__).resolve().parent
    flags = child_python_flags()
    t_start = time.perf_counter()

    steps: dict[str, Any] = {}
    all_ok = True

    hygiene = static_code_hygiene_audit(pkg_dir)
    steps["static_hygiene"] = hygiene
    if not hygiene["ok"]:
        all_ok = False

    with tempfile.TemporaryDirectory(prefix="w103_cleanroom_") as tmp_str:
        build_dir = Path(tmp_str)

        # 1. Compile all 4 C++17+GMP sources with -Wall -Wextra -Werror
        cpp_targets = [
            ("w103_exact_gcd_verifier.cpp", "w103_exact_gcd_verifier", ["-lgmp"]),
            ("w103_fast_fan_engine.cpp", "w103_fast_fan_engine", ["-lgmp"]),
            ("w103_ge1200_sieve_fan.cpp", "w103_ge1200_sieve_fan", ["-lgmp"]),
            ("w103_hybrid_coupled_gmp.cpp", "w103_hybrid_coupled_gmp", ["-lgmpxx", "-lgmp"]),
        ]
        compile_results: dict[str, Any] = {}
        for src_name, bin_name, libs in cpp_targets:
            bin_path = build_dir / bin_name
            cmd = [
                "g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
                str(pkg_dir / src_name), "-o", str(bin_path),
            ] + libs
            res = run_cmd(cmd, pkg_dir)
            compile_results[bin_name] = {"rc": res["rc"], "elapsed_s": res["elapsed_s"], "stderr": res["stderr_tail"]}
            if res["rc"] != 0:
                all_ok = False
        steps["cpp_compile"] = compile_results

        # 2. Gate v3 dual-mode parity (C++ AND real pure-Python fibre recomputation)
        gate_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_hardened_verifier_v3.py"),
            "--mode", "dual",
            str(pkg_dir / "w103_gate_v3_positive_fixture.json"),
            "--gcd-bin", str(build_dir / "w103_exact_gcd_verifier"),
            "--fan-bin", str(build_dir / "w103_fast_fan_engine"),
        ]
        res_gate = run_cmd(gate_cmd, pkg_dir)
        steps["gate_v3_dual_3rows"] = {"rc": res_gate["rc"], "elapsed_s": res_gate["elapsed_s"]}
        if res_gate["rc"] != 0:
            all_ok = False

        # 3. Track 2: Cutoff-Free Finite-Difference Heavy-Fibre Tail Bound
        fd_out = build_dir / "fd_tail.json"
        fd_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_finite_diff_tail_bound.py"),
            "--n-values", "36,64,100,144",
            "--out", str(fd_out),
        ]
        res_fd = run_cmd(fd_cmd, pkg_dir)
        steps["finite_diff_tail_bound"] = {"rc": res_fd["rc"], "elapsed_s": res_fd["elapsed_s"]}
        if res_fd["rc"] != 0:
            all_ok = False

        # 4. Track 4: Issue #4 H3 All-k Full Determinant (1-eps) & Singular Loci
        allk_out = build_dir / "allk.json"
        allk_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_h3_allk_singular_closure.py"),
            "--out", str(allk_out),
        ]
        res_allk = run_cmd(allk_cmd, pkg_dir)
        steps["h3_allk_singular_closure"] = {"rc": res_allk["rc"], "elapsed_s": res_allk["elapsed_s"]}
        if res_allk["rc"] != 0:
            all_ok = False

        # 5. Track 5: Issue #4 H3 All-48 Portable Engine (P0-1/2/3 + Row 1 & Row 4 smoke)
        h48_out = build_dir / "h48_smoke.json"
        h48_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_h3_all48_repaired_engine.py"),
            "--indices", "1,4",
            "--out", str(h48_out),
        ]
        res_h48 = run_cmd(h48_cmd, pkg_dir)
        steps["h3_all48_engine_smoke"] = {"rc": res_h48["rc"], "elapsed_s": res_h48["elapsed_s"]}
        if res_h48["rc"] != 0:
            all_ok = False

        # 6. Track 6: Issue #4 H3 Algebra-to-Actual-Prime Transfer (p <= 10,000)
        pt_out = build_dir / "prime_transfer.json"
        pt_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_h3_actual_prime_transfer.py"),
            "--out", str(pt_out),
        ]
        res_pt = run_cmd(pt_cmd, pkg_dir)
        steps["h3_actual_prime_transfer"] = {"rc": res_pt["rc"], "elapsed_s": res_pt["elapsed_s"]}
        if res_pt["rc"] != 0:
            all_ok = False

        # 7. Track 9: Provenance v7 Full-Package Inventory Authentication
        prov_out = build_dir / "prov_v7.json"
        prov_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_provenance_manifest_v7.py"),
            "--pkg-dir", str(pkg_dir),
            "--out", str(prov_out),
        ]
        res_prov = run_cmd(prov_cmd, pkg_dir)
        steps["provenance_v7_full_inventory"] = {"rc": res_prov["rc"], "elapsed_s": res_prov["elapsed_s"]}
        if res_prov["rc"] != 0:
            all_ok = False

        # 8. Track 10: Red-Team Gate v3 (10/10 Live Mutations MUT-57..MUT-66)
        rt_cmd = [
            sys.executable, *flags,
            str(pkg_dir / "w103_redteam_gate_v3.py"),
        ]
        res_rt = run_cmd(rt_cmd, pkg_dir)
        steps["redteam_gate_v3_10muts"] = {"rc": res_rt["rc"], "elapsed_s": res_rt["elapsed_s"]}
        if res_rt["rc"] != 0:
            all_ok = False

    report = {
        "schema": "w103_master_regression_v1",
        "status": "PASS" if all_ok else "FAIL",
        "optimize_flag": int(not __debug__),
        "child_python_flags": flags,
        "total_elapsed_s": round(time.perf_counter() - t_start, 3),
        "steps": steps,
    }
    payload = json.dumps(report, indent=2) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(payload, encoding="utf-8")
    else:
        print(payload, end="")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
