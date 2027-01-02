#!/usr/bin/env python3
"""Wave 104 Master Clean-Room Regression Harness.

Runs all 10 Wave 104 tracks end-to-end inside a clean-room package directory,
propagating exact -B / -BO interpreter flags to every child process, verifying:
- AST & hygiene (0 asserts, 0 bare excepts, 0 hardcoded temporary/workspace paths,
  0 SyntaxWarnings, 0 __pycache__ dirs, UTF-8 no-BOM, LF-only).
- Track 1: Per-Center Top-K Residual C++17+GMP + Python verifier.
- Track 2: 40x50 3,910/3,910 exact heavy-prime factorization & 1,260-case oracle.
- Track 3: 5M ultra_hp19 B=4,731 vs 1M B=3,963 reconciliation & K-bound audit.
- Track 4: H3 original reciprocal A/B model audit.
- Track 5: H3 25/83 consistent slope-singular r=1 higher-step audit.
- Track 6: H3 fail-closed Row-32 engine v2 (positive + fail-closed negative test).
- Track 7: Lean 4.19.0 W104TopKResidual.lean static & theorem hygiene audit.
- Track 8: Gate v3.1 full 32/32 W102 dual-mode C++/Python parity.
- Track 9: Provenance Manifest v8 (9-checkpoint lineage + MANIFEST_SHA256.json).
- Track 10: Red-Team Gate v4 (10/10 live mutations MUT-67..MUT-76).
"""

from __future__ import annotations

import argparse
import ast
import json
import re
import subprocess
import sys
import tempfile
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List


def child_py_cmd() -> List[str]:
    flag = "-BO" if sys.flags.optimize >= 1 else "-B"
    return [sys.executable, flag]


def run_cmd(cmd: List[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, check=False)


def audit_hygiene(pkg_dir: Path) -> Dict[str, Any]:
    bad_a = "/" + "tmp/"
    bad_b = "/" + "working_dir/"
    py_files = sorted(pkg_dir.glob("*.py"))
    asserts = 0
    bare_excepts = 0
    bad_paths = 0
    syntax_warnings = 0
    bom_files: List[str] = []
    crlf_files: List[str] = []
    bad_path_hits: List[str] = []

    for f in sorted(pkg_dir.iterdir()):
        if not f.is_file():
            continue
        raw = f.read_bytes()
        if raw.startswith(b"\xef\xbb\xbf"):
            bom_files.append(f.name)
        if b"\r\n" in raw:
            crlf_files.append(f.name)

    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", SyntaxWarning)
            tree = ast.parse(src, filename=pf.name)
            syntax_warnings += sum(1 for w in caught if issubclass(w.category, SyntaxWarning))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                asserts += 1
            elif isinstance(node, ast.ExceptHandler) and node.type is None:
                bare_excepts += 1
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                if bad_a in node.value or bad_b in node.value:
                    bad_paths += 1
                    bad_path_hits.append(f"{pf.name}:{getattr(node, 'lineno', 0)}")

    pycaches = [str(p.relative_to(pkg_dir)) for p in pkg_dir.rglob("__pycache__")]
    ok = (
        asserts == 0
        and bare_excepts == 0
        and bad_paths == 0
        and syntax_warnings == 0
        and not bom_files
        and not crlf_files
        and not pycaches
    )
    return {
        "ok": ok,
        "py_file_count": len(py_files),
        "asserts": asserts,
        "bare_excepts": bare_excepts,
        "bad_paths": bad_paths,
        "bad_path_hits": bad_path_hits,
        "syntax_warnings": syntax_warnings,
        "bom_files": bom_files,
        "crlf_files": crlf_files,
        "pycache_dirs": pycaches,
    }


def strip_lean_comments(src: str) -> str:
    # Remove nested /- ... -/ block comments, then -- line comments
    out: List[str] = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if src[i : i + 2] == "/-":
            depth += 1
            i += 2
        elif depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
        elif depth == 0 and src[i : i + 2] == "--":
            nl = src.find("\n", i)
            if nl < 0:
                break
            out.append("\n")
            i = nl + 1
        elif depth == 0:
            out.append(src[i])
            i += 1
        else:
            if src[i] == "\n":
                out.append("\n")
            i += 1
    return "".join(out)


def audit_lean_file(lean_path: Path) -> Dict[str, Any]:
    src = lean_path.read_text(encoding="utf-8")
    stripped = strip_lean_comments(src)
    forbidden = ["sorry", "axiom", "native_decide", "import Mathlib"]
    hits = []
    for tok in forbidden:
        pat = r"\b" + re.escape(tok) + r"\b" if " " not in tok else re.escape(tok)
        if re.search(pat, stripped):
            hits.append(tok)
    required = [
        "set_option maxRecDepth 10000",
        "fan_upper_bound_sound",
        "erdos203_no_covering_L60_exact",
        "sumTopK",
        "sum_sublist_le_sumTopK",
        "topk_residual_bound_sound",
        "erdos203_no_covering_L12_plus_top2",
    ]
    missing = [tok for tok in required if tok not in stripped]
    return {
        "ok": (not hits and not missing),
        "line_count": len(src.splitlines()),
        "forbidden_hits": hits,
        "missing_required": missing,
    }


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Wave 104 Master Clean-Room Regression")
    parser.add_argument("--pkg-dir", default=None, help="Package directory (default: directory of this script)")
    parser.add_argument("--out", default=None, help="Optional output JSON report path")
    args = parser.parse_args(argv)

    pkg_dir = Path(args.pkg_dir).resolve() if args.pkg_dir else Path(__file__).resolve().parent
    t0 = time.monotonic()
    py = child_py_cmd()
    checks: Dict[str, Any] = {}

    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)

        # 0. Hygiene
        checks["hygiene"] = audit_hygiene(pkg_dir)

        # 1. Track 1: Per-Center Top-K Residual C++17+GMP + Python
        t1_out = tdir / "t1.json"
        p1 = run_cmd(py + ["w104_per_center_topk_verifier.py", "--out", str(t1_out)], pkg_dir)
        t1_data = json.loads(t1_out.read_text(encoding="utf-8")) if t1_out.is_file() else {}
        checks["track1_per_center_topk"] = {
            "ok": p1.returncode == 0 and t1_data.get("status") == "PASS" and t1_data.get("codex_50prime_counterexample", {}).get("reproduced_exact") is True,
            "rc": p1.returncode,
            "all_fixed_list_matched": t1_data.get("all_fixed_list_matched"),
            "universal_K_max_full_w101": [c.get("universal_K_max_full_w101") for c in t1_data.get("cases", [])],
        }

        # 2. Track 2: 40x50 Exact Heavy-Prime Set H(40x50)
        t2_out = tdir / "t2.json"
        p2 = run_cmd(py + ["w104_diff40x50_heavy_primes.py", "--out", str(t2_out)], pkg_dir)
        t2_data = json.loads(t2_out.read_text(encoding="utf-8")) if t2_out.is_file() else {}
        tg = t2_data.get("target_grid", {})
        checks["track2_diff40x50_heavy_primes"] = {
            "ok": p2.returncode == 0 and tg.get("completely_factored_classes") == 3910 and tg.get("unfactored_classes") == 0 and tg.get("certified_total_heavy_primes") == 5170,
            "rc": p2.returncode,
            "completely_factored_classes": tg.get("completely_factored_classes"),
            "certified_total_heavy_primes": tg.get("certified_total_heavy_primes"),
            "unfactored_classes": tg.get("unfactored_classes"),
        }

        # 3. Track 3: 5M B=4731 Reconciliation & Independent K-Bound
        t3_out = tdir / "t3.json"
        p3 = run_cmd(py + ["w104_kbound_and_5m_audit.py", "--tsv", "w103_ultra_hp19_pool_5m.tsv", "--out", str(t3_out)], pkg_dir)
        t3_data = json.loads(t3_out.read_text(encoding="utf-8")) if t3_out.is_file() else {}
        d15 = t3_data.get("delta_1m_to_5m", {})
        b_1m = d15.get("B_1m")
        b_5m = d15.get("B_5m")
        checks["track3_kbound_5m"] = {
            "ok": p3.returncode == 0 and b_1m == 3963 and b_5m == 4731,
            "rc": p3.returncode,
            "B_1M": b_1m,
            "B_5M": b_5m,
        }

        # 4. Track 4: H3 Original Reciprocal A/B Audit
        t4_out = tdir / "t4.json"
        p4 = run_cmd(py + ["w104_h3_reciprocal_ab_audit.py", "--out", str(t4_out)], pkg_dir)
        checks["track4_h3_reciprocal_ab"] = {
            "ok": p4.returncode == 0 and t4_out.is_file(),
            "rc": p4.returncode,
        }

        # 5. Track 5: H3 25/83 Consistent Slope-Singular Audit
        t5_out = tdir / "t5.json"
        p5 = run_cmd(py + ["w104_h3_slope_singular_25.py", "--out", str(t5_out)], pkg_dir)
        t5_data = json.loads(t5_out.read_text(encoding="utf-8")) if t5_out.is_file() else {}
        checks["track5_h3_slope_singular_25"] = {
            "ok": p5.returncode == 0 and t5_data.get("status") == "PASS",
            "rc": p5.returncode,
        }

        # 6. Track 6: H3 Fail-Closed Row-32 Engine v2 (positive + fail-closed negative)
        t6_pos = run_cmd(
            py + ["w104_h3_all48_failclosed_v2.py", "--indices", "1,4,32,48", "--pinned-support", "w104_h3_pinned_support_48.json", "--out", str(tdir / "t6_pos.json")],
            pkg_dir,
        )
        t6_neg = run_cmd(
            py + ["w104_h3_all48_failclosed_v2.py", "--indices", "32", "--no-external-factor", "--out", str(tdir / "t6_neg.json")],
            pkg_dir,
        )
        neg_text = (t6_neg.stdout or "") + (t6_neg.stderr or "")
        checks["track6_h3_failclosed_v2"] = {
            "ok": t6_pos.returncode == 0 and t6_neg.returncode == 1 and "W104_H3_ERR_UNFACTORED_COFACTOR" in neg_text,
            "pos_rc": t6_pos.returncode,
            "neg_rc": t6_neg.returncode,
            "neg_error_detected": "W104_H3_ERR_UNFACTORED_COFACTOR" in neg_text,
        }

        # 7. Track 7: Lean 4.19.0 W104TopKResidual.lean Static Audit
        checks["track7_lean4_static"] = audit_lean_file(pkg_dir / "W104TopKResidual.lean")

        # 8. Track 8: Gate v3.1 Dual-Mode C++/Python on ALL 32/32 W102 Certificates
        gcd_bin = tdir / "w103_exact_gcd_verifier"
        fan_bin = tdir / "w103_fast_fan_engine"
        c_gcd = run_cmd(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "w103_exact_gcd_verifier.cpp", "-o", str(gcd_bin), "-lgmp"], pkg_dir)
        c_fan = run_cmd(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "w103_fast_fan_engine.cpp", "-o", str(fan_bin), "-lgmp"], pkg_dir)
        if c_gcd.returncode == 0 and c_fan.returncode == 0:
            p8 = run_cmd(
                py + [
                    "w104_hardened_verifier_v3_1.py",
                    "--mode", "dual",
                    "--gcd-bin", str(gcd_bin),
                    "--fan-bin", str(fan_bin),
                    "w102_beyond_ge100_hard_certificates.json",
                ],
                pkg_dir,
            )
            t8_data = json.loads(p8.stdout) if p8.stdout.strip().startswith("{") else {}
            checks["track8_gate_v3_1_dual_32"] = {
                "ok": p8.returncode == 0 and t8_data.get("status") == "PASS" and t8_data.get("rows_verified") == 32 and t8_data.get("dual_parity_ok") is True,
                "rc": p8.returncode,
                "rows_verified": t8_data.get("rows_verified"),
                "dual_parity_ok": t8_data.get("dual_parity_ok"),
            }
        else:
            checks["track8_gate_v3_1_dual_32"] = {
                "ok": False,
                "compile_gcd_rc": c_gcd.returncode,
                "compile_fan_rc": c_fan.returncode,
            }

        # 9. Track 9: Provenance Manifest v8
        p9 = run_cmd(py + ["w104_provenance_manifest_v8.py", "--pkg-dir", str(pkg_dir)], pkg_dir)
        t9_data = json.loads(p9.stdout) if p9.stdout.strip().startswith("{") else {}
        checks["track9_provenance_v8"] = {
            "ok": p9.returncode == 0 and t9_data.get("valid") is True and t9_data.get("lineage_checkpoint_count") == 9,
            "rc": p9.returncode,
            "lineage_checkpoint_count": t9_data.get("lineage_checkpoint_count"),
            "authenticated_match_count": t9_data.get("authenticated_match_count"),
        }

        # 10. Track 10: Red-Team Gate v4 (MUT-67..MUT-76)
        p10 = run_cmd(py + ["w104_redteam_gate_v4.py"], pkg_dir)
        t10_data = json.loads(p10.stdout) if p10.stdout.strip().startswith("{") else {}
        checks["track10_redteam_v4"] = {
            "ok": p10.returncode == 0 and t10_data.get("all_pass") is True and t10_data.get("killed") == 10 and t10_data.get("unique_codes") == 10,
            "rc": p10.returncode,
            "killed": t10_data.get("killed"),
            "unique_codes": t10_data.get("unique_codes"),
        }

    # Final pycache check after all runs
    post_pycaches = [str(p.relative_to(pkg_dir)) for p in pkg_dir.rglob("__pycache__")]
    checks["post_run_no_pycache"] = {"ok": len(post_pycaches) == 0, "pycache_dirs": post_pycaches}

    all_ok = all(bool(v.get("ok")) for v in checks.values())
    summary = {
        "wave": 104,
        "status": "PASS" if all_ok else "FAIL",
        "optimize_flag": int(sys.flags.optimize),
        "child_flag": "-BO" if sys.flags.optimize >= 1 else "-B",
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "checks": checks,
    }
    if args.out:
        Path(args.out).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(summary, indent=2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
