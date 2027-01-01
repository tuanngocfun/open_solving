#!/usr/bin/env python3
"""Wave 101 Master Regression Suite (-B and -BO safe, zero assert statements)."""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path
from typing import List

PKG_DIR = Path(__file__).resolve().parent

FORBIDDEN_TOKENS = (
    "miller_rabin",
    "sympy.isprime",
    "is_probable_prime",
    "probable_prime",
)


class RegressionFailure(RuntimeError):
    """Raised when any regression check fails."""


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise RegressionFailure(msg)


def check_static_hygiene() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _require(len(py_files) >= 5, f"Expected >= 5 Python files, found {len(py_files)}")
    pycache = list(PKG_DIR.rglob("__pycache__"))
    _require(len(pycache) == 0, f"Found __pycache__ directories: {pycache}")

    for pf in py_files:
        raw = pf.read_bytes()
        _require(not raw.startswith(b"\xef\xbb\xbf"), f"UTF-8 BOM in {pf.name}")
        _require(b"\r\n" not in raw, f"CRLF line endings in {pf.name}")
        text = raw.decode("utf-8")

        with warnings.catch_warnings(record=True) as wlog:
            warnings.simplefilter("always", SyntaxWarning)
            tree = ast.parse(text, filename=str(pf))
        syntax_warns = [w for w in wlog if issubclass(w.category, SyntaxWarning)]
        _require(len(syntax_warns) == 0, f"SyntaxWarning in {pf.name}: {syntax_warns}")

        asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        bare_excepts = [
            n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None
        ]
        _require(len(asserts) == 0, f"AST assert found in {pf.name}: {len(asserts)}")
        _require(
            len(bare_excepts) == 0,
            f"Bare except found in {pf.name}: {len(bare_excepts)}",
        )

        # Skip self-definition of FORBIDDEN_TOKENS inside this regression script
        if pf.name != Path(__file__).name:
            low = text.lower()
            for tok in FORBIDDEN_TOKENS:
                _require(
                    tok not in low,
                    f"Forbidden probabilistic primality token {tok!r} in {pf.name}",
                )


def check_cpp_compilations(tmp_dir: Path) -> Path:
    gcd_cpp = PKG_DIR / "w101_ge100_gcd_tool.cpp"
    fan_cpp = PKG_DIR / "w101_fast_fan_optimizer.cpp"
    gcd_bin = tmp_dir / "w101_ge100_gcd_tool"
    fan_bin = tmp_dir / "w101_fast_fan_optimizer"

    for src, dst in ((gcd_cpp, gcd_bin), (fan_cpp, fan_bin)):
        proc = subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(src),
                "-o",
                str(dst),
                "-lgmp",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        _require(
            proc.returncode == 0,
            f"C++17+GMP compile failed for {src.name}: {proc.stderr}",
        )

    # Smoke test compiled GCD tool on L=65520
    proc = subprocess.run(
        [str(gcd_bin), "--period", "65520", "--json"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        proc = subprocess.run(
            [str(gcd_bin), "65520"],
            capture_output=True,
            text=True,
            check=False,
        )
    _require(proc.returncode == 0, f"GCD tool smoke test failed: {proc.stderr}")
    return fan_bin


def check_dual_python_cpp_parity(fan_bin: Path) -> None:
    certs_data = json.loads(
        (PKG_DIR / "w101_ge100_open397_certificates.json").read_text(encoding="utf-8")
    )
    certs = certs_data["certificates"]

    # Pick 20 critical periods: all width-3 (8), all missing-11 (8), plus endpoints & extrema
    by_L = {int(c["L"]): c for c in certs}
    picks = set()
    for c in certs:
        primes = [int(p) for p, _ in c["factors"]]
        if int(c["width"]) >= 3 or 11 not in primes:
            picks.add(int(c["L"]))
    picks.add(certs[0]["L"])
    picks.add(certs[-1]["L"])
    picks.add(int(max(certs, key=lambda x: int(x["max_prime"]))["L"]))
    picks.add(int(min(certs, key=lambda x: int(x["margin"]))["L"]))

    for period in sorted(picks):
        c = by_L[period]
        primes_csv = ",".join(str(p) for p, _ in c["factors"])
        center_csv = ",".join(str(x) for x in c["center"])
        proc = subprocess.run(
            [
                str(fan_bin),
                "--primes",
                primes_csv,
                "--center",
                center_csv,
                "--n",
                str(c["n"]),
                "--json",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        _require(proc.returncode == 0, f"C++ fan optimizer failed on L={period}: {proc.stderr}")
        out = json.loads(proc.stdout.strip())
        _require(
            out["H"] == c["H"]
            and out["B_direct"] == c["B_direct"]
            and out["min_cost_dp"] == c["min_cost_dp"]
            and out["parity_ok"] is True
            and out["certified"] is True,
            f"C++ parity mismatch on L={period}: {out} vs {c}",
        )


def check_submodules() -> None:
    # 1. Pure-Python verifier (all 397 factorizations + 8,426 primes + critical fan bounds)
    proc = subprocess.run(
        [sys.executable, "-B", str(PKG_DIR / "w101_ge100_verifier.py")],
        capture_output=True,
        text=True,
        check=False,
    )
    _require(proc.returncode == 0, f"w101_ge100_verifier failed: {proc.stderr}\n{proc.stdout}")

    # 2. Red-team 6 new Wave 101 mutations
    proc_rt = subprocess.run(
        [sys.executable, "-B", str(PKG_DIR / "w101_redteam_48_design.py")],
        capture_output=True,
        text=True,
        check=False,
    )
    _require(
        proc_rt.returncode == 0,
        f"w101_redteam_48_design failed: {proc_rt.stderr}\n{proc_rt.stdout}",
    )

    # 3. Primality certifier direct import & sanity check
    sys.path.insert(0, str(PKG_DIR))
    import w101_primality_cert as pc  # noqa: PLC0415

    pc.verify_prime(87433271521)
    rejected_561 = False
    try:
        pc.verify_prime(561)
    except pc.CertificateError:
        rejected_561 = True
    _require(rejected_561, "Carmichael 561 was not rejected")


def main() -> int:
    steps: List[str] = []
    check_static_hygiene()
    steps.append("static_hygiene_ast_0_0_0=PASS")

    with tempfile.TemporaryDirectory(prefix="w101_reg_") as td:
        fan_bin = check_cpp_compilations(Path(td))
        steps.append("cpp17_gmp_zero_warning_compile=PASS")
        check_dual_python_cpp_parity(fan_bin)
        steps.append("dual_cpp17_python_critical_parity=PASS")

    check_submodules()
    steps.append("verifier_397_and_redteam_and_primality=PASS")

    # Verify zero __pycache__ left behind
    _require(
        len(list(PKG_DIR.rglob("__pycache__"))) == 0,
        "Found __pycache__ after regression run",
    )
    print(json.dumps({"status": "PASS", "optimize_flag": sys.flags.optimize, "steps": steps}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
