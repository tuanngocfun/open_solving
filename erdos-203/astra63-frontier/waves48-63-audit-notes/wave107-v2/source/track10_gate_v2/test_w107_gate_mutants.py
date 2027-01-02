#!/usr/bin/env python3
"""Live 18-mutant verification harness against the ACTUAL run_w107_failclosed_gate.py."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

GATE_SCRIPT = Path(__file__).resolve().parent / "run_w107_failclosed_gate.py"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


CLEAN_PY_VERIFIER = """#!/usr/bin/env python3
import hashlib
import json
import math
import sys

def compute():
    num = sum(i * i for i in range(1, 13))
    den = 1000
    g = math.gcd(num, den)
    rat = f"{num // g}/{den // g}"
    digest = hashlib.sha256(f"w107:{num}:{den}:{rat}".encode("utf-8")).hexdigest()
    return {
        "schema": "w107_child_receipt_v1",
        "status": "PASS",
        "verifier_kind": "python",
        "optimize_flag": sys.flags.optimize,
        "witness_count": 12,
        "exact_rational": rat,
        "computed_sha256": digest,
        "proof_scope": "finite_fixture_verification",
        "strict_types_verified": True,
    }

def main():
    sys.stdout.write(json.dumps(compute(), sort_keys=True) + "\\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
"""

CLEAN_CPP_VERIFIER = """#include <iostream>
#include <numeric>
#include <string>

int main() {
    long long num = 0;
    for (long long i = 1; i <= 12; ++i) {
        num += i * i;
    }
    const long long den = 1000;
    const long long g = std::gcd(num, den);
    const std::string rat = std::to_string(num / g) + "/" + std::to_string(den / g);
    const std::string digest = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    std::cout << "{\\"schema\\":\\"w107_child_receipt_v1\\","
              << "\\"status\\":\\"PASS\\","
              << "\\"verifier_kind\\":\\"cpp\\","
              << "\\"optimize_flag\\":0,"
              << "\\"witness_count\\":12,"
              << "\\"exact_rational\\":\\"" << rat << "\\","
              << "\\"computed_sha256\\":\\"" << digest << "\\","
              << "\\"proof_scope\\":\\"finite_fixture_native\\","
              << "\\"strict_types_verified\\":true}\\n";
    return 0;
}
"""

CLEAN_LEAN_FILE = """-- Clean Lean 4 fixture (no sorry, admit, axiom, unsafe, partial)
theorem w107_fixture_add_comm (a b : Nat) : a + b = b + a := Nat.add_comm a b
"""

CLEAN_CERT_JSON = json.dumps(
    {
        "schema": "w107_certificate_v1",
        "witness_count": 12,
        "prime_limit": 50000,
        "orbit_count": 12,
        "anchor_count": 241,
        "exact_rational": "13/20",
        "stats": {"verified_rows": 12, "strict_int": True},
    },
    indent=2,
    sort_keys=True,
) + "\n"

CLEAN_README = "# Wave 107 Clean Fixture\n\nRealistic test fixture for live 18-mutant gate verification.\n"


def write_manifests(pkg_dir: Path) -> Tuple[str, str]:
    entries: Dict[str, str] = {}
    for fpath in sorted(pkg_dir.rglob("*")):
        if not fpath.is_file() or fpath.is_symlink():
            continue
        rel = fpath.relative_to(pkg_dir).as_posix()
        if rel in ("MANIFEST_SHA256.json", "MANIFEST_SHA256.txt"):
            continue
        entries[rel] = sha256_file(fpath)

    m_json_text = json.dumps({"schema": "w107_manifest_v1", "files": entries}, indent=2, sort_keys=True) + "\n"
    m_json_path = pkg_dir / "MANIFEST_SHA256.json"
    m_json_path.write_text(m_json_text, encoding="utf-8")

    m_txt_lines = [f"{digest}  {rel}" for rel, digest in sorted(entries.items())]
    m_txt_path = pkg_dir / "MANIFEST_SHA256.txt"
    m_txt_path.write_text("\n".join(m_txt_lines) + "\n", encoding="utf-8")

    return sha256_file(m_json_path), sha256_file(m_txt_path)


def build_zip_from_dir(pkg_dir: Path, zip_path: Path) -> None:
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fpath in sorted(pkg_dir.rglob("*")):
            if fpath.is_file() and not fpath.is_symlink():
                rel = fpath.relative_to(pkg_dir).as_posix()
                zf.write(fpath, arcname=rel)


def create_clean_fixture(base_dir: Path) -> Tuple[Path, Path, str, str]:
    pkg_dir = base_dir / "pkg"
    pkg_dir.mkdir(parents=True, exist_ok=True)
    (pkg_dir / "verify_sample.py").write_text(CLEAN_PY_VERIFIER, encoding="utf-8")
    (pkg_dir / "verify_native.cpp").write_text(CLEAN_CPP_VERIFIER, encoding="utf-8")
    (pkg_dir / "W107Sample.lean").write_text(CLEAN_LEAN_FILE, encoding="utf-8")
    (pkg_dir / "cert_sample.json").write_text(CLEAN_CERT_JSON, encoding="utf-8")
    (pkg_dir / "README.md").write_text(CLEAN_README, encoding="utf-8")
    m_json_sha, m_txt_sha = write_manifests(pkg_dir)
    zip_path = base_dir / "clean_bundle.zip"
    build_zip_from_dir(pkg_dir, zip_path)
    return pkg_dir, zip_path, m_json_sha, m_txt_sha


def invoke_gate(
    pkg_dir: Path,
    pin_sha: str,
    zip_path: Optional[Path] = None,
    dual_mode: bool = True,
    timeout: int = 15,
    require_lean: bool = False,
    txt_pin_sha: Optional[str] = None,
    python_flags: Optional[List[str]] = None,
) -> Tuple[int, Dict[str, Any]]:
    cmd = [sys.executable] + (python_flags or ["-B"]) + [
        str(GATE_SCRIPT),
        "--pkg-dir",
        str(pkg_dir),
        "--external-manifest-sha256",
        pin_sha,
        "--timeout",
        str(timeout),
    ]
    if txt_pin_sha is not None:
        cmd += ["--external-manifest-txt-sha256", txt_pin_sha]
    if zip_path is not None:
        cmd += ["--zip-path", str(zip_path)]
    if dual_mode:
        cmd.append("--dual-mode")
    if require_lean:
        cmd.append("--require-lean")

    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)
    try:
        payload = json.loads(proc.stdout)
    except ValueError:
        payload = {"raw_stdout": proc.stdout, "raw_stderr": proc.stderr}
    return proc.returncode, payload


def run_mutant(
    mid: str,
    desc: str,
    expected_rc: int,
    expected_err: str,
    mutator: Callable[[Path, Path, str, str], Dict[str, Any]],
) -> Dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix=f"w107_{mid}_") as td:
        base = Path(td)
        pkg_dir, zip_path, pin_sha, txt_pin = create_clean_fixture(base)
        opts = mutator(pkg_dir, zip_path, pin_sha, txt_pin)
        rc, payload = invoke_gate(
            pkg_dir=opts.get("pkg_dir", pkg_dir),
            pin_sha=opts.get("pin_sha", pin_sha),
            zip_path=opts.get("zip_path", zip_path),
            dual_mode=opts.get("dual_mode", True),
            timeout=opts.get("timeout", 15),
            require_lean=opts.get("require_lean", False),
            txt_pin_sha=opts.get("txt_pin_sha", txt_pin),
        )
        err_code = payload.get("error_code", "")
        detail = payload.get("detail", "")
        killed = (rc == expected_rc) and (err_code == expected_err)
        return {
            "id": mid,
            "description": desc,
            "expected_rc": expected_rc,
            "actual_rc": rc,
            "expected_error": expected_err,
            "actual_error": err_code,
            "detail": detail,
            "killed": killed,
        }


def build_mutants() -> List[Tuple[str, str, int, str, Callable[..., Dict[str, Any]]]]:
    def m1(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        (pkg / "MANIFEST_SHA256.json").unlink()
        return {"zip_path": None}

    def m2(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        mp = pkg / "MANIFEST_SHA256.json"
        mp.write_text("{}\n", encoding="utf-8")
        return {"pin_sha": sha256_file(mp), "zip_path": None}

    def m3(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        mp = pkg / "MANIFEST_SHA256.json"
        h = sha256_file(pkg / "README.md")
        raw = f'{{"README.md": "{h}", "README.md": "{h}"}}\n'
        mp.write_text(raw, encoding="utf-8")
        return {"pin_sha": sha256_file(mp), "zip_path": None}

    def m4(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        tp = pkg / "MANIFEST_SHA256.txt"
        lines = tp.read_text(encoding="utf-8").splitlines()
        lines.append(lines[0])
        tp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return {"txt_pin_sha": sha256_file(tp), "zip_path": None}

    def m5(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        (pkg / "README.md").write_text(CLEAN_README + "\nTampered!\n", encoding="utf-8")
        write_manifests(pkg)
        # Keep ORIGINAL external pin!
        return {"pin_sha": pin, "txt_pin_sha": None, "zip_path": None}

    def m6(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        (pkg / "README.md").write_text(CLEAN_README + "\nSilent flip\n", encoding="utf-8")
        return {"zip_path": None}

    def m7(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        (pkg / "extra_sneaky.py").write_text("x = 1\n", encoding="utf-8")
        return {"zip_path": None}

    def m8(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        os.symlink(pkg / "verify_sample.py", pkg / "evil_link.py")
        return {"zip_path": None}

    def m9(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        dup_zip = zp.parent / "dup_member.zip"
        with zipfile.ZipFile(dup_zip, "w") as zf:
            for fpath in sorted(pkg.rglob("*")):
                if fpath.is_file():
                    zf.write(fpath, arcname=fpath.relative_to(pkg).as_posix())
            zf.write(pkg / "README.md", arcname="README.md")
        return {"zip_path": dup_zip}

    def m10(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        trav_zip = zp.parent / "traversal.zip"
        with zipfile.ZipFile(trav_zip, "w") as zf:
            for fpath in sorted(pkg.rglob("*")):
                if fpath.is_file():
                    zf.write(fpath, arcname=fpath.relative_to(pkg).as_posix())
            zf.writestr("../escape.txt", "pwned")
        return {"zip_path": trav_zip}

    def m11(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        bad_zip = zp.parent / "pyc_symlink.zip"
        with zipfile.ZipFile(bad_zip, "w") as zf:
            for fpath in sorted(pkg.rglob("*")):
                if fpath.is_file():
                    zf.write(fpath, arcname=fpath.relative_to(pkg).as_posix())
            zf.writestr("__pycache__/verify_sample.cpython-311.pyc", b"\x00\x01\x02\x03")
            sym_info = zipfile.ZipInfo("sym_link.py")
            sym_info.create_system = 3
            sym_info.external_attr = (stat.S_IFLNK | 0o777) << 16
            zf.writestr(sym_info, "verify_sample.py")
        return {"zip_path": bad_zip}

    def m12(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        (pkg / "helper_bad.py").write_text("def f(x):\n    assert x > 0\n    return x\n", encoding="utf-8")
        new_pin, new_tpin = write_manifests(pkg)
        build_zip_from_dir(pkg, zp)
        return {"pin_sha": new_pin, "txt_pin_sha": new_tpin}

    def m13(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        cert = json.loads(CLEAN_CERT_JSON)
        cert["witness_count"] = True  # bool masquerading as int!
        (pkg / "cert_sample.json").write_text(json.dumps(cert, indent=2) + "\n", encoding="utf-8")
        new_pin, new_tpin = write_manifests(pkg)
        build_zip_from_dir(pkg, zp)
        return {"pin_sha": new_pin, "txt_pin_sha": new_tpin}

    def m14(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        # council_gate.md bug: float exponent 6e1 instead of int 60
        raw = CLEAN_CERT_JSON.replace('"anchor_count": 241', '"anchor_count": 6e1')
        (pkg / "cert_sample.json").write_text(raw, encoding="utf-8")
        new_pin, new_tpin = write_manifests(pkg)
        build_zip_from_dir(pkg, zp)
        return {"pin_sha": new_pin, "txt_pin_sha": new_tpin}

    def m15(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        bad_cpp = CLEAN_CPP_VERIFIER.replace(
            "int main() {",
            "int main() {\n    int unused_var = 42;",
        )
        (pkg / "verify_native.cpp").write_text(bad_cpp, encoding="utf-8")
        new_pin, new_tpin = write_manifests(pkg)
        build_zip_from_dir(pkg, zp)
        return {"pin_sha": new_pin, "txt_pin_sha": new_tpin}

    def m16(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        slow_py = "import time\ntime.sleep(5)\n"
        (pkg / "verify_sample.py").write_text(slow_py, encoding="utf-8")
        new_pin, new_tpin = write_manifests(pkg)
        build_zip_from_dir(pkg, zp)
        return {"pin_sha": new_pin, "txt_pin_sha": new_tpin, "timeout": 1}

    def m17(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        forged_py = 'import json\nprint(json.dumps({"status": "PASS"}))\n'
        (pkg / "verify_sample.py").write_text(forged_py, encoding="utf-8")
        new_pin, new_tpin = write_manifests(pkg)
        build_zip_from_dir(pkg, zp)
        return {"pin_sha": new_pin, "txt_pin_sha": new_tpin}

    def m18(pkg: Path, zp: Path, pin: str, tpin: str) -> Dict[str, Any]:
        return {"require_lean": True}

    return [
        ("M1", "Missing MANIFEST_SHA256.json", 11, "manifest_missing", m1),
        ("M2", "Empty MANIFEST_SHA256.json ({}) with matching pin", 11, "manifest_empty", m2),
        ("M3", "Duplicate JSON key in MANIFEST_SHA256.json", 12, "duplicate_json_key", m3),
        ("M4", "Duplicate line in MANIFEST_SHA256.txt", 12, "duplicate_manifest_txt_entry", m4),
        ("M5", "Tampered file + recomputed manifest vs pinned SHA-256", 13, "external_pin_mismatch", m5),
        ("M6", "Wrong file hash (manifest unchanged)", 14, "file_hash_mismatch", m6),
        ("M7", "Unmanifested extra file on disk (zero SKIPPED_*)", 14, "unmanifested_file", m7),
        ("M8", "Symlink inside --pkg-dir", 15, "symlink_detected", m8),
        ("M9", "Duplicate ZIP member name", 16, "zip_duplicate_member", m9),
        ("M10", "ZIP path traversal (../escape.txt)", 16, "zip_invalid_path", m10),
        ("M11", "ZIP __pycache__/*.pyc + symlink member", 16, "zip_forbidden_member", m11),
        ("M12", "Python AST hygiene: forbidden assert statement", 17, "ast_assert_forbidden", m12),
        ("M13", "Strict JSON int violation: bool true as int", 18, "strict_int_type_violation", m13),
        ("M14", "Strict JSON int violation: float exponent 6e1 (council_gate.md)", 18, "strict_int_type_violation", m14),
        ("M15", "C++ -O3 -std=c++17 -Wall -Wextra -Werror compile failure", 19, "cpp_compile_failed", m15),
        ("M16", "Child subprocess timeout (--timeout 1)", 21, "child_timeout", m16),
        ("M17", "Forged child JSON {\"status\":\"PASS\"} missing witness fields", 23, "forged_child_json_missing_fields", m17),
        ("M18", "--require-lean graceful fail-closed when lean binary absent", 24, "lean_toolchain_absent", m18),
    ]


def main() -> int:
    # 1. Clean Fixture dual-mode test under both -B and -BO gate invocations
    with tempfile.TemporaryDirectory(prefix="w107_clean_") as td:
        base = Path(td)
        pkg_dir, zip_path, pin_sha, txt_pin = create_clean_fixture(base)
        rc_b, rep_b = invoke_gate(pkg_dir, pin_sha, zip_path=zip_path, dual_mode=True, txt_pin_sha=txt_pin, python_flags=["-B"])
        rc_bo, rep_bo = invoke_gate(pkg_dir, pin_sha, zip_path=zip_path, dual_mode=True, txt_pin_sha=txt_pin, python_flags=["-BO"])

    norm_b = dict(rep_b)
    norm_bo = dict(rep_bo)
    opt_b = norm_b.pop("gate_optimize_flag", None)
    opt_bo = norm_bo.pop("gate_optimize_flag", None)
    clean_identical = (json.dumps(norm_b, sort_keys=True) == json.dumps(norm_bo, sort_keys=True))

    clean_pass = (
        rc_b == 0
        and rc_bo == 0
        and opt_b == 0
        and opt_bo == 1
        and clean_identical
        and rep_b.get("status") == "PASS"
    )

    # 2. All 18 live mutants
    mutant_results = [run_mutant(*spec) for spec in build_mutants()]
    killed_count = sum(1 for r in mutant_results if r["killed"])

    # 3. Bonus: self-check gate AST hygiene using its own function
    sys.path.insert(0, str(GATE_SCRIPT.parent))
    import run_w107_failclosed_gate as gate_mod

    self_ast_count = gate_mod.audit_python_ast_hygiene(GATE_SCRIPT.parent, [GATE_SCRIPT.name])

    summary = {
        "clean_fixture": {
            "pass": clean_pass,
            "rc_B": rc_b,
            "rc_BO": rc_bo,
            "gate_optimize_flag_B": opt_b,
            "gate_optimize_flag_BO": opt_bo,
            "byte_identical_normalized": clean_identical,
            "lean_status": rep_b.get("lean", {}).get("status"),
            "manifest_entry_count": rep_b.get("manifest_entry_count"),
            "zip_member_count": rep_b.get("zip_member_count"),
        },
        "self_ast_hygiene_checked": self_ast_count,
        "mutants_killed": killed_count,
        "mutants_total": len(mutant_results),
        "mutants": mutant_results,
    }
    sys.stdout.write(json.dumps(summary, indent=2) + "\n")
    if not clean_pass or killed_count != len(mutant_results):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
