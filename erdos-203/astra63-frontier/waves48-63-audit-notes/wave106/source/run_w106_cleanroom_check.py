import hashlib
import json
import subprocess
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parent

SCRIPTS = [
    "track1_mod36_pivot/w106_transverse_pivot_and_anchors.py",
    "track2_h3_balanced/w106_h3_balanced_resultant.py",
    "track4_h3_moments/w106_h3_symbolic_det_check.py",
    "track5_h3_reciprocal_bridge/w106_h3_reciprocal_countermodel.py",
    "track6_multi_pivot/w106_multi_pivot_23_239.py",
    "track7_census35000/w106_census_density_audit.py",
    "track9_redteam/w106_order_gate_int_guard_test.py",
]


def check_static_hygiene():
    py_files = sorted(ROOT.rglob("*.py"))
    issues = []
    for p in py_files:
        text = p.read_text(encoding="utf-8")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", SyntaxWarning)
            compile(text, str(p), "exec")
            for w in caught:
                issues.append(f"SyntaxWarning:{p.relative_to(ROOT)}:{w.message}")
        for idx, line in enumerate(text.splitlines(), 1):
            stripped = line.strip()
            if stripped.startswith("assert ") or stripped == "assert":
                issues.append(f"Assert:{p.relative_to(ROOT)}:{idx}")
            if stripped == "except:" or stripped.startswith("except: "):
                issues.append(f"BareExcept:{p.relative_to(ROOT)}:{idx}")
    pycache = list(ROOT.rglob("__pycache__"))
    if pycache:
        issues.append(f"PycachePresent:{len(pycache)}")
    if issues:
        raise RuntimeError(f"Static hygiene failed: {issues}")
    return len(py_files)


def check_manifest():
    mpath = ROOT / "MANIFEST_SHA256.json"
    if not mpath.exists():
        return {"status": "SKIPPED_PRE_MANIFEST"}
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    actual = {}
    for p in sorted(ROOT.rglob("*")):
        if p.is_file():
            rel = p.relative_to(ROOT).as_posix()
            if rel in ("MANIFEST_SHA256.json", "MANIFEST_SHA256.txt"):
                continue
            actual[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    if actual != manifest:
        raise RuntimeError("MANIFEST_SHA256.json bijection/hash mismatch")
    return {"status": "PASS", "verified_files": len(actual)}


def main():
    py_count = check_static_hygiene()
    results = {}
    for rel in SCRIPTS:
        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / rel)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Script failed: {rel}\nSTDERR: {proc.stderr}")
        results[rel] = json.loads(proc.stdout)
    manifest_res = check_manifest()
    print(json.dumps({
        "status": "ALL_PASS",
        "python_files_audited": py_count,
        "scripts_passed": len(SCRIPTS),
        "manifest": manifest_res,
        "results": results,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
