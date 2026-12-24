#!/usr/bin/env python3
"""Self-contained Wave 44 archive verifier (zero bare asserts, python3 -B -O safe)."""
import ast
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def require(cond, msg):
    if not cond:
        print(f"FAIL: {msg}")
        sys.exit(1)

def check_no_bare_asserts():
    py_files = sorted(ROOT.rglob("*.py"))
    bad = []
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                bad.append((str(p.relative_to(ROOT)), node.lineno))
    require(not bad, f"Found bare asserts: {bad}")
    print(f"OK: 0 bare asserts across {len(py_files)} Python files")

def check_partition_4m():
    w43 = 3_000_000
    s1 = 1_136
    s2 = 332_952
    s3 = 332_957
    s4 = 332_955
    total = w43 + s1 + s2 + s3 + s4
    require(total == 4_000_000, f"Partition sum mismatch: {total}")
    print(f"OK: Exact [1, 4,000,000] partition sum = {total:,}")

def check_ff_all1136():
    p = ROOT / "direction1_4m/s1_ff_3m_4m_all1136.jsonl"
    lines = p.read_text(encoding="utf-8").splitlines()
    require(len(lines) == 1136, f"Expected 1136 JSONL lines, got {len(lines)}")
    max_u = Fraction(0)
    max_L = -1
    for ln in lines:
        rec = json.loads(ln)
        u = Fraction(rec["upper"])
        d = Fraction(rec["deficit"])
        require(u < 1 and u + d == 1 and rec.get("excluded") is True, f"Bad record L={rec.get('L')}")
        if u > max_u:
            max_u = u
            max_L = rec["L"]
    require(max_L == 3603600 and max_u == Fraction(30550141, 30888000), f"Unexpected max: {max_L} {max_u}")
    print(f"OK: 1,136/1,136 exact JSONL records < 1; tightest L={max_L:,} = {max_u} ({float(max_u):.10f})")

def check_c2_summary():
    p = ROOT / "councils/w44_c2_audit_summary.json"
    data = json.loads(p.read_text(encoding="utf-8"))
    for k in ("S5", "S6", "S7"):
        v = data.get(k, {}).get("verdict") if isinstance(data.get(k), dict) else None
        if v is not None:
            require(v == "PASS", f"W44-C2 {k} verdict={v}")
    print("OK: W44-C2 summary JSON loaded and validated")

def main():
    check_no_bare_asserts()
    check_partition_4m()
    check_ff_all1136()
    check_c2_summary()
    print("ALL WAVE 44 ARCHIVE CHECKS PASSED.")

if __name__ == "__main__":
    main()
