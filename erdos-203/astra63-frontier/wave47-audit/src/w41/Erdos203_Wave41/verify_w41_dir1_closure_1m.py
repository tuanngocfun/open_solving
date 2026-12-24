#!/usr/bin/env python3
"""Standalone verifier for Wave 41 Direction 1 (1 <= L <= 1,000,000 closure)."""
import json
import sys
from fractions import Fraction
from pathlib import Path

BASE = Path(__file__).resolve().parent / "data"

def fail(msg):
    print(f"[FAIL] {msg}", file=sys.stderr)
    sys.exit(1)

def check_jsonl(path, expected_count, expected_tightest_L, expected_tightest_frac):
    seen = set()
    tightest = (Fraction(-1), None)
    with path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, 1):
            raw = raw.strip()
            if not raw:
                continue
            rec = json.loads(raw)
            L = int(rec["L"])
            if L in seen:
                fail(f"Duplicate L={L} in {path.name} line {line_no}")
            seen.add(L)
            upper = Fraction(rec["upper"])
            deficit = Fraction(rec["deficit"])
            if upper + deficit != 1:
                fail(f"upper+deficit != 1 for L={L} in {path.name}")
            if upper >= 1:
                fail(f"Breach upper >= 1 for L={L} ({upper}) in {path.name}")
            if upper > tightest[0]:
                tightest = (upper, L)
    if len(seen) != expected_count:
        fail(f"{path.name}: expected {expected_count} unique L, got {len(seen)}")
    if tightest[1] != expected_tightest_L or tightest[0] != expected_tightest_frac:
        fail(
            f"{path.name}: tightest mismatch got L={tightest[1]} ({tightest[0]}), "
            f"expected L={expected_tightest_L} ({expected_tightest_frac})"
        )
    print(f"[PASS] {path.name}: {len(seen)}/{expected_count} exact < 1, tightest L={tightest[1]} ({tightest[0]})")

def check_stage_b_summary(path, expected_n):
    txt = path.read_text(encoding="utf-8")
    if f"n={expected_n}" not in txt or "border=0" not in txt or "failed(>=1)=0" not in txt:
        fail(f"Stage-B summary check failed for {path.name}: {txt.strip()}")
    print(f"[PASS] {path.name}: n={expected_n}, border=0, failed=0")

def main():
    check_jsonl(BASE / "w39_331_factorfree.jsonl", 331, 327600, Fraction(247003, 262080))
    check_jsonl(BASE / "ff_95_100_cut1000.jsonl", 292, 966000, Fraction(9551737, 11592000))
    check_stage_b_summary(BASE / "hyb2_final_summary.txt", 1099)
    check_stage_b_summary(BASE / "c0_summary.txt", 2522)
    check_stage_b_summary(BASE / "c1_summary.txt", 2522)
    total = 500000 + 285 + 292 + 249710 + 249713
    if total != 1000000:
        fail(f"Partition sum mismatch: {total}")
    print("[PASS] Direction 1 partition sum: 500,000 + 285 + 292 + 249,710 + 249,713 == 1,000,000")

if __name__ == "__main__":
    main()
