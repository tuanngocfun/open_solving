#!/usr/bin/env python3
"""Pure-integer S=10^24 verifier for Wave 32 Master Tiered Ledger."""
from __future__ import annotations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

def main():
    d = json.loads((HERE / "wave32_tiered_ledger.json").read_text(encoding="utf-8"))
    # 1. Verify q=101..131 discrepancy resolution
    qdisc = d["q101_131_discrepancy_resolved"]
    s7 = sum(int(x) for x in qdisc["row_floors_S"])
    assert s7 == int(qdisc["w32_s3_exact_sum_S"])
    assert int(qdisc["retired_w31_role4_typo_S"]) - s7 == int(qdisc["exact_diff_S"]) == 399997

    # 2. Verify exact tier transitions
    t = d["tiers"]
    p0, g0 = int(t[0]["prefix_S"]), int(t[0]["global_S"])
    p1a, g1a = p0 + int(t[1]["delta_prefix_S"]), g0 + int(t[1]["delta_global_S"])
    assert (p1a, g1a) == (int(t[1]["prefix_S"]), int(t[1]["global_S"]))
    p1b, g1b = p1a + int(t[2]["delta_prefix_from_1a_S"]), g1a + int(t[2]["delta_global_from_1a_S"])
    assert (p1b, g1b) == (int(t[2]["prefix_S"]), int(t[2]["global_S"]))
    p2, g2 = p1b + int(t[3]["delta_prefix_from_1b_S"]), g1b + int(t[3]["delta_global_from_1b_S"])
    assert (p2, g2) == (int(t[3]["prefix_S"]), int(t[3]["global_S"]))
    p3, g3 = p2 + int(t[4]["delta_prefix_from_2_S"]), g2 + int(t[4]["delta_global_from_2_S"])
    assert (p3, g3) == (int(t[4]["prefix_S"]), int(t[4]["global_S"]))

    print(f"Tier 1a: prefix={p1a} global={g1a}")
    print(f"Tier 1b: prefix={p1b} global={g1b}")
    print(f"Tier 2 : prefix={p2} global={g2}")
    print(f"Tier 3 : prefix={p3} global={g3}")
    print("VERIFY_WAVE32_MASTER_LEDGER: PASS")

if __name__ == "__main__":
    main()
