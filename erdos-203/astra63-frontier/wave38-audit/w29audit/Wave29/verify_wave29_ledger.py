#!/usr/bin/env python3
"""Pure-integer, python3 -O-safe verifier for Wave 29 Master Ledger."""
import ast
import json
import pathlib
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError("VERIFICATION_FAILED: " + msg)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def check_ast_clean(path: pathlib.Path) -> None:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            raise RuntimeError(f"FLOAT_LITERAL_IN_AST: {path}:{node.lineno}")
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"BARE_ASSERT_IN_AST: {path}:{node.lineno}")


def reject_float(_val: str) -> None:
    raise RuntimeError("FLOAT_TOKEN_IN_JSON")


def main() -> int:
    here = pathlib.Path(__file__).resolve().parent
    check_ast_clean(pathlib.Path(__file__).resolve())

    ledger_path = here / "wave29_master_ledger.json"
    data = json.loads(ledger_path.read_text(encoding="utf-8"), parse_float=reject_float)
    S = int(data["scale_S"])
    require(S == 10 ** 24, "scale_S must equal 10^24")

    # 1. Verify prime bijection on [5, 15187)
    primes = [p for p in range(5, 15187) if is_prime(p)]
    require(len(primes) == 1770, f"expected 1770 primes, got {len(primes)}")

    covered = []
    w24_fin = 0
    w29_fin = 0
    for band in data["tier_d_wave29_same_law_ledger"]["bands"]:
        lo, hi = band["range"]
        band_primes = [p for p in primes if lo <= p <= hi]
        require(len(band_primes) == band["prime_count"], f"count mismatch in {band['id']}")
        covered.extend(band_primes)
        w24_fin += int(band["w24_S"])
        w29_fin += int(band["w29_S"])

    require(covered == primes, "band partition is not an exact bijection over [5, 15187)")

    # 2. Verify Tier B prefix arithmetic
    tb = data["tier_b_repaired_prefix_q_le_97"]
    h16_net = (
        int(tb["q29_97_raw_modelb_S"])
        - int(tb["q29_97_omitted_positive_save_S"])
        - int(tb["q29_tail_sieve_100m_200m_save_S"])
    )
    require(h16_net == int(tb["q29_97_net_S"]), "Heavy-16 net mismatch")
    prefix = int(tb["q5_7_inherited_w23c02_S"]) + int(tb["q11_23_repaired_row_support_S"]) + h16_net
    require(prefix == int(tb["prefix_total_S"]), "Tier B prefix total mismatch")
    require(prefix - S == int(tb["excess_above_1_S"]), "Tier B excess above 1 mismatch")

    # 3. Verify Tier C C04 mismatch identity
    tc = data["tier_c_historical_hold_retract"]
    c04_diff = int(tc["c04_actual_delta_Ip_S"]) - int(tc["c04_stale_delta_Ip_S"])
    require(
        int(tc["w28_reported_Ip_S"]) + c04_diff == int(tc["c04_corrected_Ip_S"]),
        "C04 reconciliation mismatch",
    )

    # 4. Verify Tier D totals and infinite suffix [15187, inf)
    td = data["tier_d_wave29_same_law_ledger"]
    require(w24_fin == int(td["w24_finite_1770_S"]), "W24 finite 1770 sum mismatch")
    require(w29_fin == int(td["w29_finite_1770_S"]), "W29 finite 1770 sum mismatch")
    suf = int(td["w24_suffix_ge_15187_S"])
    require(w24_fin + suf == int(tc["w24_baseline_S"]), "W24 baseline != finite + suffix")
    w29_glob = w29_fin + suf
    require(w29_glob == int(td["w29_global_with_w24_suffix_S"]), "W29 global with suffix mismatch")
    require(w29_glob - int(tc["w24_baseline_S"]) == int(td["global_delta_vs_w24_S"]), "delta vs W24 mismatch")
    b0b = int(data["tier_a_release_unchanged"]["zero_new_assumption_b0b_S"])
    require(w29_glob - b0b == int(td["global_delta_vs_b0b_S"]), "delta vs B0b mismatch")

    print("WAVE29_LEDGER_VERIFY: PASS")
    print(f"PRIMES_BIJECTION: {len(covered)}/1770")
    print(f"PREFIX_Q_LE_97_S: {prefix}")
    print(f"W29_FINITE_1770_S: {w29_fin}")
    print(f"W24_SUFFIX_GE_15187_S: {suf}")
    print(f"W29_GLOBAL_WITH_SUFFIX_S: {w29_glob}")
    print(f"PYTHON_OPTIMIZE_LEVEL: {sys.flags.optimize}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
