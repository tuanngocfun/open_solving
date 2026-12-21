#!/usr/bin/env python3
"""
Erdos #203 Wave-11 Hardened v3 Adversarial Mutation Test Suite (10/10).

Designed to run under `python3 -O` (zero bare `assert` statements).
Verifies every soundness gate against deliberate adversarial mutations.
"""
from __future__ import annotations

import shutil
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np

from wave11_gate_v3 import (
    SCALE_S,
    SCALE_S2,
    GateViolationError,
    exact_beta_tail_cap,
    fail_gate,
    iroot_ceil,
    validate_w_grid_gate1,
    verify_horizon_soundness,
    verify_no_bare_asserts,
    verify_pinned_inputs,
    verify_strict_pass,
)
from wave11_rg_evaluator_v3 import (
    euler_branch_filter,
    max_split_bf,
    max_split_fast,
    ord_pair_23,
    sieve_primes,
)

RELEASE_ROOT = Path(__file__).resolve().parent.parent
INPUTS_DIR = RELEASE_ROOT / "inputs"
SRC_DIR = RELEASE_ROOT / "src"


def expect_gate_failure(label: str, fn) -> None:
    try:
        fn()
    except GateViolationError as exc:
        print(f"  [PASS] {label} -> rejected as expected ({exc})")
        return
    raise RuntimeError(f"MUTATION ESCAPED ({label}): Gate did NOT reject!")


def test_01_negative_w_grid() -> None:
    W = np.zeros((144, 144), dtype=np.int64)
    W[0, 0] = 100
    W[1, 1] = -1
    expect_gate_failure(
        "M01: Negative cell in W_grid (Gate 1 before np.where)",
        lambda: validate_w_grid_gate1(W),
    )


def test_02_zero_sum_w_grid() -> None:
    W = np.zeros((144, 144), dtype=np.int64)
    expect_gate_failure(
        "M02: Zero-sum W_grid",
        lambda: validate_w_grid_gate1(W),
    )


def test_03_manifest_sha_tamper() -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp_in = Path(td) / "inputs"
        shutil.copytree(INPUTS_DIR, tmp_in)
        man = tmp_in / "noncube_occ_2401_manifest.json"
        man.write_bytes(man.read_bytes() + b" ")
        expect_gate_failure(
            "M03: Manifest SHA-256 tamper",
            lambda: verify_pinned_inputs(tmp_in),
        )


def test_04_transitive_dep_sha_tamper() -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp_in = Path(td) / "inputs"
        shutil.copytree(INPUTS_DIR, tmp_in)
        dep = tmp_in / "dependencies" / "mod144" / "frontier_base.py"
        dep.write_bytes(dep.read_bytes() + b"\n# tampered\n")
        expect_gate_failure(
            "M04: Transitive dependency SHA-256 tamper (frontier_base.py)",
            lambda: verify_pinned_inputs(tmp_in),
        )


def test_05_tail_cap_off_by_one() -> None:
    R_g = 123456
    e_val = 500001
    K_num, K_den, beta = 1764325205, 100000000, 16
    w = exact_beta_tail_cap(R_g, e_val, K_num, K_den, beta)
    num = ((SCALE_S * R_g) ** beta) * K_num
    den = K_den * (e_val ** (beta - 1))
    if not ((w ** beta) * den >= num and ((w - 1) ** beta) * den < num):
        raise RuntimeError("M05 failed: exact_beta_tail_cap not tight!")
    # Mutate w -> w - 1 and confirm it strictly violates the inequality
    if ((w - 1) ** beta) * den >= num:
        raise RuntimeError("M05 failed: w-1 should violate exact inequality!")
    print(f"  [PASS] M05: Pure-integer tail cap tightness verified (w={w}, w-1 fails)")


def test_06_horizon_violation() -> None:
    expect_gate_failure(
        "M06: Sieve horizon violation (horizon_cap > w_last)",
        lambda: verify_horizon_soundness(w_last=1000, horizon_cap=1001, context="mut06"),
    )


def test_07_exact_boundary_1e18() -> None:
    if verify_strict_pass(SCALE_S2, SCALE_S2):
        raise RuntimeError("M07 failed: score == 10^18 MUST FAIL!")
    if not verify_strict_pass(SCALE_S2 - 1, SCALE_S2):
        raise RuntimeError("M07 failed: score == 10^18 - 1 MUST PASS!")
    print("  [PASS] M07: Strict < 10^18 boundary verified (10^18 FAIL, 10^18-1 PASS)")


def test_08_euler_criterion_zero_fn() -> None:
    primes = sieve_primes(50_000)
    psmall = sieve_primes(300)
    checked = 0
    for p in primes:
        if p < 5:
            continue
        e = ord_pair_23(p, psmall)
        ip = (p - 1) // e
        if ip in (1, 2, 3, 4, 6, 8, 12, 16, 24):
            checked += 1
            if not euler_branch_filter(p, ip):
                raise RuntimeError(f"M08 failed: Euler false negative at p={p}, ip={ip}")
    print(f"  [PASS] M08: Euler-criterion filter 0 false negatives on {checked} primes <= 50k")


def test_09_bf_vs_fast_parity() -> None:
    rng = np.random.default_rng(203)
    A = [0] + list(np.cumsum(np.sort(rng.integers(1000, 50000, size=20))[::-1]))
    B = [0] + list(np.cumsum(np.sort(rng.integers(500, 20000, size=80))[::-1]))
    M = [0] + list(np.cumsum(np.sort(rng.integers(100, 5000, size=150))[::-1]))
    for N in (10, 50, 100, 180):
        v_bf, sp_bf = max_split_bf(A, B, M, N)
        v_fa, sp_fa = max_split_fast(A, B, M, N)
        if v_bf != v_fa or sp_bf != sp_fa:
            raise RuntimeError(f"M09 failed at N={N}: BF={(v_bf, sp_bf)} vs Fast={(v_fa, sp_fa)}")
    print("  [PASS] M09: O(N^2) brute-force vs fast solver bit-for-bit parity OK")


def test_10_ast_zero_bare_asserts() -> None:
    v3_files = [
        SRC_DIR / "wave11_gate_v3.py",
        SRC_DIR / "wave11_rg_evaluator_v3.py",
        SRC_DIR / "test_mutations_v3.py",
    ]
    violations = verify_no_bare_asserts(v3_files)
    if violations:
        raise RuntimeError(f"M10 failed: bare assert statements found: {violations}")
    print(f"  [PASS] M10: AST scan confirmed 0 bare `assert`s across {len(v3_files)} v3 files")


def main() -> None:
    print("=== Erdos #203 Wave-11 Hardened v3 Adversarial Mutation Suite (10/10) ===")
    tests = [
        test_01_negative_w_grid,
        test_02_zero_sum_w_grid,
        test_03_manifest_sha_tamper,
        test_04_transitive_dep_sha_tamper,
        test_05_tail_cap_off_by_one,
        test_06_horizon_violation,
        test_07_exact_boundary_1e18,
        test_08_euler_criterion_zero_fn,
        test_09_bf_vs_fast_parity,
        test_10_ast_zero_bare_asserts,
    ]
    for fn in tests:
        fn()
    print("=== ALL 10/10 ADVERSARIAL MUTATION TESTS PASSED (python3 -O safe) ===")


if __name__ == "__main__":
    main()
