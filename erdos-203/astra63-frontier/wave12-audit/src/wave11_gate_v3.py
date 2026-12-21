#!/usr/bin/env python3
"""
Erdos #203 Wave-11 Hardened Gate v3 (Codex-Proof).

Fixes all 4 Wave-9 audit findings:
  1. Enforces Gate 1 (W_grid.min() < 0) STRICTLY BEFORE np.where(W_grid > 0).
  2. Pins SHA-256 of noncube_occ_2401_manifest.json AND all 10 transitive
     dependencies under inputs/dependencies/.
  3. Zero bare `assert` statements (100% immune to `python3 -O`).
  4. Pure-integer exact ceiling roots (`iroot_ceil`) with zero float initial
     guesses and explicit exact-power verification.
"""
from __future__ import annotations

import ast
import hashlib
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np

SCALE_S = 10**9
SCALE_S2 = 10**18

PINNED_MANIFEST_SHA256 = (
    "154f35867edb9d6f09e5349f54a239982ddd33a3bb9394727a834e5e7266df0e"
)

PINNED_DEPENDENCY_SHA256: Dict[str, str] = {
    "census/census_mixed100k.json": (
        "db7fd064a9f430ee853ab66242934f7b45dfcddc578e9e95317e8be3d500c828"
    ),
    "census/odd_tails_mixed100k_M50_Q97_H600000.json": (
        "e551b609b036dc8de67423cc76b75ae133d09800ccc3b0ee35f1f83f5946a0a0"
    ),
    "certificates/cert_cube_5091.json": (
        "40b3f765443254ced0c6d7c28a38afd84dafc2d15e14ecac77ef0d092bfe3d9b"
    ),
    "mod144/frontier_base.py": (
        "f22ab269027a551b3f5ab0893c39c5cb09d7dcf5a6ab5d1b98bab9a2b020f83f"
    ),
    "mod144/noncube_lift.py": (
        "feee838d9b2bf9e784ca593f080541b01cd73e2763bc743a921e7c17e5d207e0"
    ),
    "mod144/tail144.py": (
        "0a827dfc236d1604d2c79087f1d5b8b4ed08d4f8e90a2679f30de53efed67776"
    ),
    "mod144/verify144.py": (
        "aa7f7445eed3de08c247c5e19576516620ebb6428428b4578d2d1559a4571811"
    ),
    "mod36/order35000_pool.txt": (
        "ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e"
    ),
    "mod36/smooth53_mod36.json": (
        "25f2a836e002365121146ba2ebfc7fa738afd14e1e5384784345f53fd2d62824"
    ),
    "verifiers/noncube_occ_lib.py": (
        "bc4dce4bd662981715139c1caf92fcd3e9e4a9fd63bb7abfc2dd863d4dbc6f11"
    ),
}


class GateViolationError(RuntimeError):
    """Raised whenever any hard soundness gate fails (immune to python3 -O)."""


def fail_gate(message: str) -> None:
    raise GateViolationError(message)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_pinned_inputs(inputs_dir: Path) -> Dict[str, str]:
    """Verify manifest SHA-256 and all 10 transitive dependency SHA-256s."""
    manifest_path = inputs_dir / "noncube_occ_2401_manifest.json"
    if not manifest_path.is_file():
        fail_gate(f"Missing manifest: {manifest_path}")
    got_man = sha256_file(manifest_path)
    if got_man != PINNED_MANIFEST_SHA256:
        fail_gate(
            f"Manifest SHA-256 mismatch: expected {PINNED_MANIFEST_SHA256}, got {got_man}"
        )

    verified: Dict[str, str] = {"noncube_occ_2401_manifest.json": got_man}
    deps_dir = inputs_dir / "dependencies"
    for rel, expected in PINNED_DEPENDENCY_SHA256.items():
        fpath = deps_dir / rel
        if not fpath.is_file():
            fail_gate(f"Missing pinned dependency: {fpath}")
        got = sha256_file(fpath)
        if got != expected:
            fail_gate(
                f"Dependency SHA-256 mismatch for {rel}: expected {expected}, got {got}"
            )
        verified[f"dependencies/{rel}"] = got
    return verified


def validate_w_grid_gate1(W_grid: np.ndarray, expected_sum: int | None = None) -> int:
    """
    Gate 1: Check W_grid.min() < 0 STRICTLY BEFORE any np.where(W_grid > 0).
    Returns exact integer sum of W_grid.
    """
    if W_grid.ndim != 2 or W_grid.shape != (144, 144):
        fail_gate(f"Gate 1: W_grid shape must be (144, 144), got {W_grid.shape}")
    min_val = int(W_grid.min())
    if min_val < 0:
        fail_gate(f"Gate 1 violation: negative cell in W_grid (min={min_val})")
    total = int(W_grid.sum())
    if total <= 0:
        fail_gate(f"Gate 1 violation: non-positive W_grid sum ({total})")
    if expected_sum is not None and total != int(expected_sum):
        fail_gate(
            f"Gate 1 violation: W_grid sum {total} != expected normalizer {expected_sum}"
        )
    return total


def iroot_ceil(n: int, k: int) -> int:
    """
    Exact pure-integer ceiling k-th root: smallest integer r >= 0 with r**k >= n.
    Uses integer bit-length initial guess and Newton iteration (zero floats).
    """
    if k <= 0:
        fail_gate(f"Root degree k must be positive, got {k}")
    if n < 0:
        fail_gate(f"Radicand n must be non-negative, got {n}")
    if n <= 1:
        return n
    # Pure-integer upper bound via bit_length
    bits = n.bit_length()
    r = 1 << ((bits + k - 1) // k)
    while True:
        r_next = ((k - 1) * r + n // (r ** (k - 1))) // k
        if r_next >= r:
            break
        r = r_next
    while r ** k < n:
        r += 1
    while r > 0 and (r - 1) ** k >= n:
        r -= 1
    # Explicit post-condition verification (no bare assert)
    if not (r ** k >= n and (r == 0 or (r - 1) ** k < n)):
        fail_gate(f"iroot_ceil postcondition failed for n={n}, k={k}, r={r}")
    return r


def exact_beta_tail_cap(
    R_g: int,
    e_val: int,
    K_num: int,
    K_den: int,
    beta: int,
    scale: int = SCALE_S,
) -> int:
    """
    Exact integer upper bound on:
      ceil( scale * R_g * (K_num / K_den)^(1/beta) / e_val^(1 - 1/beta) )
    i.e., smallest integer w >= 0 such that:
      w^beta * K_den * e_val^(beta - 1) >= (scale * R_g)^beta * K_num.
    """
    if R_g < 0 or e_val <= 0 or K_num <= 0 or K_den <= 0 or beta <= 1:
        fail_gate(
            f"Invalid exact_beta_tail_cap args: R_g={R_g}, e={e_val}, beta={beta}"
        )
    if R_g == 0:
        return 0
    num = ((scale * R_g) ** beta) * K_num
    den = K_den * (e_val ** (beta - 1))
    # We need w^beta >= num / den  <=>  w^beta >= ceil(num / den)
    target = (num + den - 1) // den
    w = iroot_ceil(target, beta)
    # Explicit exact-power verification
    if (w ** beta) * den < num:
        fail_gate(f"Tail cap soundness failure: w={w} under-bounds num/den")
    if w > 0 and ((w - 1) ** beta) * den >= num:
        fail_gate(f"Tail cap minimality failure: w-1={w-1} still >= num/den")
    return w


def verify_horizon_soundness(
    w_last: int,
    horizon_cap: int,
    context: str = "",
) -> None:
    """Verify that the unenumerated sieve horizon cap does not exceed w_last."""
    if horizon_cap > w_last:
        fail_gate(
            f"Sieve horizon violation {context}: horizon_cap={horizon_cap} > w_last={w_last}"
        )


def verify_strict_pass(score_num: int, threshold: int = SCALE_S2) -> bool:
    """Strict inequality: PASS iff score_num < 10^18 (score == 10^18 is FAIL)."""
    return int(score_num) < int(threshold)


def verify_no_bare_asserts(py_files: Iterable[Path]) -> List[Tuple[str, int]]:
    """
    AST scan confirming zero `assert` statements in hardened v3 source files.
    Returns list of (filepath, lineno) violations; empty list means clean.
    """
    violations: List[Tuple[str, int]] = []
    for fpath in py_files:
        tree = ast.parse(fpath.read_text(encoding="utf-8"), filename=str(fpath))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                violations.append((str(fpath), int(getattr(node, "lineno", 0))))
    return violations
