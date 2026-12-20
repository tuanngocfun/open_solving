#!/usr/bin/env python3
"""Portable mutation-test and regression suite for Erdős #203 Wave-3 verifier.

Aligned with Miso's `wave2_audit/AUDIT.md` (Lines 20, 47-48) and
`wave2_audit/mutation_checks.py` / `wave2_audit/split_linear.py`.

Self-contained (Python 3 standard library only; zero hardcoded external paths).
Every mutation test verifies that:
  (a) the unmutated baseline passes cleanly, and
  (b) the mutated input is strictly rejected with an AssertionError/ValueError.

CLI:
    python3 mutation_tests.py
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import accumulate
from operator import index
from random import Random
import sys
import unittest


# ---------------------------------------------------------------------------
# Strict verifier helpers (exact integer / rational arithmetic only)
# ---------------------------------------------------------------------------

EXPECTED_PURE_PHASES = 576


def make_canonical_576_manifest() -> list[tuple[int, int, int, int, int, int]]:
    """Build a deterministic 576-phase canonical manifest tuple list."""
    # 576 = 2 * 2 * 3 * 3 * 4 * 4 (pure translation-orbit shape placeholder)
    phases = [
        (a, b, c, d, e, f)
        for a in range(2)
        for b in range(2)
        for c in range(3)
        for d in range(3)
        for e in range(4)
        for f in range(4)
    ]
    assert len(phases) == EXPECTED_PURE_PHASES
    return phases


def validate_phase_manifest(
    phases: list[tuple[int, ...]],
    expected_count: int = EXPECTED_PURE_PHASES,
    expected_set: frozenset[tuple[int, ...]] | None = None,
) -> None:
    """Validate completeness and uniqueness of a phase manifest."""
    if len(phases) != expected_count:
        raise ValueError(
            f"manifest phase count mismatch: got {len(phases)}, expected {expected_count}"
        )
    seen: set[tuple[int, ...]] = set()
    dupes: list[tuple[int, ...]] = []
    for p in phases:
        if p in seen:
            dupes.append(p)
        seen.add(p)
    if dupes:
        raise ValueError(f"duplicate phase(s) in manifest: {dupes[:5]}")
    if expected_set is not None and seen != expected_set:
        missing = expected_set - seen
        extra = seen - expected_set
        raise ValueError(
            f"manifest phase set mismatch: missing={len(missing)}, extra={len(extra)}"
        )


def validate_prime_census(rows: list[dict]) -> None:
    """Validate that a prime census has unique prime keys and valid metadata."""
    seen: set[int] = set()
    for i, row in enumerate(rows):
        if "p" not in row:
            raise ValueError(f"census row {i} missing prime key 'p'")
        p = index(row["p"])
        if p < 2:
            raise ValueError(f"census row {i} has invalid prime value p={p}")
        if p in seen:
            raise ValueError(f"duplicate prime row in census: p={p}")
        seen.add(p)


def validate_slice_weights(
    raw_weights: tuple[int, ...] | list[int],
    declared_normalizer: int | None = None,
) -> tuple[F, ...]:
    """Validate non-negative, non-zero slice mass integers and exact normalizer."""
    if not raw_weights:
        raise ValueError("slice weights must be non-empty")
    ints = [index(w) for w in raw_weights]
    for idx, w in enumerate(ints):
        if w < 0:
            raise ValueError(f"negative slice weight at index {idx}: {w}")
    total = sum(ints)
    if total <= 0:
        raise ValueError("slice weights sum to zero (all-zero weights rejected)")
    if declared_normalizer is not None:
        norm = index(declared_normalizer)
        if norm <= 0:
            raise ValueError(f"invalid normalizer: {norm}")
        if norm != total:
            raise ValueError(
                f"fixed normalizer mismatch: declared {norm} != actual sum {total}"
            )
    else:
        norm = total
    probs = tuple(F(w, norm) for w in ints)
    if sum(probs) != F(1):
        raise AssertionError("normalized slice probabilities must sum to exactly 1")
    return probs


def validate_tail_guard(g: int, H: int, u: int, v: int) -> None:
    """Exact 7th-power analytic tail guard from AUDIT.md Line 21:

        g * (H + 1)^6 * u^7 >= v^7

    where threshold is u/v, e >= H + 1, and g = gcd(e, 144).
    """
    g, H, u, v = index(g), index(H), index(u), index(v)
    if g < 1 or H < 0 or u < 0 or v <= 0:
        raise ValueError(f"invalid tail guard parameters: g={g}, H={H}, u={u}, v={v}")
    lhs = g * ((H + 1) ** 6) * (u ** 7)
    rhs = v ** 7
    if lhs < rhs:
        raise ValueError(
            f"underpriced synthetic tail cap violates 7th-power guard: "
            f"g*(H+1)^6*u^7={lhs} < v^7={rhs} (g={g}, H={H}, u/v={u}/{v})"
        )


def validate_charge_strict(charge_num: int, scale: int) -> None:
    """Strict acceptance test: charge_num / S^2 < 1  <==>  charge_num < S^2.

    Equality (charge_num == S^2) MUST be rejected.
    """
    charge_num, scale = index(charge_num), index(scale)
    if scale <= 0:
        raise ValueError(f"scale must be positive, got {scale}")
    limit = scale * scale
    if not (charge_num < limit):
        raise ValueError(
            f"charge fails strict inequality: {charge_num} >= S^2={limit}"
        )


def union_score(a: F, b: F, c: F, *, clip: bool = True) -> F:
    """Exact union formula A + B - A*B + C with optional clipping to [0, 1]."""
    if clip:
        a, b = min(F(1), a), min(F(1), b)
    return a + b - a * b + c


def _prefix(source: list[int], n: int, scale: int | None = None) -> list[int]:
    """Validate nonnegative descending-increment prefix vector of length >= n+1."""
    if len(source) < n + 1:
        raise ValueError("prefix vector too short")
    v = [index(x) for x in source[: n + 1]]
    if v[0] != 0:
        raise ValueError("prefix must start at zero")
    prev = None
    for left, right in zip(v, v[1:]):
        step = right - left
        if step < 0 or (prev is not None and step > prev):
            raise ValueError("increments must be nonnegative and descending")
        prev = step
    return v if scale is None else [min(x, scale) for x in v]


def max_split_linear(
    prefixes: tuple[list[int], list[int], list[int]],
    n: int,
    scale: int,
) -> tuple[int, tuple[int, int, int]]:
    """Exact O(N) split maximizer matching wave2_audit/split_linear.py.

    Returns (max_numerator, lexicographically_greatest_split).
    Numerator = scale*(a + b + c) - a*b with a, b clipped to scale.
    """
    n, scale = index(n), index(scale)
    if n < 0 or scale <= 0:
        raise ValueError("invalid budget or scale")
    raw_a, raw_b, raw_c = prefixes
    a = _prefix(raw_a, n, scale)
    b = _prefix(raw_b, n, scale)
    c = _prefix(raw_c, n)
    best: tuple[int, tuple[int, ...]] = (-1, ())
    j = n
    for i, ai in enumerate(a):
        r = n - i
        j = min(j, r)
        # Keep j rightmost on a tie.
        while j and (scale - ai) * (b[j] - b[j - 1]) < scale * (c[r - j + 1] - c[r - j]):
            j -= 1
        k = r - j
        value = scale * (ai + b[j] + c[k]) - ai * b[j]
        best = max(best, (value, (i, j, k)))
    return best[0], best[1]  # type: ignore[return-value]


def max_split_bruteforce(
    prefixes: tuple[list[int], list[int], list[int]],
    n: int,
    scale: int,
) -> tuple[int, tuple[int, int, int]]:
    """Exhaustive O(N^2) reference split maximizer."""
    A, B, C = prefixes
    return max(
        (scale * (a + b + C[n - i - j]) - a * b, (i, j, n - i - j))
        for i in range(n + 1)
        for j in range(n - i + 1)
        for a, b in [(min(A[i], scale), min(B[j], scale))]
    )


# ---------------------------------------------------------------------------
# Test suite
# ---------------------------------------------------------------------------

class Wave3MutationAndRegressionTests(unittest.TestCase):
    """Comprehensive mutation & regression tests for Wave-3 verification."""

    # --- (1) Deleted phase in a 576-pair manifest --------------------------
    def test_01_manifest_deleted_phase(self) -> None:
        baseline = make_canonical_576_manifest()
        expected_set = frozenset(baseline)
        # Baseline passes
        validate_phase_manifest(baseline, EXPECTED_PURE_PHASES, expected_set)

        # Mutation: delete 1 phase (575 entries)
        mutated = baseline[:-1]
        self.assertEqual(len(mutated), 575)
        with self.assertRaises(ValueError):
            validate_phase_manifest(mutated, EXPECTED_PURE_PHASES, expected_set)

    # --- (2) Duplicate phase in a manifest ---------------------------------
    def test_02_manifest_duplicate_phase(self) -> None:
        baseline = make_canonical_576_manifest()
        expected_set = frozenset(baseline)
        validate_phase_manifest(baseline, EXPECTED_PURE_PHASES, expected_set)

        # Mutation A: replace last phase with first (count stays 576, duplicate exists)
        mutated_same_len = baseline[:-1] + [baseline[0]]
        self.assertEqual(len(mutated_same_len), 576)
        with self.assertRaises(ValueError):
            validate_phase_manifest(mutated_same_len, EXPECTED_PURE_PHASES, expected_set)

        # Mutation B: append duplicate (count becomes 577)
        mutated_extra = baseline + [baseline[17]]
        with self.assertRaises(ValueError):
            validate_phase_manifest(mutated_extra, EXPECTED_PURE_PHASES, expected_set)

    # --- (3) Duplicate prime row in a census -------------------------------
    def test_03_census_duplicate_prime_row(self) -> None:
        baseline = [
            {"p": 5, "group": "A"},
            {"p": 7, "group": "A"},
            {"p": 11, "group": "B"},
            {"p": 97, "group": "C"},
        ]
        validate_prime_census(baseline)

        mutated = baseline + [{"p": 97, "group": "C"}]
        with self.assertRaises(ValueError):
            validate_prime_census(mutated)

        mutated_invalid_p = baseline + [{"p": 1, "group": "A"}]
        with self.assertRaises(ValueError):
            validate_prime_census(mutated_invalid_p)

    # --- (4) Invalid fixed normalizer 10,000 when sum == 9,999 -------------
    def test_04_fixed_normalizer_10000_vs_9999(self) -> None:
        # Exact Miso AUDIT.md Line 20 / mutation_checks.py fixture
        raw = (2512, 2508, 1267, 129, 1094, 1265, 1096, 128)
        self.assertEqual(sum(raw), 9999)

        # Baseline: exact actual sum normalizer passes and sums to 1
        probs = validate_slice_weights(raw, declared_normalizer=9999)
        self.assertEqual(sum(probs), F(1))

        # Mutation: literal fixed denominator 10,000 MUST be rejected
        with self.assertRaises(ValueError):
            validate_slice_weights(raw, declared_normalizer=10000)

        # Confirm score reversal from Miso's mutation_checks.py::check_probability
        a, b, c = F(0), F(1, 2), F(4_999_677, 10_000_000)
        invalid_score = union_score(a, b, c)
        valid_score = union_score(a, b, c * F(10000, 9999))
        self.assertLess(invalid_score, F(1))
        self.assertGreater(valid_score, F(1))

    # --- (5) Negative or all-zero slice weights ----------------------------
    def test_05_negative_and_zero_slice_weights(self) -> None:
        baseline = (3, 5, 2)
        self.assertEqual(sum(validate_slice_weights(baseline)), F(1))

        # Mutation A: negative weight
        with self.assertRaises(ValueError):
            validate_slice_weights((5, -1, 6))

        # Mutation B: all-zero weights
        with self.assertRaises(ValueError):
            validate_slice_weights((0, 0, 0, 0))

        # Mutation C: empty weight tuple
        with self.assertRaises(ValueError):
            validate_slice_weights(())

    # --- (6) Underpriced synthetic tail cap (7th-power analytic guard) -----
    def test_06_tail_guard_7th_power(self) -> None:
        # Threshold u/v = 1/10000, H = 600000, g = 1:
        # g * (H+1)^6 * u^7 = 600001^6 * 1 = 4665646656194400405000000000...
        # Wait: let's check both valid and underpriced cases exactly!
        # Let H = 100000, g = 1, v = 1000000:
        # (H+1)^6 ~ 10^30, v^7 = 10^42 -> need u^7 >= 10^12 -> u >= 52 (52^7 = 1.028e12)
        u_pass, u_fail, v, H, g = 52, 51, 1_000_000, 100_000, 1
        # Baseline: passes guard
        self.assertGreaterEqual(g * ((H + 1) ** 6) * (u_pass ** 7), v ** 7)
        validate_tail_guard(g=g, H=H, u=u_pass, v=v)

        # Mutation A: underpriced cap u=51 fails guard
        self.assertLess(g * ((H + 1) ** 6) * (u_fail ** 7), v ** 7)
        with self.assertRaises(ValueError):
            validate_tail_guard(g=g, H=H, u=u_fail, v=v)

        # Mutation B: exact boundary with gcd factor g
        # g=2, H=1, v=2 -> v^7=128; g*(H+1)^6 = 2*64 = 128; u=1 passes, u=0 fails
        validate_tail_guard(g=2, H=1, u=1, v=2)
        with self.assertRaises(ValueError):
            validate_tail_guard(g=1, H=1, u=1, v=2)

    # --- (7) Strict equality at charge == S^2 ------------------------------
    def test_07_strict_charge_inequality_at_s_squared(self) -> None:
        S = 10**9  # S^2 = 10^18, matching Miso's integer scale
        limit = S * S

        # Baseline: S^2 - 1 passes strict inequality
        validate_charge_strict(limit - 1, S)

        # Mutation A: exact equality charge == S^2 MUST fail
        with self.assertRaises(ValueError):
            validate_charge_strict(limit, S)

        # Mutation B: strictly above S^2 MUST fail
        with self.assertRaises(ValueError):
            validate_charge_strict(limit + 1, S)

    # --- (8) Linear-time O(N) split maximizer vs exhaustive brute-force ----
    def test_08_split_linear_vs_bruteforce_random_and_edge_cases(self) -> None:
        rng = Random(203_2026)
        checked = 0

        # Deterministic edge cases:
        # (a) b == S exact clipping boundary
        # (b) all-zero rows
        # (c) heavy ties across i, j, k
        # (d) clipped prefixes exceeding S
        edge_cases = [
            # n, scale, (A, B, C)
            (0, 1, ([0], [0], [0])),
            (3, 10, ([0, 4, 8, 12], [0, 10, 10, 10], [0, 5, 5, 5])),  # b == S
            (4, 7, ([0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0])),  # all zeros
            (4, 10, ([0, 5, 10, 15, 20], [0, 5, 10, 15, 20], [0, 5, 10, 15, 20])),  # ties + clip
            (5, 12, ([0, 12, 24, 36, 48, 60], [0, 6, 12, 18, 24, 30], [0, 6, 12, 18, 24, 30])),  # b==S & clip
            (6, 5, ([0, 3, 6, 9, 12, 15, 18], [0, 2, 4, 6, 8, 10, 12], [0, 1, 2, 3, 4, 5, 6])),  # strict clip
        ]
        for n, scale, prefixes in edge_cases:
            got = max_split_linear(prefixes, n, scale)
            exp = max_split_bruteforce(prefixes, n, scale)
            self.assertEqual(got, exp, f"edge mismatch n={n} scale={scale} prefixes={prefixes}")
            checked += 1

        # Random edge cases including clipped prefixes, zero rows, and ties
        for n in (0, 1, 2, 5, 15, 30):
            for _ in range(200):
                scale = rng.randrange(1, 500)
                prefixes_list: list[list[int]] = []
                for _ in range(3):
                    # Inject zero-heavy and tie-heavy distributions
                    mode = rng.randrange(4)
                    if mode == 0:
                        rows = [0] * n
                    elif mode == 1:
                        v = rng.randrange(0, scale + 5)
                        rows = [v] * n
                    else:
                        rows = sorted((rng.randrange(0, 120) for _ in range(n)), reverse=True)
                    prefixes_list.append([0, *accumulate(rows)])
                prefixes_t = (prefixes_list[0], prefixes_list[1], prefixes_list[2])
                got = max_split_linear(prefixes_t, n, scale)
                exp = max_split_bruteforce(prefixes_t, n, scale)
                self.assertEqual(got, exp)
                checked += 1

        self.assertGreaterEqual(checked, 1206)

        # Invalid prefix fixtures (from Miso's split_linear.py) MUST be rejected
        for bad in ([1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 1]):
            with self.assertRaises(ValueError):
                max_split_linear((bad, [0, 0, 0], [0, 0, 0]), 2, 1)

    # --- (9) Miso mutation_checks.py exact obligation regressions ----------
    def test_09_miso_law_order_clipping_and_debit_regressions(self) -> None:
        # check_law_order
        matrix = ((F(1), F(0)), (F(0), F(1)))
        valid_union = min(sum(row) for row in matrix)
        invalid_rowwise = sum(min(row[j] for row in matrix) for j in range(2))
        self.assertTrue(invalid_rowwise < 1 <= valid_union)

        valid_split = min(max(row) for row in matrix)
        invalid_split = max(min(row[j] for row in matrix) for j in range(2))
        self.assertTrue(invalid_split < 1 <= valid_split)

        # check_clipping
        caps = (F(2), F(2), F(0))
        invalid_unclipped = union_score(*caps, clip=False)
        valid_clipped = union_score(*caps, clip=True)
        self.assertTrue(invalid_unclipped < 1 == valid_clipped)

        # check_debit
        budget, occupied, dummies = 2, 1, 1
        valid_budget = budget - occupied
        invalid_budget = budget - occupied - dummies
        prefix = (F(0), F(1))
        self.assertTrue(prefix[invalid_budget] < 1 == prefix[valid_budget])


if __name__ == "__main__":
    print(f"Python {sys.version.split()[0]} | Portable Wave-3 Mutation & Regression Suite")
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Wave3MutationAndRegressionTests)
    runner = unittest.TextTestRunner(verbosity=2, stream=sys.stdout)
    result = runner.run(suite)
    total = result.testsRun
    failed = len(result.failures) + len(result.errors)
    passed = total - failed
    print(f"SUMMARY: total={total} passed={passed} failed={failed}")
    sys.exit(0 if result.wasSuccessful() else 1)
