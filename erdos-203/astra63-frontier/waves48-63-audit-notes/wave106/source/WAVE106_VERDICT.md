# Erdős #203 — Wave 106 Candidate Package (Post-917b5fc 10-Track Deep Swarm)

- **Status**: `CANDIDATE_WAVE106_PENDING_CODEX_AUDIT`
- **Date**: 2027-01-02
- **Anchor Commit Audited**: `917b5fc3f89fa7e310a70389b9968a7c980f1ccf` (`erdos203_w105_independent_deep_swarm.zip`, `409,331` B, SHA-256 `2d765a170ea0e0a129399be9878d431e5dfbe5a7d7672003233fdee7dab4e0c9`, `193/193` manifest bijection PASS)
- **Locked Governance Invariants**:
  - **Erdős #203**: **OPEN** (no global closure, no unconditional bound on `K`)
  - **PR #2**: **DRAFT / HOLD**; **Issue #3**: **OPEN**; **Issue #4**: **OPEN**
  - **Default branch**: untouched at `b4437020f3761252f5f7538008176fa3496f2009`
  - **`historical_748 / S17-S19`**: `UNKNOWN_UNSUBTRACTED`; **`Batch_1B`**: `NOT_EXECUTED`

## 5 Key Mathematical & Computational Advances Beyond `917b5fc`

1. **H3 Moment-Determinant Engine (`25/34` Full Exclusions, +23 New)**:
   - Proved symbolically (`SymPy`, exact zero residual): `det M_w(c, e) = w^2 (w+1) e (1-e) / 2` — completely independent of `c`, unconditionally invertible for all `1 <= w <= c` (`p > c`, `p > 2`, `e != 0, 1 mod p`).
   - Exact polynomial mixed-branch engine (`r = h3^2 / h2^3` at `w = c+1`) eliminates the mixed branch on **34/34 (100%)** balanced roots; combined with `pure_h2`/`pure_h3` through `w = c+3`, completely excludes **25/34** roots (`9` single-pure-branch survivors remain: `c=5`: 2, `c=9`: 1, `c=13`: 5, `c=20`: 1).
2. **H3 Extremal Singleton Exhaustive Extension (`q <= 199`, `41,839,449` Graphs)**:
   - 12x symmetry-reduced C++ Hopcroft–Karp (`track3_h3_singletons/h3_verify_ext.cpp`) checks all `44` primes `5 <= q <= 199` (`41,839,449` normalized graphs / `3,579,222` canonical orbits): **0** interior covers (`2 <= c, d <= q-3`) and **0** deficit graphs outside `{3/2, 2/3}`.
   - Targeted slope probe to `q <= 499` (`8,207,040` graphs on 14 non-`{3/2, 2/3}` rational slopes + `587,272` graphs on all roots of `3m^2+2m+3 = 0`): **0** balanced covers; proved `q = 17` is the unique prime where `{3/2, 2/3}` collide with `3m^2+2m+3 = 0`.
3. **H3 Balanced-Cover Excess-Polynomial & Resultant Generalizations**:
   - Fixed-hole `e = 1` balanced family (`b = q - h`, `h` even): `Delta_h = -16h` excludes all primes with `(-h/q) = -1` (`h=2 -> 5,7 mod 8`, `h=4 -> 3 mod 4`, `h=6 -> 13,17,19,23 mod 24`).
   - Overdetermined `a >= e+3` resultant collapse: `res(e_2, e_3) = 2^10` kills **all primes `q >= 5`** for `(a >= 4, b = q-2)`; `res(e_3, e_4) = 2^16 * 3^3 * 5^2` kills **all `q >= 7`** for `(a >= 5, b = q-3)`; for `r = 2`, `res = 1` kills **all odd primes `q`**.
4. **CRT-Pivot vs. Mod-36 Anchor Duality & Exact Lifts**:
   - Transverse-aware `p=23` pivot lowers cap `1,350` from `1102520570029/1142762100480` (`0.964786`) to `60412763947651/62851915526400` (`0.961192`) and lifts standalone `M=60` to `1,420` (`7470580883319511/7479377947641600 < 1`).
   - 2-pivot `(23, 239)` inductive bound lifts `1,359 -> 1,427` (`424845110725879/424964656116000 < 1`, breaking at `1,428`).
   - Proved algebraic duality: a prime-order single pivot is the `k = 1` case of `q`-line anchor deletion, so `k >= 2` multi-line anchors strictly dominate single pivots. Repo `ORDER35000_MOD36` (`0.961319`) remains the stronger pure-order baseline.
5. **Deterministic Census to `M = 35,000` & Red-Team Guardrails**:
   - Verified `5,713` primes to `M = 35,000` (`1,859` to `M = 10,000`, `0` unfactored cofactors, `max_g_bits = 50`); **~72%** of mod-36 tail mass sits in `d36 in {12, 18, 36}`.
   - Confirmed minor defect in `order_gate/exact_order_gate.py:167-168` (`60.0 == 60` float acceptance) with regression guard in `track9_redteam/w106_order_gate_int_guard_test.py`, and drafted Lean 4.19 extensions in `track8_lean4/W106CRTAndH3Extensions.lean`.
