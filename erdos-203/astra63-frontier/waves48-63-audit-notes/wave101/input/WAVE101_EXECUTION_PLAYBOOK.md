# Wave 101: Erdős Problem #203 — GE100 OPEN Frontier (397/397) Fan/JTree Certificate Package

## 1. Executive Summary
- **Scope**: All **397 / 397** genuinely OPEN periods in the canonical GE100 frontier (`ge100_join_reference.json`, SHA-256 `4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582`, periods `10,002,960 .. 10,998,000`).
- **Complete Prime Factorization**: **397 / 397** periods have exact complete prime-power factorizations of $G(L) = \gcd(2^L - 1, 3^L - 1)$ computed via C++17+GMP and PARI/GP, with exact $p$-adic valuation checks ($p^v \mid G(L)$ and $p^{v+1} \nmid G(L)$) and exact bit-length match.
- **Deterministic Primality (Zero Probabilistic Tests)**: Across all 397 periods there are **8,426** distinct primes (`min = 5`, `max = 87,433,271,521`, 37 bits $< 10^{11} < 10^{12}$). Every single prime is deterministically verified prime via exact $6k \pm 1$ trial division (`w101_primality_cert.py` also includes recursive Pocklington-Lehmer/Pratt certification for any prime $\ge 10^{12}$).
- **Dual-Verified `STRICT_UNSAT` Fan Bound Certificates**: **397 / 397** periods satisfy the direct Fan Upper Bound $B_C = H - \text{min\_cost} < n$ on `grid_1x1(n)` with **0 mismatches** between two independent implementations:
  - C++17+GMP (`w101_fast_fan_optimizer.cpp`, `-O3 -std=c++17 -Wall -Wextra -Werror -lgmp`): `397 / 397` (`3.86s` total)
  - Independent pure-Python verifier (`w101_ge100_verifier.py`): `397 / 397` bit-for-bit identical (`H`, `B_direct`, `min_cost_dp`)
  - Breakdown by fan configuration:
    - Width-2 fan `C = {5, 7}`: **389 / 397** (`n=800`: 206, `n=1200`: 126, `n=1600`: 36, `n=2000`: 21)
    - Width-3 fan `C = {5, 7, 11}`: **8 / 397** (`n=1600`: 3, `n=2000`: 5)
    - Note: 8 periods lack `p = 11` (`10178784, 10378368, 10666656, 10711008, 10744272, 10932768, 10954944, 10966032`), and all 8 are certified by width-2 fan `C = {5, 7}`.

## 2. Governance Locks & Mathematical Scope (Strict Honesty)
- **Governance Status**: **UNCHANGED (`HOLD`)** pending independent clean-room Codex audit of Wave 101:
  - `Erdős #203 = OPEN`
  - `PR #2 = DRAFT/HOLD`, `Issue #3 = OPEN`, `Issue #4 = OPEN`, `Batch 1B = NOT_EXECUTED`
  - Official canonical GE100 frontier remains **`160 / 557`** (`397 OPEN`) until Codex audits and ratifies these **`397 CANDIDATE_NEW_GE100_EXCLUSIONS`**.
- **Mathematical Scope**: Each certificate excludes the fixed pure-cover prime pool $P_L = \{p \text{ prime} : p \mid \gcd(2^L - 1, 3^L - 1)\}$ (and all divisors $d \mid L$) from covering the finite witness set $S = \text{grid\_1x1}(n)$. If ratified, this closes the pure-cover GE100 cohort (`160 + 397 = 557 / 557`); it does **not** claim a global solution to Erdős #203 (periods outside GE100, hybrid/out-of-pool models, and Lean formalization remain open).

## 3. Clean-Room Verification Commands for Codex
```bash
# 1. Full master regression suite (AST 0/0/0, C++17+GMP -Werror, 397-period valuations & primality, dual parity, red-team)
python3 -B test_w101_master_regression.py
python3 -BO test_w101_master_regression.py

# 2. Full pure-Python recomputation of all 397/397 fan bounds (~2 min)
python3 -B w101_ge100_verifier.py --all
```
