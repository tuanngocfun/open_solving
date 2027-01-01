# Wave 103 Execution Playbook (`CANDIDATE_WAVE103_PENDING_CODEX_AUDIT`)

## Governance Baseline (Unchanged & Locked)
- **Erdős Problem #203**: `OPEN`
- **PR #2**: `DRAFT/HOLD` (default branch `erdos-203-binomial-hybrids` untouched at `b4437020f3761252f5f7538008176fa3496f2009`)
- **Issue #3**: `OPEN` (`historical_748 = UNKNOWN_UNSUBTRACTED`, `Batch 1B = NOT_EXECUTED`)
- **Issue #4**: `OPEN` (`48/48` original beta11 rows retain local surviving `(q, m)` branches; actual-prime uniformity over unbounded `r, (a, b)` remains open)
- **Ratified Canonical GE100 Cohort**: `557 / 557` (`c66d7a22aaa848c04c52fe5e94de87047c4474e9`)
- **Ratified Beyond-GE100 Register (Separate)**: `32 / 32` (`a40eaa48269bd25670b9a9439299322da7969bfb`)
- **Wave 103 Status**: `CANDIDATE_WAVE103_PENDING_CODEX_AUDIT`

## Summary of 10-Track Deliverables
1. **Track 1 — Real `>= 1,200`-Prime Pool & Fan Barrier (`w103_ge1200_sieve_fan.cpp`, `w103_ge1200_pool_analysis.json`, `w103_ultra_hp19_pool_5m.tsv`)**:
   - Verified `1,424 / 1,424` primes `<= 1M` for `ultra_hp19 = 1,057,002,999,212,160,000` and extended exact sieve to `Q = 5M` (`2,190` primes; `sum 1/e_p = 1.55599868267893`; `sum 1/(p-1) = 1.32418960047226`).
   - Quantified exact structural barrier on `grid_1x1(2000)` (`centers={5,7,11,13}`): `B_direct = 3,963` (`B/n = 1.9815`) driven by `1,124` strictly singleton-only leaf primes (`>56%` of `n`); order-thinning crosses `B/n < 1` only at `e_cap <= 100` (`#P = 24, B = 1,759`). Note: `#P >= 1,200` only exceeds v9's necessary screen and does not refute v9.
2. **Track 2 — Cutoff-Free Finite-Difference Heavy-Fibre Theorem (`w103_finite_diff_tail_bound.py`, `w103_finite_diff_tail_report.json`)**:
   - Proved globally (zero upper cutoff): `w_q(S) >= 2` iff `q | D*(da, db)` for some canonical difference `(da, db) in D(S)`, `H_2(S, Q) <= sum floor(log D*(d) / log Q)`, and `w_q(S) >= 3` requires `q | gcd(D*(d1), D*(d2))` for `d1 != d2`. Exact factorizations verified for `grid_1x1(n)` (`n in {36..900}`, `1,837` unique `D*` values).
3. **Track 3 — Joint Center-Coupled (Non-Additive) Hybrid Bound (`w103_hybrid_coupled_gmp.cpp`, `w103_hybrid_coupled_runner.py`, `w103_hybrid_coupled_report.json`)**:
   - Reproduced `21/21` exact matches at `q <= 50,000` and `4/21` additive failures at `q <= 200,000` with pinned prime lists + SHA-256 hashes.
   - Proved & computed `B_C^{coupled}(P_L union Q_ext, S)`: **4/4** additively failed `q <= 200,000` cases recover strict `< 2000` certification (`L=10004400: 2000->1949`; `L=10208880: 2000->1938`; `L=10462320 q>500: 2000->1918`; `L=10462320 q>1000: 2001->1938`). Finite-cutoff empirical result only; not extrapolated globally.
4. **Track 4 — Issue #4 H3 All-k Full Determinant `(1 - eps)` & Singular Loci (`w103_h3_allk_singular_closure.py`, `w103_h3_allk_singular_report.json`)**:
   - Exact symbolic + `1,344` integer checks confirm `det[B, C, D_hat] = 2*r^2*(2r+1)*eps*(1 - eps)`.
   - Proved `eps = 1` is degenerate slope collapse (`C = D_hat`, rank 2, `r=1` inconsistent over `Q`), and classified all `4` genuine singular prime regimes `p | 2*r*(2r+1)` across `r = 1..12` (`1,128` mod-`p` checks).
5. **Track 5 — Issue #4 All-48 Original Beta11 H3 Rows Portable Audit (`w103_h3_all48_repaired_engine.py`, `w103_h3_all48_ledger.json`)**:
   - Reran all `48 / 48` original `H_3 \ K_0` rows with repaired P0-1/2/3 engine (`0` unfactored cofactors, `511` `(q, m)` pairs tested, `218` live branches, `0/48` closed, `48/48` `SURVIVING_BRANCH_OPEN`). Row 48 `(11,11,10,10)` confirmed `g_union` = 54d vs buggy `gcd` = 12d. On all `10` `LIVE_W6_SURV (q >= 11)` cases: `7` eliminated at `w=8`, `3` survive through `w=8` (Row 4 `q=13, m=2` and Row 48 `q=13, m=3, 9`).
6. **Track 6 — H3 Algebra-to-Actual-Prime Transfer (`w103_h3_actual_prime_transfer.py`, `w103_h3_actual_prime_transfer_report.json`)**:
   - Exact transfer: for fixed `(r, a, b)`, rank drop at `p >= 5` occurs iff `p | r(2r+1)` or `p | (2^a 3^b + 1)` (`eps = 0` impossible for all `p >= 5`). Across all `1,227` primes `5 <= p <= 10,000`: `155` primes (`ord_p(2), ord_p(3)` both odd) are unconditionally slope-safe for all `(a, b)`; `1,072` primes realize `-1 in <2, 3>`. `46,626 / 46,626` balanced-family matrix checks matched exactly (`83` slope-only rank drops across `39` primes).
7. **Track 7 — Hardened Verification Gate v3 (`w103_hardened_verifier_v3.py`, `w103_fast_fan_engine.cpp`, `w103_exact_gcd_verifier.cpp`, `w103_gate_v3_report.json`, `w103_gate_v3_positive_fixture.json`)**:
   - Removed unverified `fan_terms`/`center_assignments` shortcut; implemented real from-scratch pure-Python residue-fibre reconstruction (`--mode dual` C++/Python parity); bound ALL metadata fields (`width`, `centers`, `H`, `B_direct`, `min_cost_dp`, `B_from_dp`, `margin`, `prime_count`, `strict_ok`) in both C++ and Python (`16/16` negative attacks rejected in both modes).
8. **Track 8 — Lean `v4.19.0` Concrete Certificate Instantiation (`W103FanBoundConcrete.lean`, `w103_lean4_concrete_report.json`)**:
   - Built byte-for-byte on Codex's repaired `W102FanBound_repaired.lean` (`0` Mathlib, `0` `sorry`/`axiom`/`native_decide`), instantiating `erdos203_no_covering_L12` (`B=9 < 16`), `erdos203_no_covering_L60` (`B=14 < 16`), and `erdos203_no_covering_L60_exact` (`B=13 < 16`) on `grid4x4`. Note: `lean` is not installed on this VM; external verification requires `lake env lean W103FanBoundConcrete.lean` in Lean `v4.19.0`.
9. **Track 9 — Provenance Manifest v7 (`w103_provenance_manifest_v7.py`)**:
   - Dynamically authenticates 100% of files in `--pkg-dir` against `MANIFEST_SHA256.json`, enforces portable relative paths only, and records 8-checkpoint lineage through `a40eaa48269bd25670b9a9439299322da7969bfb`.
10. **Track 10 — Red-Team Gate v3 (`w103_redteam_gate_v3.py`)**:
    - Kills `10 / 10` live executable mutations `MUT-57..MUT-66` with unique `W103_ERR_*` codes under both `-B` and `-BO`.

## Clean-Room Reproduction
```bash
python3 -B  w103_master_regression.py
python3 -BO w103_master_regression.py
```
