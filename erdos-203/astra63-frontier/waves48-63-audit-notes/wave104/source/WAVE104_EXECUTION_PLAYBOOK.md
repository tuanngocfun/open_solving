# Wave 104 Execution Playbook — Erdős Problem #203
**Status:** `CANDIDATE_WAVE104_PENDING_CODEX_AUDIT`
**Upstream Audit Anchor:** Wave 103 Codex 21-Subagent Mega-Swarm (`9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8`)

## Locked Governance Invariants (Unchanged)
- `Erdős #203`: `OPEN`
- `PR #2`: `DRAFT/HOLD`
- `Issue #3` & `Issue #4`: `OPEN`
- `Batch 1B`: `NOT_EXECUTED`
- `historical_748`: `UNKNOWN_UNSUBTRACTED`
- Default branch (`erdos-203-binomial-hybrids`): untouched at `b4437020f3761252f5f7538008176fa3496f2009`
- Official ratified GE100: **`557 / 557`** (Wave 101 `c66d7a2`)
- Separate ratified Beyond-GE100 register: **`32 / 32`** (Wave 102 `a40eaa4`)

## What Wave 104 Delivers (10 Tracks)
1. **Track 1 — Per-Center Top-K Residual Engine & True Universal `K_max^univ`** (`w104_per_center_topk_engine.cpp`, `w104_per_center_topk_verifier.py`, `w104_track1_fixtures.json`, `track1_per_center_topk_report.json`):
   - Reproduces Codex's 50-prime counterexample (`L=10004400`, `q in (1000, 200000]`: ranked-prefix `B=1995`, residual `273` vs `alternative_Q` residual `281`, `B=2003 >= 2000`).
   - Reproduces all 4 truncated (`1949, 1938, 1918, 1938`) and W101-completed full-pool (`1962, 1943, 1924, 1944`) fixed-list coupled bounds.
   - Computes true **universal `K_max^univ`** (over EVERY `K`-subset of `(q_min, 200000] \ P_L`) for all 4 hybrid cases: truncated `(49, 76, 63, 77)` and W101-completed full `(46, 74, 62, 75)` vs Wave 103 ranked-prefix `(50, 76, 64, 77)`.
   - Explicitly scoped as `UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL` (conditional on `Q_cand` and an independent `K` bound).
2. **Track 2 — Exact `40x50` Heavy-Prime Set `H(40x50)`** (`w104_diff40x50_heavy_primes.py`, `track2_diff40x50_report.json`):
   - **100% (`3,910 / 3,910`)** of canonical nonzero difference classes `D*(da, db)` on `40x50` completely factored with deterministic primality + exact product verification (`0` unfactored cofactors).
   - Complete heavy-prime set `|H(40x50)| = 5,170` (`962` with `w_q >= 3`), `max w_q(q > 50k) = 7` (`q = 139,967`), `max w_q(q > 200k) = 6` (`q = 314,927` and `2,519,423`), `max w_q(q > 1M) = 6` (`q = 2,519,423`).
   - `1,260 / 1,260` tiny exhaustive `next_tail` oracle checks + `15x15`, `20x20`, `25x25` 100%-factored benchmarks PASS.
3. **Track 3 — 5M Pool `B=4,731` Reconciliation & Independent `K`-Bound Analysis** (`w104_kbound_and_5m_audit.py`, `w103_ultra_hp19_pool_5m.tsv`, `track3_kbound_5m_report.json`):
   - Exact reconciliation across `Q in {100k, 500k, 1M, 2M, 5M}`: `1M` (`1,424` primes, `1,124` singletons, `B=3,963`) vs `5M` (`2,190` primes, `1,888` singletons, `B=4,731`, delta `764*1 + 2*2 = 768`).
   - Proves the **Reciprocal-Sum Direction Trap** (`sum 1/q >= delta` gives a lower bound on `K`, not an upper bound) and **Finite-Grid Impossibility** (`2,000` huge singleton primes cover `grid_1x1(2000)` trivially), formalizing the Necessary Global-Density vs Finite-Grid Trade-off Theorem (H1/H2/H3).
4. **Track 4 — Issue #4 H3 Original Reciprocal `A/B` Model Audit** (`w104_h3_reciprocal_ab_audit.py`, `track4_h3_reciprocal_ab.json`):
   - Verifies the historical `q=13, m=2, (4,11,7,6)` local cover witness (`0` uncovered pairs, exact match to `prior_reciprocal_control.log` with nonzero reciprocal tails `A6=7, A8=3, A12=1, A14=5, B12=1, B14=3`).
   - Identifies `17/35` active-slot truncations and `7/15` recurrence contradictions in Wave 103's truncated proxy; audits normalized `3x3` minor & augmented `eps=1` determinant across `k=2..6, p in {5..31}`. Issue #4 remains `OPEN`.
5. **Track 5 — Issue #4 H3 `25/83` Consistent Slope-Singular `r=1` Audit** (`w104_h3_slope_singular_25.py`, `track5_h3_slope_singular_25.json`):
   - Reproduces all `83` slope-singular pairs (`p <= 10,000`), confirming exact `25/83` consistent vs `58/83` inconsistent (`p | C(N+1, 4)`).
   - Pushes all `25` to `r = 2..min(k, 5)`: `25/25` survive the 3-row minor (`s=0,1,2`), while on the full-row system (`s=0..N-2r`), `24/25` are `ELIMINATED_AT_STEP_1` (`s >= 3`) and `1/25` (`odd_balanced, k=2, (3,9,5,5), N=10, p=11`) `SURVIVES_THROUGH_STEP_2`.
6. **Track 6 — Issue #4 H3 Fail-Closed All-48 Engine v2** (`w104_h3_all48_failclosed_v2.py`, `w104_h3_pinned_support_48.json`, `track6_h3_failclosed_report.json`):
   - Fixes Wave 103 Row-32 silent `exit 0` bug: exits `1` with `W104_H3_ERR_UNFACTORED_COFACTOR` on any unfactored cofactor, and verifies `--pinned-support` primes (`W104_H3_ERR_PINNED_SUPPORT_INVALID` on forged/composite hints).
7. **Track 7 — Lean `v4.19.0` Top-K Residual Formalization** (`W104TopKResidual.lean`, `track7_lean4_topk_report.json`):
   - Starts byte-for-byte from Codex's compiling `W103FanBoundConcrete_repaired.lean`, adding `sumTopK`, `sum_sublist_le_sumTopK`, `topk_residual_bound_sound`, and concrete `erdos203_no_covering_L12_plus_top2` (`0` Mathlib, `0` `sorry`/`axiom`/`native_decide`).
   - **External check required:** `lean` is not installed in the sandbox VM; run `lake env lean W104TopKResidual.lean` under official Lean `v4.19.0`.
8. **Track 8 — Gate v3.1 Hardening** (`w104_hardened_verifier_v3_1.py`, `w103_exact_gcd_verifier.cpp`, `w103_fast_fan_engine.cpp`, `w102_beyond_ge100_hard_certificates.json`, `track8_gate_v3_1_report.json`):
   - Full `32/32` Wave 102 dual-mode C++/Python parity PASS + `--mode topk` scope enforcement (`11/11` tests PASS).
9. **Track 9 — Provenance Manifest v8** (`w104_provenance_manifest_v8.py`, `track9_provenance_v8_report.json`):
   - 9-checkpoint verified lineage (`BASE` through Wave 103 Codex `9e7f61a`) + full dynamic package inventory auth against `MANIFEST_SHA256.json`.
10. **Track 10 — Red-Team Gate v4** (`w104_redteam_gate_v4.py`, `track10_redteam_v4_report.json`):
    - `10/10` live executable mutations (`MUT-67..MUT-76`) killed with `10/10` unique `W104_ERR_*` codes on `-B` and `-BO`.

## Clean-Room Verification Commands
```bash
python3 -B w104_master_regression.py
python3 -BO w104_master_regression.py
# External Lean v4.19.0 kernel check (not installed on sandbox VM):
lake env lean W104TopKResidual.lean
```
