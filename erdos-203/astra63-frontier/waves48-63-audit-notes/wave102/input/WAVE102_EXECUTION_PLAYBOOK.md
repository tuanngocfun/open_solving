# Erdős Problem #203 — Wave 102 Execution Playbook
**Package**: `erdos203_wave102_hard_frontier_and_h3_gate_v2`  
**Governance Status**: `CANDIDATE_WAVE102_PENDING_CODEX_AUDIT`  
**Parent Ratified Checkpoint**: Wave 101 Codex RELEASE at `c66d7a22aaa848c04c52fe5e94de87047c4474e9` (`557/557` GE100 finite pure-cover cohort COMPLETE).  
**Locked Invariants**: `Erdős #203 = OPEN`, `PR #2 = DRAFT/HOLD`, `Issue #3 = OPEN`, `Issue #4 = OPEN`, `Batch 1B = NOT_EXECUTED`, default branch `erdos-203-binomial-hybrids` untouched at `b4437020f3761252f5f7538008176fa3496f2009`.

## Four Wave 102 Pillars
1. **Beyond-GE100 Hard Frontier & `k*N_17` / `N_19` Register**
   - `w102_beyond_ge100_hard_certificates.json`: `32` strictly Beyond-GE100 (`L > 11,000,000`, guaranteed disjoint from GE100's `[1..10.7M]` window) certified finite pure-cover periods (`#P_L` up to `179` at `L = 24,324,300`, `2,374` bits, smashing GE100's `#P_L = 154` ceiling by `+25` primes; `4,962` prime-power valuations; `1,354` unique deterministic primes; `29` width-2 + `3` width-3; margins `+1..+162`).
   - `w102_n17_n19_factorization_register.json`: `16/16` completely factored `k*N_17` & `N_19 = lcm(1..19) = 232,792,560` (`4,697` bits, `#P_L = 322`) periods verified via GMP + PARI/GP (marked `FACTORED_OPEN_FRONTIER_PENDING_DEEPER_FAN` because width-2/3/4 on `grid_1x1` did not yet certify `1*N_17` or `N_19`).
   - `w102_scaling_stress_summary.json`: Exhaustive 17-smooth `L <= 50M` (`10,082` candidates) + super-dense scaling stress up to `#P_L(<=1M) = 1,424` (`ultra_hp19`).
2. **Issue #4 H3 Algebraic Obstruction Clean-Room Repair & All-k Step 2 Proof**
   - `w102_h3_local_algebra_repaired.py`: Pure stdlib clean-room repair of P0-1 (`11/11` PASS), P0-2 (`3,190/3,190` exact over `q in {5..31}`), and P0-3 (`250/250` random match vs direct 4-polynomial oracle), fixing every counterexample flagged in `LOCAL_ALGEBRA_AUDIT.md`.
   - `w102_h3_allk_step2_derivation.py`: SymPy + `fractions.Fraction` symbolic proof of $\det([V(c), V(c-2r), W(c)]) = -r(2r+1)$ (independent of $c$) and $[\varepsilon^1]\det([B, C, D]) = 2r^2(2r+1)$, isolating singular loci $p \mid r(2r+1)$ for all $r = k - 1 \ge 1$ (`r = 1..12` verified).
3. **Hardened General Verification Gate v2 & Hybrid Obstruction + Lean 4 Blueprint**
   - `w102_exact_gcd_verifier.cpp` + `w102_fast_fan_engine.cpp` + `w102_hardened_verifier_v2.py`: Closes 100% of the Wave 101 general-gate counterexample observed by Codex (mandatory full-integer GMP `prod(p^v) == G(L)`, 100% fan recomputation without sampling, strict `type(x) is int`, exact summary-vs-rows binding).
   - `w102_hybrid_obstruction_summary.json`: Proved Out-of-Pool Perturbation Lemma + `14/14` verified hybrid obstruction tests.
   - `W102FanBound.lean`: Zero-Mathlib Lean 4 `v4.19.0` formalization matching `Period17.lean` (`0` `sorry`, `0` `axiom`). **Note**: `lean` is not installed on the build VM; compile in a Lean `v4.19.0` environment via `lake env lean W102FanBound.lean`.
4. **Portable Provenance Manifest v6 & Red-Team Gate v2**
   - `w102_provenance_manifest_v6.py`: Portable relative paths only (`0` absolute `/tmp` or `/working_dir` paths), 7-checkpoint lineage through `c66d7a22aaa848c04c52fe5e94de87047c4474e9`.
   - `w102_redteam_gate_v2.py`: `8/8` live mutations (`MUT-49..MUT-56`) killed with `8/8` unique `W102_ERR_*` codes.

## Reproducible Verification Commands
```bash
# 1. Compile zero-warning C++17+GMP engines
g++ -O3 -std=c++17 -Wall -Wextra -Werror w102_exact_gcd_verifier.cpp -o /tmp/w102_exact_gcd_verifier -lgmp
g++ -O3 -std=c++17 -Wall -Wextra -Werror w102_fast_fan_engine.cpp -o /tmp/w102_fast_fan_engine -lgmp

# 2. Full end-to-end hardened verification of all 32 Beyond-GE100 certificates (~65s)
python3 -B w102_hardened_verifier_v2.py \
  --gcd-bin /tmp/w102_exact_gcd_verifier \
  --fan-bin /tmp/w102_fast_fan_engine \
  w102_beyond_ge100_hard_certificates.json

# 3. Full master regression suite under both -B and -BO
python3 -B test_w102_master_regression.py
python3 -BO test_w102_master_regression.py
```
