# Erdős Problem #203 — Wave 43 Mega-Swarm & Independent Adversarial Councils

**Status:** Erdős Problem #203 remains **OPEN**. All numerical budgets and period eliminations apply strictly to the finite pure periodic covering model (`S = 10^24`, exact integers / `fractions.Fraction`, `python3 -B -O`, zero bare `assert`s). **`RELEASE` baselines strictly untouched** (`16,652` W18B-01, `10,169` W16, `LB = 8,841` W19B-01, `2.839099` W21B-01).

## Independent Council Verdicts
- **W43-C1 (Direction 1 — `1 <= L <= 3,000,000`):** **PASS**
  - Exact partition: `2,000,000` (W42) + `1,143` (W43-S1, `S_known >= 0.95`) + `332,952` (W43-S2) + `332,961` (W43-S3) + `332,944` (W43-S4) = **`3,000,000 / 3,000,000`** (`0` gaps, `0` overlaps, `P = 6,000,000`).
- **W43-C2 (Direction 2 — `L = 8,648,640,000`, `d(L) = 1,920`, `G_{720}`, `core_cmax_joint_v2`):** **PASS**
  - **`L = 8,648,640,000`** (`d(L) = 1,600`, `9,287` bits): `C8_41_73 @ cut=5000` = `135540968347/142702560000 ≈ 0.949814554` (`timed_out = 0`, `0/5,131` LTE mismatches, 80/80 factors pairwise coprime).
  - **`L = 5,881,075,200`** (`d(L) = 1,920`, `10,820` bits): `C8_41_73 @ cut=5000` = `1379662884851/1399695897600 ≈ 0.985687596` (`timed_out = 0`, `0/5,131` LTE mismatches, 80/80 factors pairwise coprime).
  - **`core_cmax_joint_v2.cpp`:** 1-step monotonicity/submodular lookahead audited sound; `12` random trials (`48` queries) vs unpruned brute force = `0` mismatches; `1.47B C9_41_73_61` = `3462860633317/3534946272000 ≈ 0.979607713`; `4.324B C8_41_73` = `12702778871/13378365000 ≈ 0.949501592`.
  - **`G_{720}`** (`82` bits, `15` primes): adds `17, 97, 577` over `G_{360}` (Wave 44 `GO` target). `G_{540}` and `G_{1080}` marked `STOP`.
- **W43-C3 (Direction 3 — Infinite Theorems & `q=23, N=44`):** **PASS**
  - **`8×8 F_8(m)`:** 100% exception-free NO COVER for all `q >= 17` (and all `q >= 11` with `m != 1`).
  - **`11×11 H_{11}(m) = 0`:** 100% exception-free NO COVER for all `q >= 13`.
  - **`q = 23, N = 44`:** Complete `765/765` `S_4`-orbit classification (`761` `H != 0` + `1` `M_2->M_4` + `3` explicit cover witnesses `529/529`).
  - **`10×10 F_{10}(m)` probe:** 4 large GCD primes `{313, 3847, 68227, 6935538662183}` closed; explicit cover witness at `q = 19, m in {2, 10}` (`361/361`).

## Reproduction
Run `python3 -B -O run_all_verifiers.py` from this archive root to verify partition arithmetic, exact `G_L` Fermat/divisibility checks, and zero bare `assert`s across all bundled Python scripts.
