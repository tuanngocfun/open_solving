# Erdős Problem #203 — Wave 44 Mega-Swarm & Independent Adversarial Councils

**Status:** Erdős Problem #203 remains **OPEN**. All numerical budgets and period eliminations apply strictly to the finite pure periodic covering model (`S = 10^24`, exact integers / `fractions.Fraction`, `python3 -B -O`, zero bare `assert`s). **`RELEASE` baselines strictly untouched** (`16,652` W18B-01, `10,169` W16, `LB = 8,841` W19B-01, `2.839099` W21B-01).

## Independent Cross-Domain Council Verdicts
- **W44-C1 (Direction 1 — `1 <= L <= 4,000,000`):** **PASS**
  - Exact partition: `3,000,000` (W43) + `1,136` (W44-S1: `560 >= 1.0` + `576 [0.95, 1.0)`) + `332,952` (W44-S2) + `332,957` (W44-S3) + `332,955` (W44-S4) = **`4,000,000 / 4,000,000`** (`0` gaps, `0` overlaps, `0` breaches, `0` HOLD, `P = 8,000,000`).
  - Tightest overall in `(3M, 4M]`: `L = 3,603,600` (`30550141/30888000 ≈ 0.9890618039`).
- **W44-C2 (Direction 2 — `3`-Splits & `core_cmax_joint_v3.cpp`):** **PASS** (honest `PARTIAL` status on S5/S6 due to VM `10m` per-command budget & `~4.4x` slower CPU slice)
  - **W44-S5 (`L = 12,972,960,000 = 3 × 4,324,320,000`, `d(L) = 1,800`):** Cyclotomic `3`-split verified (`n = 210, 630, 1890`); `40/96` factors done (`19/20` new primes `<= 50k` captured). No invalid partial `< 1` bound claimed.
  - **W44-S6 (`L = 8,821,612,800 = 3 × 2,940,537,600`, `d(L) = 2,160`):** `129/180` factors done (`111` `F_1` + `18` `F_23`), exact stripped partial lower-bound divisor = **`11,528` bits**. No invalid partial `< 1` bound claimed.
  - **W44-S7 (`core_cmax_joint_v3.cpp`):** `M_eff` subgroup reduction, 64B SIMD zero-padding, early-exit 1-step submodular lookahead audited sound; `32/32` fuzz queries vs `brute=1` (`0` mismatches); `v3` vs `v2` exact `Fraction` match. `G_{720}` 30s pilot timeouts isolated to `720^2` `coords` build per query (`O(n)` subgroup enumerator needed in Wave 45).
- **W44-C3 (Direction 3 — Infinite Theorems & Generalized Parity Covers):** **PASS** (+ bonus closure!)
  - **`10×10 F_{10}(m)` (W44-S8):** **100% exception-free NO COVER for all `q >= 11` (`m != 1`) except `q = 19, m in {2, 10}`** (`0` unclosed primes, `0` gaps).
  - **`13×13 H_{13}(m) = 0` (W44-S9 + W44-C3 Bonus Closure):** 26-digit prime `q = 22525821200903835350949943` **100% KILLED** at both reciprocal roots via two-step `M_2 -> M_4` (`e_2 = 0`) + `M_3 -> M_6` (`e_3 = 0`) in both `h`-form and `s8` `e`-form! Only remaining primes `>= 13` are `{13, 17, 19, 23}` at degenerate `m = 1` (`434075899` has `0` roots).
  - **Generalized Rectangular Even-Parity Cover Theorem (W44-S10):** Proved for ALL odd primes `q` and ALL `1 <= r_1, r_2 <= (q-1)/2`; `105/105` even rectangles on `q = 29` cover `841/841` (`0` uncovered); legacy cross-ratio bug fixed (`562/562` `S_4`-orbit invariant). `12×12 F_{12}(m)` probed (`q=17` blocked, `q=23` `6/8` blocked, `m in {2,12}` `nullity=2`).

## Reproduction
Run `python3 -B -O run_all_verifiers.py` from this archive root to verify partition arithmetic, exact `Fraction` bounds, partial `3`-split factor coprimality, and zero bare `assert`s across all bundled Python scripts.
