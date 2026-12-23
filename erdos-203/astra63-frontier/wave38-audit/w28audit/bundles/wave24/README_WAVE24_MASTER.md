# Erdős Problem #203 — Wave 24 Mega-Swarm Master Results (10/10, 145 Cumulative Subagents)

Status: **Erdős Problem #203 remains OPEN.** No GitHub push or external submission performed.
All arithmetic across Wave 24 scripts is exact pure-integer / `__int128` / `Fraction` (`0` floats).

## 1. RELEASE Baselines (Unchanged, Pure/Noncube vs Cube Strictly Separate)
- Pure `i_p <= 2` Repaired Path I (`RELEASE`, W18B-01): `F(i_p <= 2) >= 16,652`
- Pure `i_p <= 3` Path G (`RELEASE`, W16): `F(i_p <= 3) >= 10,169`
- Unconditional Cube `225k + p=37` (`RELEASE`, W19B-01 / Council C): `LB = 8,841` (`N_eff = 8,840`, conditional `8,847`, census `123,268` orders)
- Zero-New-Assumption Global `B0b` (`RELEASE`, Council E `W21B-01`): `2.839099` (`2839098056212535176474457 / 10^24`)
- Hardened Release Gate (`verify_v20_hardened.py`, `W22A-03`): `19/19` negative mutations rejected

## 2. Critical Cross-Model Double-Counting Correction (`W24A-04`)
In the Wave 23 README, stacking Model A `W23A-01 - W20A-02` (`-556906118993590173248` = `-0.000557`) onto Model B + `W23C-02` was cross-model double-counting (`W23A-01` is Model A `0.035512`, whereas inside Model B `W21A-02`, `q=29` is already `0.034473`).
Wave 24 removes that term completely and builds a strictly **zero-double-counting Model B ledger**.

## 3. Exact Zero-Double-Counting Model B Ledger (`S = 10^24`)
- Model B + `W23C-02` ON (clean, zero double-count): `2651420639209236067840610` (`2.651421`)
- `W24A-04` `M_1` exact `(A,B)-rho` on `[29, 97]` (`q=31, 53, 83` Scarf active): `-14921330572283509768684` (`-0.014921`) -> **`2636499308636952558071926` (`2.636500`)**
- `W24A-01` exact `(A,B)-rho` on `[101, 250]` (28 primes, 28/28 active): `-23593269345328487350973` (`-0.023593`)
- `W24A-02` exact `(A,B)-rho` on `(250, 500]` (42 primes, 31/42 active): `-5061369307181070721155` (`-0.005061`)
- `W24A-03` exact `(A,B)-rho` on `(500, 1000]` (73 primes, 1/73 active: `q=521`): `-26045601091724855748` (`-0.000026`)
- `W24A-03` exact `(A,B)-rho` on `(1000, 2000]` (135 primes, 0/135 active): `0`
- Model B after Track A: **`2607818624383351275144050` (`2.607819`)**
- `W24C-01` 1D head DFT `(5|e, 7|e)` on `(2000, 6000]` (480 primes): `-4157270727084605718918` (`-0.004157`)
- `W24C-02` 1D head DFT `(5|e, 7|e)` on `(6000, 15187)` (989 primes): `-1047429196799644858857` (`-0.001047`)
- **Final Zero-Double-Counting Model B Total (Wave 24)**: **`2602613924459467024566275` (`2.602614`)**
  - Net drop vs clean Wave 23 Model B (`2.651421`): **`-0.048807`** (`-48806714749769043274335 / 10^24`)
  - Net drop vs `W22C-01` Model B baseline (`2.695824`): **`-0.093210`**
  - Net drop vs `RELEASE` `B0b` (`2.839099`): **`-0.236485`** (note: Model B stays an independent track pending full end-to-end release-gate integration)

## 4. Track B — Model A Multiset `v_q(v_q-1)` Audit & `q=31` `30M` Extension (Separate from Model B)
- `W24B-01` (`q=37`, `alpha_H` tightening): `I_p` tightened `0.030193` (`-1.9170%` vs Scarf `0.030783`); multiset `w_p = v_q * I_p` head + off-diag excess absorbed `0.030658` (`-0.4046%` vs Scarf; `e > 5M` tail residual remains `I_p`-weighted).
- `W24B-02` (`q=29`, `D_prior=1`, full head + tail): `PASS_BEATS_SCARF_BOTH_WEIGHTINGS` — `I_p` tightened `0.033656` (`-6.6887%`), multiset `w_p` `0.033702` (`-6.5629%`) vs Scarf `0.036069`.
- `W24B-03` (`q=31`, cutoff extended `5M -> 30M`, `n_surv = 2,250`, `tail_rem` cut `-44.21%`):
  - `dp1_all_sxs_exact_full_diag_sub`: **`0.018819`** (`-39.0555%` vs unif `0.030880`, `-38.5099%` vs rho `0.030606`); `v_q >= 2` excess only `0.0000017757`.

## 5. Track C Soundness Proof (`W24C-03`)
- Proved positive-coefficient 4-state formula (`lambda(s,t) in {17/20, 1}`), verified `1,469/1,469` rows of `w23b04`, verified inclusion-exclusion trap counterexample (`61.6` vs `54.4`).
- `aff^{(35)}` split on `(2000, 15187)` caps at `0.000024885` post-charge — recommended to skip.
