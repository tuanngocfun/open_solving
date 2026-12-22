# Erdős Problem #203 — Wave 20A Master Release & Optimization Package

- Problem Status: **OPEN**
- Wave 20A Subagents: **10 / 10 completed** (platform cap = 10 parallel/turn)
- Cumulative Subagents (Waves 16–20A): **105**
- No GitHub push or external submission performed.
- Pure/Noncube and Cube records are strictly separated.

## 1. Clean Release Bundle Verified (Goal 2 — W20A-09 & W20A-10)
- `verify_release_bundle_v20.py` (`python3 -O`): EXIT_CODE=0, `0` bare asserts, `4/4` negative mutations rejected (`tampered_sha256`, `non_release_status`, `pure_cube_leakage`, `bad_prime_count`).
- Base package checksums verified: `wave16_pkg` `14/14`, `wave17_pkg` `19/19`, `wave18_pkg` `19/19`, `wave19_pkg` `24/24` (76/76 OK).
- Included FULL `RELEASE` artifacts:
  - Pure `i_p <= 2` Repaired Path I: **`F(i_p <= 2) >= 16,652`** (Wave 18B-01)
  - Pure `i_p <= 3` Path G: **`F(i_p <= 3) >= 10,169`** (Wave 16)
  - Unconditional Cube `225k + p=37`: **`LB = 8,841`** (`40,000/40,000` GMP + `83,268/83,268` + `64/64` K_37, Wave 19B-01 FULL RELEASE)
  - Unified 100% Pure-Integer-Ball Global `B0b` (W19 baseline): **`3.068630`** (`1,763` primes `[29, 15187)` + `W19A-08` suffix `q_0=14,159 / 35,753`)
  - Joint `q=5,7` all-offset exact dual LP (W19A-05): `0.341916` (`delta=0.50`) / `0.308850` (`delta=0.60`)

## 2. Wave 20A Breakthrough Global `B0b` Reduction (`delta=3/20, M=385, S=10^24`)
- **ZERO-NEW-ASSUMPTION Conservative Total**: **`2.839099`** (`2839098056212535176474457` / `10^24`, down from W19 `3.068630` and W18 `3.329306` and W17 `3.357269`)
  - `q=5,7` (W18A-05): `0.563918` (`563918123605296027201127`)
  - `q=11..23` (`W20A-01` `D2+D4_all`): `0.353001` (`353001332979044961275204`, `-16.30%` vs W18A-05 `0.421762`)
  - `[29, 97]` (`W20A-02` `Unif`): `0.444848` (`444847672695821471880237`, `-12.61%` vs W19A-01 `0.509040`)
  - `[101, 250]` (`W20A-03` `MAX_RHO`): `0.399520` (`399519891762688037904022`, `-8.43%` vs W19A-02 `0.436321`)
  - `(250, 500]` (`W20A-04`): `0.272847` (`272846797643922109048716`, `-17.97%` vs W19A-02 `0.332624`)
  - `(500, 2000]` (`W19A-03`): `0.436654` (`436653585968857420074266`)
  - `(2000, 10000]` (`W19A-04`): `0.237831` (`237830419966146656780363`)
  - `(10000, 15187)` (`W19A-04`): `0.030496` (`30495425235758492310522`)
  - Suffix `>= 15,187` (`W19A-08`, `prefix=101`): `0.099985` (`99984806355000000000000`)
- **Diagnostic Stratified-`rho` Sensitivity** (requires single-prime `rho` orbit certification before promotion): **`2.791021`** (`2791020933853001343636634` / `10^24`).

## 3. Structural Audit & Joint(5,7) 5-Group Dual-LP Breakthrough (Goals 1 & 3)
- `W20A-05` Structural Floor Audit: **NO** pure single-prime-plus-`Joint(5,7)` scheme can push `Head + [29, 500]` below `1.0` via parameter tuning (`93.12%` of `[29, 500]` BBMST mass is untruncated tail; `charge_den=51/100` adds `+96.08%`).
- `W20A-06` Wide-Delta 4-Group Dual-LP Sweep (17 deltas in `[0.10, 0.75]`, `34,272` state checks, `0` violations): U-shaped optimum confirmed at `delta = 3/5 (0.600)` (`0.308850`).
- `W20A-07` Coupled Global `B0b` Re-Opt: Raising `delta_57 > 0.15` **strictly worsens** coupled global `B0b` (at `0.50`, tail inflation `+1.828423` is `8.2x` larger than `Joint(5,7)` saving `-0.222002`). Model B at `delta_57 = 0.15` projects `2.993303` (against W19 baseline) if `M=385` DFT is re-weighted.
- `W20A-08` 5-Group Dual-Space Cutting-Plane LP (`8,064` states, `0.37s`/`0.50s`, exact `Fraction` verified over all 8,064 states): **`0.329838`** @ `delta=0.50` (`-3.53%` vs W19A-05), **`0.305229`** @ `0.55` (`-4.36%`), **`0.288727`** @ `0.60` (`-6.52%`, `-37.77%` vs W18 Scarf).
