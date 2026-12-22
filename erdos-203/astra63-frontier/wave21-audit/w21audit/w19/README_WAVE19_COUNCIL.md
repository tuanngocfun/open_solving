# Erdős Problem #203 — Wave 19A + 19B Council Results

- Status of Erdős Problem #203: **OPEN**
- Wave 19 Subagents: **10 / 10 completed** (8 producers W19A-01..08 + 2 strictly separated red-team Council auditors W19B-01 Council C & W19B-02 Council D)
- Cumulative Subagents (Waves 16–19): **95**
- No GitHub push or external submission performed.
- Pure/Noncube and Cube records are kept strictly separate.

## Summary of Verdicts (Council C & Council D)

1. **Unconditional Cube `225k + p=37` (`LB = 8,841`) — PROMOTED TO FULL `RELEASE` (Council C / W19B-01)**
   - `W19A-06` sealed the final `e <= 40,000` gap: `order35000_pool.txt` (5,713 primes, `4..34,996`) + `fb.known_extra` (730 primes, `35,004..39,988`).
   - Deterministic primality & minimal joint order: `6,443 / 6,443` PASS.
   - Exact GMP primitive gcd cofactor census: `40,000 / 40,000` PASS (`0` failed, `0` missing primes, `0` `p^2 | R_prim(e)` orders).
   - Combined with `W18A-03` (`83,268 / 83,268` in `(40,000, 225,000]`) and `W18A-02` (`reserved_anchor_credit = 0`, `64/64` canonical `K_37` orbits, `worst z = 999985700751545220 / 10^18`): Unconditional Cube `LB = 8,841` (`N_eff = 8,840`, conditional all-6-present = `8,847`).

2. **Unified 100% Pure-Integer-Ball Global `B0b` Budget — `RELEASE` (Council D / W19B-02)**
   - Schedule: `delta = 3/20, D_r = 20/17, charge_den = 51/100, D_0 = 5184/2257, MAX_RHO = 756/383, M = 385, B = 10^40, S = 10^24`.
   - Exact prime coverage `[29, 15187)`: all `1,763` primes, `0` gaps, `0` double-counting.
   - Fixed old W16B-01 `complex128` precision shortfall (69/70 primes in `[101, 500]` had fallen below pure-integer ball bounds, max shortfall `6.690511e-17` at `q=109`).
   - Head `q=5..23` (W18A-05): `0.985680` (W17A-04 ref: `1.013639`)
   - Heavy-16 `[29, 97]` (`W19A-01`): `0.535279` (D2+D4) / `0.509040` (D2+D4+RatScarf)
   - Mid-Band `[101, 500]` (`W19A-02`): `0.807949` (D2+D4) / `0.768946` (D2+D4+RatScarf)
   - Mid-Band `(500, 2000]` (`W19A-03`): `0.436654` (D2+D4)
   - Upper Mid `(2000, 10000]` (`W19A-04`): `0.237831`
   - Upper Mid `(10000, 15187)` (`W19A-04`): `0.030496`
   - Suffix `>= 15,187` (`W19A-08`, `prefix=101`): `0.099985`
   - **TOTAL (W18A-05 head)**: `3.133872` (D2+D4) / **`3.068630`** (D2+D4+RatScarf, `-0.260677` / `-7.83%` vs W18 `3.329306`, `-0.288640` / `-8.60%` vs W17 `3.357269`).
   - **Bottleneck to `< 1.0`**: Gap `+2.068630` (`67.41%` cut needed). Head `q<=23` + `[29, 500]` = `2.263666` (`73.77%` of total).

3. **Deep Floating-Free `M=385` Suffix Wheel (`W19A-08`) — `RELEASE` (Council C / W19B-01)**
   - C++17 320-bit Garner CRT NTT, zero floats. `M=385, prefix=1009`: `q_0 = 14,159` (`< 0.10`), `q_0 = 35,753` (`< 0.05`), `0.038912200539` at `>= 50k`.
   - `M=5005` skipped (`SKIPPED_MEMORY_AND_RUNTIME_BUDGET`: >32 GB naive > 7 GB RAM).

4. **Joint `q=5,7` Arbitrary `(t_2, t_3)` Dual LP (`W19A-05`) — `RELEASE` (Council C / W19B-01)**
   - Disproved `t_2 = t_3 = 0` extremality.
   - Exact `Fraction` dual-LP certificate (2,016-var 4-group LP, all `(t_2, t_3, t_5, t_7)` and `|S_B|>=9028`): `0.341916` @ `delta=0.50` (`-26.30%` vs W18 Scarf `0.463935`), `0.319135` @ `delta=0.55`, `0.308850` @ `delta=0.60`.

5. **Joint `q=5,7,11` Triple-Block (`W19A-07`) — `RELEASE (NO-GO confirmed)` (Council C / W19B-01)**
   - `438` genuine rows, `2,185` branches (`e<=1M`); best all-offset Scarf `0.773035` @ `delta=0.50` (`+31.24%` worse than `Joint(5,7)+Sep(11)` `0.589040` / `0.584406`).

6. **Previously RELEASED Pure Records (Unchanged, Valid)**
   - Pure `i_p <= 2` Repaired Path I: `F(i_p <= 2) >= 16,652` (Wave 18B-01 RELEASE).
   - Pure `i_p <= 3` Wave 16 Path G: `F(i_p <= 3) >= 10,169` (`576/576` PASS).
   - 248,832-orbit `B0b` `rho_table.json` replay (W18A-08): UNCONDITIONAL.
