# Erdos Problem #203 — Wave 41 Mega-Swarm & Independent Adversarial Councils

**Status Guardrail:** Erdos Problem #203 remains **OPEN**. All numerical bounds and period eliminations in this bundle apply strictly to the finite pure periodic covering model (`S = 10^24`, exact integers and `fractions.Fraction`, `python3 -B -O`, zero bare `assert`s). All `RELEASE` baselines (`16,652`, `10,169`, `LB = 8,841`, `2.839099`) are strictly untouched.

## Executive Summary of Audited Verdicts

### Direction 1 — 100% Unconditional All-Prime Closure of `1 <= L <= 1,000,000` (Council 1: `PASS`)
- **`[1, 500,000]` (`500,000` integers):** Upgraded to 100% unconditional `PASS` after independently re-certifying all `331/331` Wave 39 periods (`S_known >= 0.98`, `0` breaches, tightest `L = 327,600`: `247003/262080 ≈ 0.942472`).
- **`(500,000, 1,000,000]`, `S_known >= 1.0` (`285` integers):** Certified `< 1` in Wave 40 (`145` in `(500k, 750k]` + `140` in `(750k, 1M]`).
- **`(500,000, 1,000,000]`, `S_known in [0.95, 1.0)` (`292` integers):** All `292/292` certified `< 1` (`0` breaches, tightest `L = 966,000`: `9551737/11592000 ≈ 0.823994`).
- **`(500,000, 750,000]`, `S_known < 0.95` (`249,710` integers):** `231,713` Stage-A + `16,898` Stage-A2 hybrid + `1,099` full GMP Stage-B (`0` breaches, worst `L = 733,320`: `25801/27160 ≈ 0.949963`).
- **`(750,000, 1,000,000]`, `S_known < 0.95` (`249,713` integers):** `231,022` Stage-A + `13,647` Stage-A2 hybrid + `5,044` full GMP Stage-B (`0` breaches, worst `L = 900,000`: `213667/225000 ≈ 0.949631`).
- **Exact Partition Sum:** `500,000 + 285 + 292 + 249,710 + 249,713 == 1,000,000` (`0` overlaps, `0` gaps).

### Direction 2 — 10-Core `M_1 = 180` C++ Joint Engine, `L = 1.47B` & Breaking `L > 2e9` (`L = 2.16B`) (Council 2: `PASS`)
- **`C_10 = {5,7,11,13,19,23,31,37,73,61}` (`M_1 = 180, M_2 = 11`):** Zero torus blowup (`ord(73)=36`, `ord(61)=60`; note `ord(41)=40` expands `M_1` to `360`). Differential fuzz vs unpruned brute force: `18/18` exact matches.
- **`L = 1,081,080,000` (`6,333`-bit `G_L`):** `C_10, cut=5000` = `75726020789/80160080000 ≈ 0.944685` (`< 0.945`, margin `+5.5315%`).
- **`L = 1,470,268,800` (`8,527`-bit `G_L`, `d(L)=1,536`):** `C_10, cut=5000` = `28410107588293/28868727888000 ≈ 0.984114` (`< 0.985`, margin `+1.5886%`).
- **`L = 2,162,160,000` (`7,161`-bit `G_L`, `d(L)=1,280`, `> 2e9`):** Exact 64-factor coprime split `strip_210(G_{2L_0}) == strip_210(G_{L_0}) * F_1 * F_{23}` verified; `C_10, cut=5000` = `2462400324983/2597186592000 ≈ 0.948103` (`< 0.950`, margin `+5.1897%`).

### Direction 3 — Legendre Identity, Universal Even-k Cover, Odd-k `q >= k+2` & Exception-Free `7x7` (Council 3: `PASS` / `REPAIRED PASS`)
- **Legendre Identity:** `H_k(m) = (1-m)^{k-1} P_{k-1}((1+m)/(1-m))` verified exact over `Q[m]` for `k = 1..12`.
- **Universal Even-`k` (`m = -1`) Explicit Cover:** Verified 100% distinctness and `(2r)^2/(2r)^2` covering across `r = 1..6`, including all `10` edge cases `2r <= q <= 4r - 3`.
- **General Odd-`k` Parity Theorem:** Sharpened from `q > 2k` to **`q >= k + 2`** (explicitly verified at `k = 9, q = 11`).
- **`7x7` Infinite `H`-Blind Theorem (`H_7(m) = 0`):** **UPGRADED TO 100% EXCEPTION-FREE CLOSURE FOR ALL PRIMES `q >= 13`** after Council 3 closed `(q = 479, m in {112, 278})` via `M_2 -> M_4` (`rk=5/5`) and `M_3 -> M_6` (`rk=5/5`).
- **`6x6` Irreducible Branch `F(m) = m^4 + 24m^3 + 76m^2 + 24m + 1`:** Explicit `36/36` covers at `q = 11` (`m = 2, 6`); `0` covers for `17 <= q <= 199`; resultant prime roots confirmed at `q = 331` (`[34, 175, 185, 244]`) and `q = 14,551` (`[8770, 12409]`).
- **`q = 23, N = 44` `H = 0` Census:** `6,111` ordered (`765` `S_4`-orbits, `4` strictly `S_4`-invariant), `166` canonical `d <= 4` cases.

## Verification
Run from the extracted bundle root:
```bash
python3 -B -O run_all_verifiers.py
sha256sum -c SHA256SUMS.txt
```
