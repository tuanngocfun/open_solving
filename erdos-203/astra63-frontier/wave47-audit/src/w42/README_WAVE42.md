# Erdős Problem #203 — Wave 42 Mega-Swarm & Independent Adversarial Councils

**Status:** Erdős Problem #203 remains **OPEN**. All period eliminations and density upper bounds apply strictly to the finite pure periodic covering model (`S = 10^24`, exact integers / `fractions.Fraction`, `python3 -B -O`, zero bare `assert`s).
**RELEASE Baselines Untouched:** `16,652` (W18B-01), `10,169` (W16), `LB = 8,841` (W19B-01), `2.839099` (W21B-01).

## 1. Direction 1 — 100% Unconditional All-Prime Closure of `1 <= L <= 2,000,000` (Council 1: PASS)
- **Exact Partition (`2,000,000 / 2,000,000`, `0` gaps, `0` overlaps, `P = 4,000,000`, `283,144` primes in `[5, 4M]`, `189,590` with `e_p <= 2M`):**
  - `[1, 1,000,000]` (Wave 41 verified): `1,000,000`
  - `(1,000,000, 2,000,000]` `S_known >= 0.95` (W42-S1): `1,163` (`561` `>= 1.0` + `602` `[0.95, 1.0)`), all `1,163/1,163` certified `< 1` via GMP `G_L` + `factorfree.py --cut 1000` (`0` breaches, `0` HOLD). Tightest: `L = 1,965,600` (`849349/873600 ≈ 0.972240`).
  - `(1,000,000, 1,333,333]` `< 0.95` (W42-S2): `332,944` (`308,016` Stage-A + `21,671` Stage-A2(25k) + `2,374` Stage-A2(60k) + `883` GMP Stage-B; all borderlines exact-verified in `Fraction`/`mpq_class`).
  - `(1,333,333, 1,666,666]` `< 0.95` (W42-S3): `332,946` (`307,170` Stage-A + `20,173` Stage-A2(40k) + `5,603` GMP Stage-B; all `493 + 332` borderlines exact-verified in `mpq_class`).
  - `(1,666,666, 2,000,000]` `< 0.95` (W42-S4): `332,947` (`306,472` Stage-A + `19,303` Stage-A2(30k) + `5,617` Stage-A2b(60k) + `931` Stage-A2c(120k) + `624` GMP Stage-B; all `375 + 460` borderlines exact-verified in `Fraction`).

## 2. Direction 2 — Breaking `L > 4×10^9`, `d(L) = 1,728` Record & `G_{180}/G_{360}` Core Classification (Council 2: PASS / REPAIRED PASS on S5 bound)
- **`L = 4,324,320,000 = 2^8·3^3·5^4·7·11·13` (`d(L) = 1,440`, W42-S5 + W42-C2):**
  - Exact `8,281`-bit `G_{4,324,320,000}` (`g_4324m.txt`, 72 split factors reconstructed identically, `0/5,131` LTE mismatches `<= 50,000`).
  - Council-verified `C_10` (`M_1 = 180, M_2 = 11`) exact bounds (REPAIRED PASS — replaces W42-S5's `0.950875` by Council 2's dual-engine consensus conservative bound):
    - `cut = 1000`: `101829910783/107026920000 ≈ 0.951442` (margin `+4.8558%`)
    - `cut = 5000`: `74129444886449/77915597760000 ≈ 0.951407` (margin `+4.8593%`)
- **`L = 2,940,537,600 = 2^8·3^3·5^2·7·11·13·17` (`d(L) = 1,728` — new divisor-count record, W42-S6 + W42-C2):**
  - Exact `9,624`-bit `G_{2,940,537,600}` (`g_2940m.txt`, 72 split factors reconstructed identically, `0/5,131` LTE mismatches `<= 50,000`).
  - `C_8` (`M_1 = 180`, `cut = 5000`): `6613803761443/6662014128000 ≈ 0.992763` (margin `+0.7237%`).
  - `C_10` (`M_1 = 180`, `cut = 5000`): `171043615690643/173212367328000 ≈ 0.987479` (margin `+1.2521%`).
  - **`C8_41_73` (`M_1 = 360`, `cut = 5000`): `56893003207501/57737455776000 ≈ 0.985374` (margin `+1.4626%`, `9.46s`).**
- **`G_{180}` / `G_{360}` Exact Classification (W42-S7 + W42-C2):**
  - `G_{180} = 439,564,261,361,225 = 5^2·7·11·13·19·31·37·61·73·181` (10 primes).
  - `G_{360} = 4,343,334,466,510,264,225 = G_{180}·41·241` (12 primes).
  - `C8_41_73` (`M_1 = 360, M_2 = 11`, `cv_min = 40103/71280`, `cv_max = 11287/17820`) verified on `1.081B` (`33634338817/35675640000 ≈ 0.942782`) and `1.470B` (`170096468566693/173212367328000 ≈ 0.982011`). `C_max(180)` (`+181`) and `C8_41_61` marked `STOP`.

## 3. Direction 3 — Infinite Exception-Free Theorems & Even-`k` Obstruction (Council 3: PASS)
- **`6×6` `F_6(m) = m^4+24m^3+76m^2+24m+1` (W42-S8):** 100% exception-free NO COVER for ALL `q >= 13` (sole exception `q = 11, m ∈ {2, 6}`). Resultant primes `31`, `331` (via `M_4` + `M_6` double-root obstruction), and `14551` unconditionally closed.
- **`9×9` `H_9(m) = 0` (W42-S9):** 100% exception-free NO COVER for ALL `q >= 11`. Sole surviving reciprocal pair `(q = 945431, m ∈ {114726, 718340})` unconditionally closed via `M_2 -> M_4` and `M_3 -> M_6` (`rk = 5/5`).
- **Universal Even-`k` `M_2 -> M_4` Obstruction (`k = 4, 6, 8, 10`) & `q = 23, N = 44` Orbits (W42-S10):** `F_k(m) = H_k(m)/(m+1)` irreducible over `Q`, `rk(M_2) = 3/4`, `rhs_4 ∉ col(M_4)` for all `k ∈ {4,6,8,10}`. On `q = 23, N = 44` (`765` `S_4`-orbits): `761/765` eliminated by `S_4` `H ≠ 0`, `1/4` strictly `H`-blind (`(11,11,11,11,3)`) eliminated by `M_2 -> M_4`, leaving exactly `3` strictly `H`-blind orbits (`(11,11,11,11,2)`, `(13,13,13,5,2)`, `(17,9,9,9,2)`).
