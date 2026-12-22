# Erdős Problem #203 — Wave 17 (A+B) Swarm Results (10/10 Subagents, 75 Cumulative)

Status: Erdős Problem #203 remains **OPEN**. No external push/submission performed.

## Certified Records (Strictly Separated)
1. **Pure `i_p <= 2` (Path I)**: **`F(i_p <= 2) >= 16,654`** (`+273` over Wave 15 Path F `16,381`).
   - Strictly pairwise-coprime 5-anchor sound W2 stack: `[71 (5*7), 2663 (11^3), 11783 (43*137), 15959 (79*101), 16007 (53*151)]` (`gcd(e_i, 144) == 1`, `gcd(e_i, e_j) == 1`, 0 collisions).
   - `P = 1,500,000, H = 15,000,000`, full `576/576` exact integer ledger (`0` bare asserts, `0` floats, `10/10` O(N^2) BF parity), binding `idx=358` `ENV1` (`min_eff=16,653`, min conservative horizon gap `517`).
2. **Unconditional Cube (`225k + p=37`, 192 sub-orbits)**: **`LB = 8,847`** (`+383` over Wave 16 `8,464`).
   - `e_cut = 225,000` universal census: `83,268` `raw_exc` orders (`12,568` delta orders factored to cofactor `== 1`, `0` unfactored, `0` missing), `12,546` distinct verified primes (`1,885` new), `16/16` orbits alone gave `LB = 8,692`.
   - Adding free anchor `p=37` (`e=36`, exact `K_37` stabilizer quotient `|Q_37|=5,184`, `excluded_p37_count == 1`) lifts `192/192` sub-orbits to `LB = 8,847` (`N_eff=8,840`, `reserved_anchors=6`, worst `rep=[0,0,3,9,0], r37=3`, margin `14,299,248,454,780`).
3. **Pure `i_p <= 3` (Wave 16 Path G)**: `F(i_p <= 3) >= 10,169` (sound parity theorem proved: no `i_p=3` prime can have `gcd(e,2)=1`; `W2(71)+W2(2663)` cleanly lifts `i_p<=3` to `>= 10,221` on top-10 phases).

## Cardinality-Free `B0b` / BBMST Breakthroughs (`S = 10^24` exact directed rounding)
- **Heavy-16 `[29, 97]` (`M=385` integer complex ball DFT `B=10^40` + `rho_exact` + affine)**: **`0.638028`** (`-17.47%` vs Wave 16 `0.773042`, `-91.0%` vs Codex `7.085051`).
- **Mid-Band `(500, 2000]` (`208` primes, `M=385, d500, rho_exact, affine`)**: **`0.447833`** (`-19.37%` vs `0.555384`); **`(2000, 10000]` (`926` primes)**: **`0.237830`** (`-14.56%` vs `0.278360`). Updated `MID [101, 17483) = 1.605614`, `MID + SUF = 1.705603`.
- **Rigorous Scarf `mu_hi` + KKT Schedule**: Proved exact concavity/monotonicity trap (`mu* = M2_hi / (2*delta)`); certified `q >= 29` drops `2.731678 -> 2.349460` (`-13.99%`), Heavy-16 `0.877294 -> 0.704653` (`-19.68%`) on `M=35` baseline.
- **Head `q = 5..23` Coset-Resolved `C_q` + Wheel + Affine**: Uniform `delta=0.15` drops `2.209271 -> 1.013639` (`-54.12%`); Standard `(30,22,15)` `dmax=5000` -> `0.902287`; Aggressive `(45,35,22)` -> **`0.837787`** (`q=5, 7` remain 42.8% of Head).
