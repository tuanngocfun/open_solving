# Erdős Problem #203 — Wave 16 Swarm Results (10 Active Agents Executed, 65 Cumulative)

Pinned baseline: `tuanngocfun/open_solving` (`v9` commit `a199917f681b88b694f44e266bd4d7fb02974ae7`).
Status: **Erdős Problem #203 remains OPEN.** No GitHub push or external submission.

## Actual Agent Count (Honest Disclosure)
- Runtime limit per turn is 10 parallel subagents: **10/10 subagents completed** in Wave 16A (7) + Wave 16B (3), bringing cumulative subagents across Waves 14–16 to **65**.
- Wave 16C follow-up adversarial SHA-256 / AST / ledger audit was executed in `Self`.

## New Certified Records (`01_ip3_path_g_10169/`, `02_cube_200k_8464/`)
- **`F(i_p <= 3) >= 10,169`** (NEW global pure record, `+598` over Wave 14 Path D `9,571`): `CAP_F, beta=17`, `P=750k, H=10M`, `576/576` exact integer pass, `0` bare asserts, `0` floats, `10/10` BF parity on both Case 1 & Case 2, binding `phase=358` (`max_pass_N=10,168`, `val_N=999995296185371888`, `hor=2332 < w_last=3864`).
- **Unconditional Cube `e_cut=175,000` (`LB = 8,204`)**: Unified 2-worker `--full-rprim-census` **PASSED** (`56,252` orders, `8,166` nonempty, `0` missing, `0` unfactored, `16/16` orbits PASS, `368.09s`).
- **Unconditional Cube `e_cut=200,000` (`LB = 8,464`, `+260`)**: `14,448` delta orders factored to `rem==1` (`1,855` new distinct primes, total `10,661` verified primes covering `70,700` orders, `0` unfactored), worst orbit `(0,0,3,9,0)` at `999,990,958,845,217,390 / 10^18`.

## Cardinality-Free `B0b` / BBMST Breakthroughs (`03_midband_and_suffix/`)
- **New Smallest Certified Suffix Cutoff `q_0`** (coupled `C_eff = 27.984969` + uniform Dirichlet DFT wheel):
  - `M=35`: **`q_0 = 18,133`** (`0.099974072 < 0.10`, `-51.4%` vs `37,321`)
  - `M=385`: **`q_0 = 17,483`** (`0.099989462 < 0.10`, `-53.2%` vs `37,321`); `< 0.05` at `42,179`
- **Heavy-16 `[29, 97]` (`M=35` + exact surviving-head affine intersection)**: `0.8772941 -> 0.7730421` (`-11.88%`).
- **Mid-Band `[101, 500]` (`M=385`, `e<=5M/10M`, `dmax=500`, bucketed `rho_exact(A,B)`, affine)**: `1.213945 -> 0.877533` (`-27.71%`). Updated `MID [101, 17483) = 1.753694`.
- **New Exact Uniform `P^1(Z/l^k Z)` Transversality Lemma**: reduces `C_mod24` from `15.75` to `8.490066` (`1.8551x`) under equidistribution (pointwise worst-case still parallel, so tail application requires equidistribution theorem).
- **Scarf One-Sided Linear-Excess**: cuts Heavy-16 `-13.82%` (`0.8773 -> 0.7561`) with empirical `mu_q` (needs rigorous `mu_hi` upper bound). Raw Cantelli is **NO-GO** (`11.1x` worse).
- **KKT Optimal U-Shaped Schedule**: saves `-21.4%` on `q >= 29` (`4.366 -> 3.432`).
- **Beyond `i_p <= 2`**: exact `C(i_p<=3) = 135/4 = 33.75`, coupled `C_eff(B0b, i_p<=3) = 60.590630`, unwheeled `q_0 = 106,427`. All `256` missing-prime subsets of `B0b` swept: full `B0b` is the strict global worst case.

## Adversarial Catch (`04_w2_soundness_audit/`)
- **`p=443` & `p=419` stacked W2 (`17,008 / 17,040`)**: PROVISIONAL ONLY — `p=443` collides with active Path F anchor `p=137` at `r=17`, and both have `gcd(e, 144) = 2` (`i_p = 1`).
- **Pure-sound `i_p=2` (`gcd(e,6)=1`, 0 collisions) stack** `W2(71)+W2(11783)+W2(15959)+W2(16007)`: `idx=358 >= 16,442` (`+61` at `P=750k, H=10M`).
