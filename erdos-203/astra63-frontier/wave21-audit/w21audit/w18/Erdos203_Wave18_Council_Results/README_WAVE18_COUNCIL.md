# Erdős Problem #203 — Wave 18 (A+B) Mega-Swarm & Independent Council Packet

Subagents: **10/10** completed in Wave 18 (8 Division I+II producers + 2 strictly separated red-team Council auditors). Cumulative Waves 14–18: **85 subagents**.
Status: **Erdős Problem #203 remains OPEN.** No GitHub push or external submission.

## Council Verdicts — Division I (Repairs)
1. **Repaired Path I (`F(i_p <= 2) >= 16,652`) — RELEASE**
   - Separated physical orders `[35, 1331, 5891, 7979, 8003]` from exact conditioning denominators `[35, 1210, 4352, 6348, 6816]`.
   - Full `576/576` exact integer ledger (`0` bare asserts, `0` floats, `10/10` O(N^2) BF parity), Codex `check_ledgers.py` PASS + `12/12` mutations rejected under `python3 -O`.
   - Binding `phase=358`, `ENV1`, `max_pass_N=16,651`, `val_N=999994555673900416`, `split_N=[19, 2462, 14169]`, min conservative horizon gap `516` (`phase=309`).
   - Only `-2` vs held Wave 17 `16,654` (`+271` over Wave 15 `16,381`).

2. **Repaired Unconditional Cube (`225k + p=37`, `LB = 8,841`) & `83,268`-Order GMP Cofactor Audit — CONDITIONAL RELEASE**
   - `reserved_anchor_credit = 0` (dummy-safe worst case): unconditional `LB = 8,841` (`N_eff = 8,840`, conditional all-6-present = `8,847`); 16-orbit 225k unconditional `LB = 8,687`.
   - `64/64` canonical `K_37` orbits independently score-replayed from scratch (`worst z = 999985700751545220 / 10^18`, margin `14,299,248,454,780`).
   - Complete exact GMP cofactor verification: **`83,268 / 83,268` PASS** (`12,568` newest delta + `70,700` prior, `0` failed, `0` unfactored).
   - Remaining gap preventing unconditional RELEASE: `order35000_pool.txt` stops at `e = 34,996` (`0` rows in `(35,000, 40,000]`), so `e <= 40,000` needs an independent GMP cofactor replay.

3. **Repaired Rational Nonnegative Scarf (`Heavy-16 M=385: 0.638028 -> 0.572544`) — RELEASE**
   - Zero raw Euler scaling of filtered `M2`; `15/16` primes strictly inside `SCARF_RATIONAL_ACTIVE` (`q=29` clamps to BBMST at `mu_hi/mu* = 1.0028`).
   - Certified total: **`0.572544`** (`-0.065484`, `-10.26%` vs `0.638028`), zero tail penalty to `q >= 101` (`sum(scarf_rational_ceil_S) == 572543957039839735866914`).

## Council Verdicts — Division II (New Directions)
1. **Unconditional `248,832`-Orbit `B0b` `rho_table.json` Replay — UNCONDITIONAL**
   - C++17 `__int128` OpenMP sweep: `15/15` buckets, `C_eff_coupled`, `max_rho=756/383`, and `min_survivors=9028` match `rho_table.json` identically (`137.06s`).
   - Integer-ball DFT spot-audit (`{101, 503, 1009, 2003}`): width `1` at `S=10^24`; all 4 `complex128 + L1` bounds strictly conservative (`c128_hi_S > ball_hi_S`).

2. **Floating-Free Certified Fixed-Point Suffix Wheel (`M=385, prefix=101`) — UNCONDITIONAL**
   - Exact match to Codex `M=35` (`0.047251148771`).
   - New smallest 100% floating-free cutoffs: **`q_0 = 15,187`** (`< 0.10`: `0.099984806355`), **`q_0 = 38,299`** (`< 0.05`: `0.049996828766`), **`0.040984941920`** at `>= 50k`.

3. **Coupled-Base Positive GCD (`D2`) + Deterministic Direction Buckets (`D4`) — UNCONDITIONAL**
   - `15/15` `lambda(s,t) >= 0`, `45/45` telescoping checks PASS.
   - Exact drops vs W17 `M=385`: `q=29: -20.59%`, `q=83: -10.52%`, `q=503: -4.54%`, `q=1009: -2.04%`. Sound to scale globally to `[29, 15187)`.

4. **Joint `q=5,7` Block Distortion — CONDITIONAL (All-offset) / PILOT (`0.193780`)**
   - All-offset certified Scarf: `0.563918` (`delta=0.15`), `0.463935` (`delta=0.50`).
   - Hunter-CRT `t_2=t_3=0` pilot: **`0.193780 < 0.20`** (`delta=0.50`, `+D*M1_rest_aff`) — arbitrary `(t_2, t_3)` extremality proof still open.

## Unified Global `B0b` Budget (`delta=3/20, D_r=20/17, M=385`)
Total remains **`~3.329 > 1.0`** (Head `0.986`, Heavy-16 `0.638`, MID `~1.606`, SUF `0.100`). Erdős #203 remains **OPEN**.
