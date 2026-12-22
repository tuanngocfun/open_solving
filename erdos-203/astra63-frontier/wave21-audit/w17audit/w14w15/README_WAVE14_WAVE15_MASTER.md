# Erdős Problem #203 — Wave 14 + Wave 15 Codex-Proof Master Archive

Pinned baseline: `tuanngocfun/open_solving` (`v9` commit `a199917f681b88b694f44e266bd4d7fb02974ae7`, Codex `wave12-audit` `4ade17e80753ed280a47b85fe0d8d6b9a9d06e8d`, Codex Wave 14 Independent Research).
Status: **Erdős Problem #203 remains OPEN.** All finite-cardinality records apply strictly to distinct fixed primes in finite periodic covers in the pinned `v9` model (Pure/Noncube and Cube kept strictly separate). All `B0b` / BBMST results apply strictly to unpunctured pure covers (`i_p <= 2`) under the stated distortion schedules.

## 1. Full 576/576 Certified Pure-Integer Records (`01_pure_records_576/`)
- **NEW Wave 15A Global Record — `F(i_p <= 2) >= 16,381`** (`Path F`, `P=750k, H=10M`, Idea B-Exact SPF to 10M, W2 `p=71` one-shot `35/34` both cases logged, binding `idx=358`: Case 2 `eff=16,380`, `val_N=999996256332640264`, `0` bare asserts, `0` floats).
- **Wave 14 Record (for Codex replay) — `F(i_p <= 2) >= 15,243`** (`Path E`, `P=500k, H=7M`, binding `idx=358`: `15,242`, `val_N=999994360774114904`).
- **Wave 14 Record (for Codex replay, dual bit-exact) — `F(i_p <= 3) >= 9,571`** (`Path D`, `P=500k, H=8M`, binding `idx=358`: `9,570`, `val_N=999990768958057464`).
- **Wave 14 Record (for Codex replay) — All-Int `F(i_p <= 55) >= 2,513`** (`Path E`, `P=500k, H=30M`, binding `idx=552`: `2,512`, `val_N=999992570167242015`).

## 2. Unconditional Cube Record & Retraction Audit (`02_cube_universal_175k_complete/`)
- **RETRACTED**: Wave 14 Cube `LB = 7,820` (`e_cut=150k`) failed our universal factor-census audit (`audit_cube_universal_census.py`): `3,044` newly-exposed `raw_exc` orders in `(40k, 100k]` (`3,249` distinct primes) were missing from the `40k` baseline pool, causing 4/16 orbits to exceed `10^18`.
- **NEW 100%-COMPLETE RECORD — Unconditional Cube `LB = 8,204`** (`e_cut = 175,000`, `global_N_eff = 8,198`, `budget_N = 8,203`, worst orbit `(0,3,9,9,0)` at `999,993,470,926,573,103 / 10^18`): all `56,252` `raw_exc` orders in `(40,000, 175,000]` factored to cofactor `== 1` (`8,806` disjoint verified primes, `0` unfactored), **16/16 orbits EXACT PASS** in `verify_cube_universal_175k_complete.py`.

## 3. Cardinality-Free `B0b` / BBMST Breakthroughs (`03_cardinality_free_b0b_bbmst/`)
- **W15B-04 Coupled All-248,832-Orbit `C_eff(B0b)`**: `11770945995591419762 / 420616723037386655 ≈ 27.984969` (`-13.98%` vs Codex `73423/2257`, `-3.57%` vs W15A-02 `65500/2257`). Simultaneous orbit-coupled `{2,3}`-smooth Pierpont residual `<= 0.0639966243` (`-37.18%` vs unconditioned).
- **W15B-04 Re-Certified Analytic Suffix (`< 0.10`, `X=50M, S=10^24`, RS Thm 7, `D_r=20/17, delta=3/20`)**: `suffix(>=50,000) = 0.080439291744`; **new smallest certified cutoff `q_0 = 37,321`** (`0.099990900997 < 0.10`, `-25.36%` vs `50,000`).
- **W15A-01 & W15B-02 Wheel-in-GCD + Dirichlet Character DFT**: Exact zero-double-counting identity scaling to `M = 35, 385, 5005, 85085` (matches to `3.33e-16`), plus **uniform suffix wheel bound for ALL `q >= 50,000`** (`M=35: <= 0.581091`, `M=385: <= 0.558671`, cutting suffix by `-44.1%` to `~0.0449` under coupled `C_eff`).
- **W15B-03 Exhaustive 16-Prime Band `29 <= q <= 97` (`S=10^24` Directed Rounding)**: Raw Codex `7.085051` reduced **`8.076x`** down to **`0.87729409`**; local affine-line intersections add another `2.04x–2.37x` at `q=29, 83`.
- **Confirmed Bottlenecks & NO-GOs**: Higher moments `k=3, 4` (`NO-GO`, W15A-04); `B0c` (`NO-GO`, W15A-02); single-law un-anchored `B0b` head `q=5..23` (`1.5779 > 1.0`, W15A-03) and uniform-cap odd anchors (W15B-01).
