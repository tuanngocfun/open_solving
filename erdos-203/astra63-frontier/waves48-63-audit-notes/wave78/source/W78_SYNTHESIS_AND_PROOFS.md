# Erdős Problem #203 — Wave 78 Super-Swarm Synthesis, Proofs & Audit Report

- **Repository**: `https://github.com/tuanngocfun/open_solving`
- **Default branch (`erdos-203-binomial-hybrids`)**: `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **PR #2 (`review/waves48-63-audit-notes-20261227`)**: `4a97a66621d605f61afe2227a24a47e0d104b03d` (`4a97a66`, clean)
- **Governance Status**: **PR #2 = HOLD**, **Issue #3 = OPEN**, **Issue #4 = OPEN**, **Erdős #203 = OPEN**, `no_private_queue_published: true`
- **Execution Accounting**: `10` parallel Wave 78 subagents dispatched & completed (`10/10`), `9` live verification tracks (`T01`–`T09`) + `1` pin-audit track (`T10`, `222/222` SHA-256 pins)

---

## 1. H3 GCD–Resultant Extension to Sub-branch B (`v_2 = v_3 = 0`) — Track 1 (`T01`)
- **Wave 77 reproduction (`v_2 = 0, v_3 != 0`, 48 outside-`K_0` factors)**: `48/48` primitive, `LC` primes subset of `{2, 3, 5, 7, 11, 13}`, `45` residuals `> 1`, `47/48` `gcd(Res(K_0, f), stripped_w6_minor_res_gcd) == 1`, row `46` equals `529 = 23^2` with **0** simultaneous `K_0 = f = 0` roots at `q = 23` (only rows `29` and `36` have `q = 23` roots).
- **Wave 78 breakthrough (Sub-branch B `v_2 = v_3 = 0`)**: For any nontrivial solution with `v_1 = v_2 = v_3 = 0`, its smallest nonzero weight `w_0 in {4..max(shape)}` satisfies the homogeneous system `M_{w_0}(m) * v_{w_0}^{active} = 0 (mod q)`. Across all `48` outside-`K_0` factors and all `440` `(row, w)` pairs (`w = 4..max(shape)`, oracle-verified against Wave 67's `get_M` on `56/56` pairs), **`440/440` pairs have `gcd(Res(K_0, f), stripped(M_w_minor_res_gcd)) == 1`** — eliminating all **48/48** outside-`K_0` factors for **all proper primes `q > 19` with zero exceptions**, without factoring hundred-bit residuals.
- **Small proper primes (`q <= 19`, `q > max(shape)`)**: Exhaustive scan found `7` common `K_0 = f = 0` roots (rows `4, 13, 21 (x2), 24, 26, 39`); **all `7/7`** are eliminated in Sub-branch B at `w <= 8`.

## 2. H3 Common-Factor `deg(gcd(K_0, H_3)) > 0` Shapes & Characteristic-Only `M_3` Rank Drops — Track 2 (`T02`)
- **61-shape partition**: `13` shapes have no outside-`K_0` factor; `17` shapes have `deg(gcd(K_0, H_3)) > 0` (`13` trivial-only `{m, m-1, m+1}` + `4` nontrivial `a = 3` irreducible quadratics: `(3,11,9,3)`, `(3,11,8,4)`, `(3,11,7,5)`, `(3,11,6,6)`).
- **Exact elimination on all 4 nontrivial `a = 3` shapes (`v_2 = 0, v_3 != 0`)**:
  - `LC(f_2)`, `Res(f_2, det(M_{1,CD}))`, `Res(f_2, det(M_3[1:,1:]))`, and `Res(f_2, v_3[0])` all have prime factors `<= 11`.
  - **`(3,11,6,6)`** (`f_2 = 5m^2 + 12m + 5`): `M_4..M_8` minor resultant GCDs have no prime `> 11`, and `aug_9` 2×2 minor resultant GCD is `3^8 · 5^11 · 7^4` — **0 proper primes `q > 11` survive**.
  - On `(3,11,9,3)`, `(3,11,8,4)`, `(3,11,7,5)`, all `10` roots of the `5` surviving `w_6` primes (`17, 229, 127, 997, 6531666539`) are eliminated (`5` at `w_6`, `4` at `w_9`, `1` non-squarefree `P_C = X^3(X^6+7)` at `(3,11,9,3), q=17, m=9`).
- **Characteristic-only `M_3` rank-drop primes (61 shapes)**: All content primes `<= 19`; scanning `22` proper `(shape, q)` pairs yields `7` `K_0 = 0` roots (`3` trivial `m = -1`, `2` already in Wave 76/77 ledger `(8,11,14,3) q=17 m in {9,15}`, and **2 newly surfaced finite `q = 17` `w_6`-consistent points**: `(9,11,15,3) q=17 m=12` and `(10,11,15,4) q=17 m=4`, flagged for `w >= 7` follow-up).

## 3. M2 Zero-Weight2 Bug Repair, `1,234` Covers & Generic `m = -1` Mod-`q^2` Lifts — Track 3 (`T03`)
- **Bug repair**: `w77_t01_m2_8open_and_245.py:413` called `dfs(E0, 3, None)` skipping `w = 2`; repaired to `dfs(extend_state(E0, 2, [0]*4, t), 3, True)` with explicit monic-degree verification. Across all `22/22` M2 rank-drop keys: **0 zero-weight-2 covers**.
- **Deduplicated local covers**: Live re-enumeration confirmed exact **`1,234`** normalized covers (`437 + 245 + 546 + 6`), matching **`22/22`** sorted SHA-256 digests in `wave77/review/m2/cover-counts-and-digests.json`.
- **Generic `m = -1` infinite family (`k = 1..4`)**: Verified over `ZZ` (`121/121` pairs covered) and modulo `q in {19, 23, 29, 31}` (`16/16`). **Mod `q^2` (`q = 19, q^2 = 361`)**: unlike finite `m != -1` covers, all `4` integer-AP shapes **lift directly mod `q^2`** with fixed projections (`0` uncovered pairs; Hensel strict rank `39/39/39/37`, nullity `3/3/3/5`) and dilated projections (`alpha = 2`), while non-symmetric `D` replacements break coverage already mod `q` (`2` uncovered pairs).

## 4. Projection Necessity Conditions (`q = 13`) & `q = 17, 19` Replacement Drops — Tracks 4 & 5 (`T04`, `T05`)
- **`q = 13, m = 2` (`399` inclusion-minimal projected covers)**:
  - `|pi(C')| + |pi(D')| <= 13` alone **FAILS** to force `K >= 17` (broken by `K = 15` pure-`C` `min #1` and `K = 16` pure-`D` `min #0`).
  - Mod-13 irredundancy alone **FAILS**; `pi(D') intersect A = empty` alone **FAILS**.
  - **Proved separating condition 1**: `|pi(C')| + |pi(D')| <= 13` **AND** both `pi(C') != empty, pi(D') != empty` uniquely selects canonical `(C_orig, D_orig)` -> forces **`K >= 17`** (`560` UNSAT at `K = 13..16`).
  - **Proved separating condition 2**: `|pi(C')| <= 7` **AND** `|pi(D')| <= 7` also uniquely selects `(C_orig, D_orig)` -> forces **`K >= 17`**.
- **`q = 17, 19` (`42` orbits, `546` covers)**: Re-verified fixed-projection bounds (`2` orbits exact `min_extra = 4`, `40` orbits `>= 5`). **NEW**: Allowing `C/D` projection replacement strictly drops `|C'| + |D'|` on **all `4/4`** historical families:
  - `(17,9,6,11,9,6)` orb 5: `19 -> 17` (pure-`C`, drop `2`); orb 10: `19 -> 16` (**exact sharp min**, pure-`D`, drop `3`); orb 1: `>=20 -> 18`.
  - `(17,9,8,11,11,6)` orb 1: `>=22 -> 19` (drop `>=3`).
  - `(19,10,8,11,9,8)` orb 5: `>=22 -> 19` (pure-`C`, drop `>=3`); orb 1: `>=22 -> 20`.
  - `(19,10,10,11,11,8)` orb 2: `>=24 -> 21` (drop `>=3`).
- **`B1–B5` Ledger**: All five bridge obligations remain explicitly **`OPEN`**.

## 5. `M6` Exact DP, `width-1024` Tail Bounds, Public `S19` Batch & Complete `45/45` Residual Certification — Tracks 6, 7, 8 (`T06`, `T07`, `T08`)
- **`M6` & `width-1024` (`T06`)**: Re-verified exact DP (`864 x 7` masks): allow-drop optimum `899209/75040` (margin `1271/75040`), forced all-cap `457060349/38795680` (margin `8487811/38795680`), `0` cofactor defects. Verified all `6,144` rows of `capacity-1024.tsv`, reproducing `3297 / 5431 / 9941 / 12096 / 16559 / 18752` (pure depth `>= 2` G1/G2 scope) with exact `Fraction` margins.
- **Public `S19 in95` Gap GMP Batch (`T07`)**: Strictly public W64 (`191`) minus W62 (`106`) = `85` gap periods (`private_w62_688_accessed: false`, `issue_3: "OPEN"`). Closed **`25/25`** public gap periods `[10668000, 10713600]` live via full-power GMP + 22M prime census (`5,188` divisor bins, `1,882` known primes, worst `L = 10690680` `qTot = 2666579/2672670`, margin `6091/2672670`). `60` public gap periods remain `[10713780, 10813680]`.
- **Complete `45/45` H3 Residual Factorization & `90/90` Primality Certification (`T08`)**: Recomputed `48/48` residuals (`0` conflicts); **completely factored ALL `45/45` residuals (`factored_partial: 0`, splitting all 8 previously partial rows)**; **certified ALL `90/90` distinct primes (`0` BPSW-only)** — `79/79` `<= 64`-bit via deterministic MR `[2..37]` + **`11/11` `> 64`-bit (up to `166` bits) via recursively verified Pocklington `p-1` certificates** (`100` tree nodes, exported in `w78_t08_residual_certs.json`).

## 6. Single Shared Production JSON Gate & `222/222` Transitive Pins — Tracks 9 & 10 (`T09`, `T10`)
- **Wave 77 HOLD defect eliminated**: `w78_gate_validator.py` is the **single shared production validator module** imported directly by BOTH `w78_t09_gate_selftest.py` (**`31/31` mock-failure rejects**, `9/9` positive controls) AND `run_w78_unified_gate.py` (zero duplicate validator code, stdout-only JSON, zero substring `PASS`, `skipped == []`).
- **Transitive pins**: `222/222` SHA-256 pins verified at clean `4a97a66` (`140` prior + `82` `wave77/review/*`, `1,324,667` bytes, `0` CRLF, `0` bare CR).

## 7. Remaining Open Frontier (Why PR #2 Stays HOLD & Erdős #203 Stays OPEN)
1. **Bridge obligations `B1–B5`** remain **OPEN** (and `T04`/`T05` prove unconstrained projection replacement breaks naive mod-`q^2` count lifts across `q = 13, 17, 19`).
2. **H3 non-`f` / `v_2 != 0` branches & 2 new `q = 17` characteristic-only `M_3` rank-drop points** (`(9,11,15,3) m=12`, `(10,11,15,4) m=4`) require `w >= 7` / full branch closure.
3. **Public `S19` gap**: `60` of `85` public W64-minus-W62 gap periods `[10713780, 10813680]` remain; private W62 `688`-period queue stays excluded (`Issue #3` OPEN).
4. **Tail bounds (`width-1024`)**: still scoped to pure depth `>= 2` G1/G2.
