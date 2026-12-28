# Erdős Problem #203 — Wave 75 Mega-Swarm Synthesis & Proofs

- **Repository:** `https://github.com/tuanngocfun/open_solving`
- **Default branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **PR #2 (`review/waves48-63-audit-notes-20261227`):** `d2f356e74a7061ca528047696392e9efad368655` (`167` commits) — **HOLD**
- **Issues `#3` & `#4`:** **OPEN** | **Erdős Problem #203:** **OPEN**
- **Private Queue Policy:** `no_private_queue_published: true` (W62 `688`-period private queue strictly excluded)
- **Swarm Execution Accounting:** `10` parallel subagents dispatched (`W75-01`–`W75-10`, runtime hard cap = `10`/turn); **`10/10` completed in full** + `Self` live integration and release-gate verification.

## 1. Track 01 — All-61 H3 Shapes `v_2 = 0`, Multi-Weight Rank Drops, Symbolic Identities, Centering & Mod-`q^2` Lifting (Issue #4)

1. **All-61 H3 Shapes `v_2 = 0` Branch Audit (`w75_t01_v2zero.py`):**
   - Exact reciprocal-moment identities when `h_1 = v_2 = 0`: `h_4 = h_5 = 0` for `|A| in {3, 4, 5}`, **but `h_6(A) = h_3(A)^2` is NONZERO** and must be retained in `r_6(u_3)`.
   - **Sub-branch A (`v_2 = 0, v_3 != 0`) across all 48 W65 factors:** `0/48` identically zero rows (`24/24` with `d >= 6`, `24/24` with `d in {3, 4, 5}`). `60 + 36` raw resultant primes outside `known_187` produce **`0` surviving `(K_0 = 0, q >= 11)` candidates** outside `q in {11, 13, 17, 19}`. Only `5` entries have full centering rank `rk1 = 2`, and all `5` are the exact reciprocal-slope cases `m = 2^{-1} mod q` (`Row 13, 21, 24` at `q=17, m=9`; `Row 26, 39` at `q=19, m=10`).
   - **Remaining open targets explicitly cataloged:** Sub-branch B (`v_2 = v_3 = 0`: `75` `M_4` suspect primes, `(11,11,10,10)` deg-14 `H_4` factor, `178447` on `M_5`, `16963` on `M_6`) and `(3,11,6,6)` (`154` `K_0=0` entries where `K_0 | det(M_3)`).
2. **All-61 H3 Shapes Multi-Weight `M_1..M_6` Rank-Drop Census (`w75_t02_all61_rankdrops.py`):**
   - Reproduced Wave 74 Council's `17` primes / `18` admissible `M_3` roots outside `170` and the `(3,11,10,2), q=35837, m=27245` elimination.
   - Extended to ALL `61` shapes × `M_1..M_6`: discovered **`144` new primes outside `187`**, including **`42` brand-new `M_2` `K_0 = 0` survivors across `35` distinct primes** (all with nullity profile `n2=2, n3=n4=n5=n6=0`).
   - **Eliminated `42/42` new `M_2` survivors** via exact W67 remainder arithmetic: `17/42` eliminated at weight `4` (`disc(Q_4)` quadratic non-residue mod `q`), `25/42` (`50` projective roots) eliminated at weight `6` -> **`0/42` survive**.
   - Confirmed `build_mk_dict` vs `get_M` exact discrepancy off `K_0 = 0`: the `16` non-`K_0` W74-17 primes vanish in W67 mode on the `13` non-W65 shapes.
3. **Live Executable Symbolic Identities & 7 Corrected Reciprocal-Moment Branches (`w75_t03_symbolic_and_reciprocal.py`):**
   - Directly executes live (AST `0/0/0`): `144/144` `M_2 v_2 == 0 (mod fp)`, `768/768` `M_3 u_3 == 0 (mod fp)`, `39/39` `M_4 v4_d4 == d4 rhs4_z`, `34/34` `rhs6_z`, `39/39` R4 branch-union `lcm(g_nz, g_z) == gcd(cof4, lcm(S_5, S_6))`, and `7/7` corrected reciprocal-moment branches (`rows 2,3,4,6,7,8,9`, all `gcd = 1`).
   - Cataloged reciprocal-moment exposure on the `13` extra shapes: `7/13` have `a <= 5`, `0/13` have `b <= 5`, `12/13` have `d <= 5`.
4. **Centering Necessity (`h_1 = 0`) & `M_{1,CD}` Audit (`w75_t04_centering_necessity.py`):**
   - Proved unconditionally across all `61` shapes: for any proper sharp-grid cover (`a, b, c, d < q`), `a, b, c, d` are ALL invertible mod `q` (centering never fails from `q | a` or `q | b`). All `51` boundary pairs (`q >= max(a,b,c,d)` with `q | x`) satisfy `x = q` (`16` trivial `c = q`, `35` excluded by Cauchy-Davenport).
   - `det(M_{1,CD})` has `0` content primes `> max(a,b,c,d)`, `0` `Z[m]` common factors with `K_0`, and `0` proper sharp-grid `(K_0 = 0, det = 0)` roots across all `511` ledger roots and `13` non-ledger shapes.
5. **Reconciled `529`-Root Partition, `43` Affine Orbits / `22` Families & `0/552` Mod-`q^2` Hensel Lifting (`w75_t05_local_equivalence.py`):**
   - Reconciled `511 + 18 = 529` roots (`5` surviving parameter families = `552` centered covers, plus `42/42` new `M_2` eliminations in `w75_t02`).
   - Reduced the `552` normalized covers to **`43` affine/dilation orbits** (`1 + 10 + 10 + 11 + 11`) and **`22` complement-reduced families** (`1 + 10 + 11`).
   - **Proved `0/552` normalized covers (`0/43` affine orbits, `0/22` families) lift to a mod-`q^2` cover**, even with arbitrary slope lift `m' ≡ m (mod q)` (Rows 13, 24, 26, 39 fail directly on strictly-covered pairs; Row 4 `q=13, m=2` forces `delta_m = 0` uniquely and fails `6/6` doubly-covered pairs mod `169`).

## 2. Track 02 — Corrected Escape-Set Geometry, New Universal `t_1 = 2 => t_2 = 1` Theorem & Strict 66/66 Census

1. **Corrected Escape-Set Geometry & New Saturation Theorem (`w75_t06_corrected_escape.py`):**
   - Verified Council refutation of Wave 74's `n < (q - 1) + t` via the `q - 1` origin-pencil lines `y = mx` (`t = 1, n = q - 1`).
   - Exhaustively verified sharp universal bound `n >= q - 2 + t` (`1 <= t < q - 1`) and axis-aligned strengthening `n >= q - 1 + t` on `O_3` (`1,023` sets) and `O_5` (`541,681` sets, `0` violations).
   - **NEW Universal Escape-Set Theorem (`q >= 5`):** At the universal boundary `n = q - 2 + t_1` with `t_1 = 2` (`n = q`), any covering of `O_q = (F_q^*)^2` **must satisfy `t_2 = 1`** (`t_2 >= 2` is impossible). Proved algebraically and verified exhaustively on `q = 5, 7`.
   - Verified exact `Q | (L / r)` top-digit fiber projection lemma across `16/16` modular lattice cases (`r = q` preserves mod-`q` escape membership iff `v_q(L) >= 2`).
2. **Strict 66/66 Census + `ALL_D2` `W74_T2` Reductions (`w75_mixed_pools_and_alld2.cpp` + `w75_t08_strict_census.py`):**
   - Upgraded C++ census runs live for all `54` `G1/G2` rows (`6 q x 3 pools x 3 modes`) AND all `12` `ALL_D2` rows (`6 q x {W73_STRONGER, W74_T2}`) = **`66/66` rows verified**, rejecting duplicates, enforcing strict mode/pool monotonicity, and matching `12/12` Wave 73 B/C baselines.
   - **NEW `ALL_D2` `W74_T2` reductions:** `q=5: 33691 -> 33684 (-7, ch2: 2430154859 -> 2430117871)` and `q=17: 2259 -> 2236 (-23, ch2: 1242827024 -> 1241318560)`.

## 3. Track 03 — 100% Dynamically Derived Cutoff-Free 192-Order & Multi-Prime Tightness (`w75_t07_dynamic_cutoff_and_crt.py`)

- Zero hardcoded fractions or CRT partitions: derives all `192` exact GCD factorizations, trial primality, individual orders, `G1+G2` filtering, coprime CRT components, and all `2^{|G|}` multi-prime cofactor case splits directly from `low_order_certificate.json`.
- Confirms `K_min_dual = (52, 108, 250, 680, 670, 738)` with 5× tighter `q=13 [2, 42]` gap (`10/1239`), proves cascading-cofactor tightness at `q=13 (K=680)` and `q=17 (K=670)` (no deeper multi-prime cofactor split alone raises `K_min_dual`), and confirms all `5/5` CRT component gains are complete.

## 4. Track 04 — Corrected 5/5 Zero-Float Lifting Models & Formal `B1–B5` Obligations (`w75_t09_lifting_models_and_bridges.py`)

- Fixes all `4` Wave 74 Council Track 04 defects: `M1` CRT component product `2/33` (`lcm 60, 11`), `M2` genuine depth-0 (`v_3(2) = 0`) vs depth-2 over `(Z/18Z)^2`, `M3` exact 2-axis punctured torus `O_q = (F_q^*)^2`, `M4` exact finite-cutoff truncation failure, `M5` exact `Q | (L // r)` projection preservation vs `v_q(L) = 1` degeneracy, plus formal open specifications for `B1–B5`.

## 5. Track 05 — External-Preflight, 42 Transitive SHA-256 Pins & 17/17 Strict-Schema Gate

- Closes all Wave 74 Council `GATE_AUDIT.md` items: standalone `external_preflight_w75.py` + inline Step 0 bind-first, live Git HEAD (`d2f356e74a7061ca528047696392e9efad368655`) + clean tree verification, `42/42` transitive upstream SHA-256 pins, and `17/17` exact-code negative tamper tests (adding `ERR_MANIFEST_DUP_ROW`, `ERR_BARE_CR_FOUND`, `ERR_NONREGULAR_MODE`, `ERR_PKG_SYMLINK_OR_EMPTY_DIR`).
