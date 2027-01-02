# Erdős Problem #203 — Wave 74 Mega-Swarm Synthesis & Proofs

- **Repository:** `https://github.com/tuanngocfun/open_solving`
- **Default branch (`erdos-203-binomial-hybrids`):** `b4437020f3761252f5f7538008176fa3496f2009` (untouched)
- **PR #2 (`review/waves48-63-audit-notes-20261227`):** `be0d85bf9246c50c3a071b29ce710a47349868df` (`154` commits) — **HOLD**
- **Issues `#3` & `#4`:** **OPEN** | **Erdős Problem #203:** **OPEN**
- **Private Queue Policy:** `no_private_queue_published: true` (W62 `688`-period private queue strictly excluded)
- **Swarm Execution Accounting:** `10` parallel subagents dispatched (`W74-01`–`W74-10`, runtime hard cap = `10`/turn); `9` completed in full (`W74-01`–`W74-07`, `W74-09`, `W74-10`), `1` (`W74-08`) blocked — its 50M C++ census mandate was independently completed and surpassed by `W74-06`, `W74-07`, and `Self` live integration.

---

## 1. Track 01 — Algebraic Completeness of H3 Reduction & 511-Root Local Cover Partition (Issue #4)

1. **Exact Symbolic Identities (48/48 rows):**
   - `M_2 v_2 ≡ 0 (mod fp)` (`144/144` entries), `M_3 u_3 ≡ 0 (mod fp)` (`768/768` entries), `M_4 * v4_d4 == d4 * rhs4_z` (`39/39` W6 rows), `rhs6_z == d4 * rhs6(v2, 0, v4)` across all `16` sum-6 tuples (`n4 in {0, 1}`), and `Res(c * prim, fp) = c^{deg(fp)} Res(prim, fp)` preserves prime supports.
   - **Conservative Verifier Asymmetry Found:** `build_mk_fq` does not mask `col 0` when `a < k` (rows `1–4` at `k=5,6` and rows `5–9` at `k=6`); the extra variable is strictly conservative (can only over-report `LIVE`).
   - **Open Algebraic Gaps:** geometric-to-polynomial derivation & `h_1 = 0` normalization, and full `v_2 = 0` branch audit across all `48` rows (`w65_v2_zero_replay.py` covers only `10` W6 survivors).
2. **R4 Residual Discarding & Branch-Union Soundness (`39/39` composite rows):**
   - `8` rows have `cof4 == 1`, `1` row (Row 23) is prime (`173d / 574b`), `39` rows are composite (`nc4 = 4`).
   - All `39/39` activate W5 (`r5 > 0`) and W6 (`0/39` fallback, `0` `prem_z` denominator leaks, `max_n4_seen <= 1`).
   - Exact branch-union identity proved and verified on `39/39` rows: `lcm(g_nz, g_z) == gcd(cof4, lcm(S_5, S_6))`, yielding `g_union == 1` on `38/39` rows and on Row 48 `g_nz = 405659^2` (`38b`), `g_z = g_union = 405659^4 * 6267049^2 * 665812879^2` (`179b`, discarding `99d / 327b`).
3. **Char-$p$ Rank Drops & Projective Boundary (`m = ∞`):**
   - `M_3` is square `4x4` across all `48` rows. **0 new char-$p$-only rank-drop primes** outside the `170` certified moduli (`content(det(M_3))`, `fp.LC()`, `det(M_3).LC()`, and maximal minors of `M_2, M_3, M_4` add `0` primes outside `170`).
   - **2 Per-Row Ledger Omissions Found** (stripped by `factor_list` content): Row 1 `(4,11,10,3)` missing `q=5` and Row 4 `(4,11,7,6)` missing `q=7`. Both are already in the global `170` moduli and live-replayed `W4_ELIM`.
   - `m = ∞`: `3/48` rows monic (`40, 47, 48`); all `45` non-monic `fp.LC()` primes are already in both the global `170` set and their own row.
4. **Sharp-Grid + `K_0` Local Cover Partition of All 511 Roots:**
   - Exact `511/511` bijection with `historical_cache_w66.json` (`293 W* / 218 Live`).
   - Independent of historical truncation: `77` `SIZE_EXCEEDS_Q` + `12` `TRIVIAL_FULL_DIAG_SCOPE` (`c=q` or `d=q`) + `9` `FULL_AXIS_CD_EXCL` + `6` `NEAR_FULL_DIAG_EXCL` + `397` `K0_NONZERO_EXCL` = **`501/511` handled**.
   - **Exactly `10` survivors:**
     - `1` verified exact local cover witness: **Row 4 `(4,11,7,6), q=13, m=2`** (`A={1,2,11,12}`, `B=F_13\{6,7}`, `C={0,1,2,6,7,11,12}`, `D={4,5,6,7,8,9}`, `0` uncovered points).
     - `9` unresolved roots: Row 1 `(q=73, m=33)`, Row 3 `(q=2111, m=357)`, Row 4 `(q=71, m=61)`, Row 13 `(q=17, m=9)`, Row 21 `(q=17, m=9, 15)`, Row 24 `(q=17, m=9)`, Row 26 `(q=19, m=10)`, Row 39 `(q=19, m=10)`.

---

## 2. Track 02 — Projective Peeling `(n, t_1, t_2)` Theorem, Escape-Set Geometry & Live 50M Census

1. **Tightness of Wave 73 `n < r + t_1`:** Sharp for every prime `r` and every `1 <= t_1 < r` (`t_1` vertical lines + `r` lines `y = mx` through the origin).
2. **NEW Wave 74 `(n, t_1, t_2)` Peeling Theorem:** A set of `n` affine lines in `F_r^2` with top two parallel-class multiplicities `t_1 >= t_2` cannot cover `F_r^2` if:
   - `n < r`, OR
   - `t_1 < r` and `n < r + t_1`, OR
   - `t_1 < r`, `n == r + t_1`, `t_2 >= 2`, and `t_1(t_1 - 1) + t_2 < r`.
   - *Proof sketch:* Via `AGL(2, F_r)`, place the `t_1`-class vertically and the `t_2`-class horizontally; any remaining line hits at most `1` point per uncovered column/row, and at most `t_1(t_1 - 1)` lines outside those two directions can avoid exceeding multiplicity `t_1`, forcing `r - t_2 <= t_1(t_1 - 1)` to cover the `(r - t_1) x (r - t_2)` complement.
   - Verified `0` false exclusions on exhaustive `r = 2, 3` (`2,565` line sets) and exact `r = 5 (t_1=2, t_2=2)` search.
3. **Escape-Set Geometry (`r = q` vs `r != q`) & Omitted Depth-2 Slopes:**
   - `r != q` preserves full-plane peeling on `O_q = (F_q^*)^2`; **`r = q` breaks full-plane `n < r` and `n < r + t` for every prime `q >= 3`** (sharp `r = q` bounds: `n < q - 1` and `n < (q - 1) + t`).
   - Omitted depth-2 slopes outside `G1/G2` represent `66.6%–90.3%` of depth-2 primes up to `50M` and destroy Pool A elimination at `q = 13, 17, 19` (`q=5: 33,691`, `q=7: 15,878`, `q=11: 5,960`, `q=13: 4,164`, `q=17: 2,259`, `q=19: 1,805` under stronger rule).
4. **Live 50M C++ Census (`3,001,132` primes `p > 3`, exact `__int128` `10^18 -> 10^9` floors):**
   - **Pool A (`W73_EXACT -> W73_STRONGER -> W74_T2`):** `q=5: 7202 -> 7168 -> 7152` (`ch2 = 473347748`), `q=7: 1774 -> 1749 -> 1749` (`ch2 = 345825043`), `q=11: 142` (`ch2 = 65609629`), `q=13, 17, 19: 0`.
   - **Mixed-Depth `W74_T2` Reductions:** `q=5 B: 134460 -> 134427`, `q=7 C: 688592 -> 687020 -> 687013`, `q=11 B: 58399 -> 58329`, `q=11 C: 705379 -> 705372`, `q=13 C: 710004 -> 708454 -> 708447`, `q=17 B: 37454 -> 37442 -> 37070` (`-372` from `W74_T2`), `q=17 C: 713610 -> 713603`, `q=19 B: 33644 -> 33211`, `q=19 C: 714671 -> 714664`.
   - Confirmed all `12/12` corrected mixed-depth floors and `d1 < 2.0` on `B q=17 (1.938282110)`, `B q=19 (1.585327255)`, `C q=19 (1.779591907)`.

---

## 3. Track 03 — Cutoff-Free 192-Order Exact GCD Certificate & CRT Gains

1. **192/192 Exact GCD Replay:** Live zero-float replay passes `192/192`.
2. **NEW Cutoff-Free `q = 17` Bound (`K_min_dual: 669 -> 670`):**
   - Multi-prime case split (`r = 11` on `p = 6359, k = 11` + `r = 2` on `p = 13873, k = 24`) yields disjoint subcase `59135/3696 < 16` and shared subcase `3694/231 < 16`, proving **`K_min_dual(q = 17) >= 670`** (pure depth-`>= 2` `G1+G2`, cutoff-free).
   - Together with `q = 13 >= 680` (`absent = 14866/1239 < 12`, `present = 682049/58233 < 12`), exact obstructions at `K_min_dual + 1` are verified across all six `q in {5, 7, 11, 13, 17, 19}` (`52, 108, 250, 680, 670, 738`).
3. **5 Strict CRT Component Uncovered-Fraction Gains:**
   - `q = 11 ANY_D2: 2/33`
   - `q = 13 G1+G2: 460/987`
   - `q = 17 ANY_D2: 559/1386`
   - `q = 17 G1+G2: 115/132`
   - `q = 19 ANY_D2: 98813/117990`

---

## 4. Track 04 — Global Lifting Blueprint & Upstream Pin Audit

- Verified `4/4` exact zero-float local-to-global lifting failure models (CRT compatibility vs global covering, mixed-depth resurrection, finite-cutoff truncation, and `r = q` escape-set degeneracy) plus `5` minimal bridge lemmas (`B1–B5`) needed before any global Erdős #203 claim could be attempted.
- Upstream Wave 73/Wave 65 pinned artifacts are explicitly tagged **`[PIN_ONLY]`** wherever checksum-verified rather than regenerated from scratch.

---

## 5. Track 05 — Hardened Byte-Bound Wave 74 Unified Release Gate

- Closes all Wave 73 Council gate defects:
  1. **Step 0 Bind-First:** Authenticates `--zip-path` against `--expected-zip-sha256`, runs `13/13` exact-code negative tamper tests, and byte-binds `--pkg-dir` to `--zip-path` **before** running Steps 1–7.
  2. **Strict DEV vs RELEASE Mode Labeling:** Never prints `RELEASE` or `8_OF_8` unless `--release` is active with `skipped == 0` and `archive_bound == True`.
  3. **Embedded Regressions:** Runs `8/8` H3 regressions plus empty-ledger rejection live.
  4. **Zero-Float & Hygiene:** AST `0/0/0` (zero float literals, zero `assert`, zero `ast.Div`), `0` bytecode, `0` CRLF, forbidden private-queue token scan.
