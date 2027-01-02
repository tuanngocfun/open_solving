### Wave 69 Update on Issue #3 (P0 D1 Residual-GCD Fix + S17 191/191 + S18 70/875)

**Status:** Remains **OPEN** pending commit of Wave 69 fixes into PR #2 and scope decision on the remaining `805/875` public S18 rows.

1. **P0 D1 Residual-GCD Replay Fix Verified (`replay_semantic_w69.py`):**
   - Replaced Wave 68's divisor-only check with exact stripped-GCD equality (`G_L_free == exact_g_free`) and exact `n_stripped` equality at `P_cutoff = 5,000,000` (computed via GMP C++ helper), plus full `250/250` period-set equality against pinned `chunk_2m_w66_250_in.tsv` (`52d63290...0e2c`).
   - **Regression suite (`13/13 PASS`):** Rejects `b8a1bcd`'s forged `G_L_free = 1` at `L = 2430234` (actual stripped `G_L_free = 55123030142539 = 5670547 * 9720937`, `n_stripped = 12`), forged partial divisor `5670547`, forged `n_stripped = 11`, forged legacy `d1_7` `G_hex = 1`, missing/tampered chunk rows, unstripped/composite `gt1_factors`, and 4 Stage B tampering regressions; accepts genuine legacy `d1_7` rows with exact stripped GCD.
   - **Live replay:** `250/250` D1 rows pinned & verified (`78` exact GMP stripped incl. all `64/64` `FREE_GT_1` rows) + `220/220` Stage B rows verified.
2. **Exhaustive 191/191 S17 Stage B GMP Audit:**
   - Replayed all `191/191` rows of `s17_in95_100_sb_w64.tsv`: `191/191` match `G_hex`, `bits`, `qS`, and `closed = 1` (`max exact qTot = 10162793/10164960` at `L = 10164960`).
   - `72/191` match all 9 non-timing fields; `119/191` are strictly conservative (`claimed_qR > exact_qR`, `0` non-conservative across `22` distinct positive rational diffs; top: `1/1080` × 19, `1/1200` × 18, `1/405` × 13).
3. **40 NEW S18 Rows `[20, 60)` Verified (`70/875` Cumulative):**
   - Scratch-regenerated `s18_cnt_e.txt` matches SHA-256 `e3c4728f...893` (`877,656` lines, `8,690,536` B); `stage_b_s18_w67_strict --unit-test` passes `590/590`.
   - `40/40` rows (`L ∈ [10373220, 10428480]`) match restored `s18_in95_100_sb_w63.tsv` on `360/360` non-timing fields. The private `688`-period W62 queue remains excluded.
