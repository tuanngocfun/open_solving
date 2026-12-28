### Wave 70 Update on Issue #3 (Consolidated D1 `1/e_p` + Exact Stripped-GCD + 100% Public S18 `in95` + Independent `libgmp` Stage B)

**Status:** Remains **OPEN** pending commit of Wave 70 consolidated verifiers into PR #2 and scope decision on the remaining `678` private S18 delta rows.

1. **D1 `1/e_p` Weighting & Exact Stripped-GCD Consolidated (`replay_d1_strict_w70.py`):**
   - Pins `d1_strict_corrected_w66_250.tsv`, `chunk_2m_w66_250_in.tsv`, and archived decimal 7-col `gl_2M_2p5M_w66_250_raw.tsv`.
   - Enforces exact joint-order `1/e_p` weighting AND exact stripped-GCD/`n_stripped` equality at `P_cutoff = 5,000,000`: `250/250` corrected rows PASS (`L=2430234` exact `5/2430234`, worst `796123552721/1000000000000 < 1` at `L=2433600`), `78` exact GMP stripped GCDs (`64/64` `FREE_GT_1`), `250/250` archived decimal legacy 7-col rows PASS.
   - `12/12` negative regressions rejected, explicitly rejecting BOTH the old W66 `1/p` misweighted table (`gl_2M_2p5M_w66_250_14col.tsv`) AND `b8a1bcd`'s forged `G=1` at `L=2430234`, plus fabricated `G_hex` legacy headers.
2. **100% Public S18 `in95` Completed (`187/187`) + Live Independent `libgmp` Stage B (`run_w70_s18_complete_in95_and_gmp_stage_b.py`):**
   - Pins all 5 transitive B2 inputs by SHA-256 (`stage_b_s18_w67_strict.cpp`, `s18_in95_100.txt`, `s18_in95_100_sb_w63.tsv`, `s17_in95_100_sb_w64.tsv`, scratch `s18_cnt_e.txt`); `590/590` C++ unit tests PASS.
   - Regenerated all remaining `127` public `in95` rows `[60, 187)` (`L ∈ [10428660, 10665600]`, `1,143/1,143` non-timing fields exact, max `qTot = 527041/527373` at `L=10547460`).
   - Transparent cumulative accounting: **`197/875` = `187/187` public `in95` (100%) + `10/688` delta**; remaining: `0` public `in95` + `678` private delta (private `688` queue not published).
   - Live independent `ctypes`/`libgmp` Stage B verifier (with real `pmax = 22,000,000` progression-product cap) passes `8/8` S18 + `3/3` S17 and is integrated directly into the unified Wave 70 release gate.
