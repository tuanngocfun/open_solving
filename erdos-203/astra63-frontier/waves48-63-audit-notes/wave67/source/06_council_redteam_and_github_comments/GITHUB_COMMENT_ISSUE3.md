### Wave 67 Update on Issue #3 (Semantic Replay & Producer Hardening) — Remains **OPEN**

1. **All `ff87291` Replay Countermodels Defeated (`20/20 PASS`):**
   - `replay_semantic_w67.py` (AST `0/0/0`, `ctypes libgmp.so.10`, `fractions.Fraction`) enforces:
     - **Exact GCD equality** (not divisibility-only): rejects forged `G=1` and divisible-but-unequal `G=5` on `L=11015280`, and forged `G=1` at `L=4`.
     - **Exact `1/e_p` joint-order D1 weight** (not `1/p`): rejects `1/5` at `L=4`, accepts `1/4`, and matches `250/250` rows of `ff87291`'s `d1_corrected_arithmetic.tsv` (`64` `FREE_GT_1` rows, worst corrected bound `796123552721/1000000000000` at `L=2433600`).
     - **Exact Stage B semantic density check**: recomputes `qS`, `qR`, `nz`, `tcap`, `qTot` from full `gcd(2^L-1, 3^L-1)` and primes `5 <= p <= 22_000_000`; rejects forged zero `qS` and forged zero `qR` on `nz > 0` rows.
     - **Fail-closed CLI & structural checks**: rejects empty `--track`, `--per-track <= 0`, forged headers, duplicate `L`, legacy `d1_7` known bound `>= 1` on both `FREE_EQ_1` and `FREE_GT_1`, negative fields, uppercase hex, and `bit_length` mismatch.
   - Real stratified semantic replay: `8/8 PASS` across `D1_W66_14col`, `S18_regen_in95`, `S18_regen_w63delta`, and `S20_W66_100_200`.

2. **C++ Producers Hardened Against Missing/Empty Inputs (`16/16` Negative Tests Exit `2`):**
   - Patched `stage_b_s18_w67.cpp`, `stage_b_s20_w67.cpp`, and `gl_bypass_v4_w67.cpp` (`3/3` compile with `0` warnings under `-Wall -Wextra`, `590/590` S18 unit tests PASS, `16/16` missing/empty/header-only/malformed/out-of-range/`count=0` tests exit `2` with no output file created).

3. **Why Issue #3 Remains OPEN:**
   - Raw `S17`/`S19` shards and `855/875` unregenerated S18 rows remain in external W64 archives outside the repo; full provenance pinning is still required before closing. **Erdős Problem #203 remains OPEN.**
