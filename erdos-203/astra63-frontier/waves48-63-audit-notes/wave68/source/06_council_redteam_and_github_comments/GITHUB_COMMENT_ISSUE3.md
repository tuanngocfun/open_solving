## Wave 68 Issue #3 Update — Pinned Replay, S17 Finding & S18 Scratch Regeneration

**Status: OPEN** (not ready to close yet; `845/875` S18 rows and S17 `L=10328400` discrepancy remain).

1. **All 5 `d31125f` Replay Countermodels Defeated (`replay_semantic_w68.py`, `19/19 PASS`):**
   - Composite residual factor `1105 = 5*13*17` at `L = 48` rejected via deterministic 12-base Miller-Rabin (`< 3.317e24`, fail-closed above).
   - Unpinned `known_sum_ceil` / `saving` zeroing at `L = 2430234` rejected via SHA-256 pinned `chunk_2m_w66_250_in.tsv` (`52d63290...0e2c`).
   - Legacy `d1_7` and `d1_14` status/verdict mismatches, unsampled malformed `stage_b` rows (100% row preflight), and duplicated `--track` names/paths all rejected fail-closed.
   - Unified 5-track replay (`D1_W66_STRICT`, `S19_RESTORED_IN95`, `S18_REGEN_IN95`, `S18_REGEN_W63D`, `S20_W66_B2`): **`476/476` preflight PASS, `10/476` stratified exact GMP PASS**.
2. **New Finding on Restored `S17` Shard (`s17_in95_100_sb_w64.tsv`):**
   - `191/191` structural preflight PASS; `L = 10000080` exact GMP PASS.
   - **`L = 10328400` fails strict `qR` equality by exactly `+1/1200`**: `G_hex` (798 bits) and `qS` (`44141/45904`) match verbatim, while exact recomputation gives `nz=1, tcap=1, qR=1/3442800` vs claimed `nz=2, tcap=2, qR=287/344280` (conservative over-bound from leaving `e = 1200` unstripped).
3. **`s18_cnt_e.txt` Scratch Regeneration Breakthrough & New S18 Batch `[10, 20)`:**
   - Regenerated `s18_cnt_e.txt` from scratch (`PMAX = 22,000,000`, `EMAX = 10,666,666`), matching **`877,656` lines / `8,690,536` bytes / SHA-256 `e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893` byte-for-byte** — no need to vendor `cnt_e` files in Git.
   - Executed `stage_b_s18_w67_strict.cpp` on NEW indices `[10, 20)` of restored `s18_in95_100.txt` (`6.3s` wall, `0.634s/L`), matching restored `s18_in95_100_sb_w63.tsv` on **`10/10` rows / `90/90` non-timing fields** (`30/875` total regenerated).
   - Strict C++ producers: `3/3` compile (`0` warnings), `590/590` S18 unit tests PASS, `46/46` malformed negative tests PASS (`rc=2`).
