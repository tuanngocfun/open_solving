### Wave 65 Audit Review — Issue #3 (`OPEN / HOLD` Confirmed)

**Summary:** `w64_gate_review.py` passes **8/8** unit tests, verifies all **18** pinned inputs, and confirms **0 duplicate `L`** across all 7 archived ledgers (`27,500 + 25,000 + 191 + 3,090 + 3,363 + 3,417 + 200`). `replay_finite_certificate.py` passes **15/15** (`38s`, AST `0/0/0`).

However, our 18-case adversarial negative/mock suite shows Issue #3 cannot be closed yet:
1. **Shipped replay bypasses `14/18` adversarial cases** (empty/comment-only/malformed/duplicate/traversal/symlink manifests, dict-overwriting duplicate `L`, missing GT1 primality check, and discarded D1 `qS`, `known_sum_ceil`, `anchor_saving`, and full `ub_frac < 1`). Strict gate + GT1/GCD checks catch **18/18**.
2. **Sampling coverage:** `replay_finite_certificate.py` replays only **15 / 63,054** archived periods (**0.0238%**): `6/52,500` D1 (`0` W64 new rows), `9/10,354` S17–S19, and `0/200` S20.
3. **Missing historical provenance:** **11 raw S18 shard files** (`s18_sb_w63_c0..8.tsv` and `s18_in95_100_sb_w63_c0..1.tsv`) are absent from both the archive and repository.
4. **CLI portability:** Fixed `verify_s17_in95_w64.py`'s 4 hardcoded `/working_dir/...` defaults (plus 2 relative AST paths) in `verify_s17_in95_w65_portable.py` (`OVERALL=PASS`, AST `0/0/0`).

**Exhaustive Replay Cost Benchmark (`ctypes + libgmp.so.10`, single core):**
- Naive shipped loop: `~41.6 CPU-hrs` (`1,841s/1k` D1, `5,037s/1k` D2).
- Order-indexed `e_p -> [p]` GMP architecture: hits the `~12.1 CPU-hr` GMP GCD floor (`~6.25h` D1 + `~5.80h` D2), feasible in `~1–1.5h` wall-clock on 8–12 cores.

**Wave 65 Frontier Progress (with upgraded Issue #3 14-column D1 schema):**
- Dir 1 `2M..2.5M`: **`+625`** closed (`28,125 / 32,031 = 87.80%`, `3,906` rem, `12/12` independent naive-GMP checks PASS).
- Dir 2 `S20`: **`+100`** Stage B closed (`326,882 / 333,333 = 98.0647%`, `6,076` SB rem, `0` `CNT_E` mismatches).

**Required to close #3:** wire `w64_gate_review.py` into `replay_finite_certificate.py`, add full D1 bound & GT1 primality checks, recover/regenerate the 11 missing S18 raw shards, and execute batched exhaustive exact stripped-GCD replay.
