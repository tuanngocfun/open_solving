### Wave 66 Update on Issue #3 (Hardened Finite Replay, D1 14-Column Evidence Batch, S18 Provenance & S20 `[100, 200)`)

1. **Unified Fail-Closed Replay (`replay_finite_certificate_w66.py`, AST `0/0/0`):**
   - Integrates `w64_gate_review.py` checks, all three `38c36fe` S17 shape/sign/hex/bit-length guards, exact `Fraction` bounds for D1 14-column rows, and direct `ctypes libgmp.so.10` naive full-GMP divisibility replay.
   - **`20/20` adversarial & mutation tests PASS** (`test_replay_w66.py`, incl. all 3 `38c36fe` S17 real-fixture mutations).
   - **`18/18` stratified naive full-GMP replays PASS** across all 6 finite tracks (`D1 2M..2.5M`, `D1 2.5M..3M`, `S17`, `S18`, `S19`, `S20`).
2. **S18 11 Missing Raw Shards — Exact Provenance & Deterministic Regeneration:**
   - Proved exact pairwise-disjoint partition: `329,601 (Stage A) + 3,363 (Stage B cum W63) + 187 (in95_100) + 182 (GE100) = 333,333`.
   - Exact union of the 11 missing shards is **`875` rows**: `688` W63 delta (`== s18_sb_remaining_w62.txt`, SHA-256 `5b77897b...`) + `187` `s18_in95_100.txt`.
   - Patched `stage_b_s18_regen.cpp` to remove hardcoded `/working_dir/...` paths (`590/590` unit tests PASS); deterministic regeneration of a 20-row slice (`10 in95_100 + 10 W63 delta`) produced **`0/180` math-field mismatches** (100% exact match vs archived cumulative TSVs). Original per-shard split boundaries remain unrecoverable.
3. **Direction 1 `2M..2.5M` Physically Packaged 14-Column Batch:**
   - Closed **`+250` new periods** (`L ∈ [2,430,234 .. 2,434,104]`: `186 CLOSED_FREE_EQ_1 + 64 CLOSED_GT1_FACTORED`, `0 HOLD`, `0` duplicates, worst bound `796123552721/1000000000000 < 1`).
   - Independently verified **`64/64` `FREE_GT_1` rows** via naive full-GMP `naive_gcd_verify.cpp` (zero dyadic split).
   - Archived evidence-backed total advances **`27,500 -> 27,750 / 32,031` (`86.63%`, `4,281` remaining)**.
4. **Direction 2 `S20` Stage B `[100, 200)`:**
   - Closed **`100/100`** (`0` open, `0` `CNT_E` mismatches, `0` overlaps, worst `qTot = 10252499/11019600`, `5/5` naive full-GMP exact matches).
   - Updated S20 total: **`326,982 / 333,333` (`98.0947%`, `6,351` rem: `181 GE100 + 194 in95 + 5,976 SB`)**.

**Status:** Keeping Issue #3 **OPEN** pending full 875-row S18 regeneration commit or formal scope-narrowing decision on the 11 unrecoverable raw shard boundaries.
