# Track 10 and master coverage audit — Wave 104

**Scoped PASS for synthetic summary checks; HOLD as evidence of general gate completeness.**

Independent commands: from original package root, `python3 -B w104_redteam_gate_v4.py` and `python3 -BO w104_redteam_gate_v4.py`. Both exit 0 with 10/10 expected unique codes, passing AST hygiene and a real child interpreter flags probe. Outputs `stock_B.json` and `stock_BO.json` preserve results. The source hash is 8a3e40f7a0a227b10e08c2ee0d47a23760b7fc4689452f183431592390734c4e.

## What the 10 mutations actually test

Lines 625–717 construct an in-memory synthetic `make_clean_state()` and call ten local validators. Lines 870–889 mutate that state, verify distinct errors and count successes. No mutation exercises the shipped Top-K gate, real 48-row H3 executable, full provenance checker, or actual Lean compiler. The child probe tests the interpreter flags, not the mathematical producers. The check is a legitimate unit test and should be described that way.

The original master is stronger in several respects (real child calls for Tracks 1–6, W102 dual gate, provenance). However Track 4 only tests output file presence and code 0; Track 5 only requires status PASS; Track 6 samples rows 1,4,32,48 and one negative Row-32 case, not full 48 scope. Track 7 is static text hygiene without Lean kernel. Track 8 actually runs full 32-row W102 dual gate but **does not execute the new Top-K mode** in the master. Track 9 only requires the local manifest report status and count. Track 10 runs above summaries. Master 12/12 does not imply all stated mathematical semantics.

## Scope verification

`python3 -BO coverage_probe.py ../../source` independently confirms the local summary validators accept a zero-row complete summary, negative unfactored number, internally valid factorization for a different target integer, a global-exclusion boolean without a numerical independently verified K assumption, a prefix-only lineage anchor, and an empty supplied residual list; the last is correct for the explicit supplied list but does not prove that list exhausts the pool. Both static Lean checks accept the actual stock Lean file that the Lean specialist independently compiled and found fails. These observations concern summary validation coverage, not a claim that any forged mathematical result in the shipped positive dataset passed the independent audit.

The gate specialist/root independently observed real CLI witness semantics problems and H3 empty selection. These are not covered by the ten summary-unit mutations. Recommend actual CLI regressions for exact bound vs witness, all scope binding, valid universal bound false-rejection at a single center, empty/nonunique/reversed H3 selection, full 48-row receipts, complete factor proofs and inventory pins, and actual Lean compilation. Keep the unit fixtures but separate them from end-to-end results. For any global K-dependent statement require a mathematical proof of that premise; the Boolean flag is not evidence.

No new period exclusion or closure of Issue #3/#4. PR #2 remains HOLD; keep both finite registers 557 and 32 separate.
