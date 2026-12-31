# W94 gate council: independent scope and acceptance review

**HOLD Batch 1B and default merge.** The genuine eight W92 proofs are intact and were freshly replayed by the live team. The incoming W94 release interface is not yet a complete certificate or provenance gate. No new period is asserted by this council.

## Independently executed probes

Run `python -B gatecouncil94.py W94_SOURCE WAVE_AUDIT_ROOT REGENERATED_CENSUS`. The W94 sources and W92 reviewed artifact bytes are untouched; all mutations are copies in a temporary directory. The observed log accompanies this report. These are independent executions, not merely agreement with the prior reports.

| Probe | Observed exit/status | Interpretation |
|---|---|---|
| Genuine pinned four-file master | 0 PASS | Scoped arithmetic replay works |
| Replace join with contradictory JSON, unmodified master | 0 PASS | Real input validation defect |
| Nonexistent fixture dir, gate peer selftest | 0 PASS | Skipped execution incorrectly reported as green |
| Omit batch TSV, unmodified direct CLI | 0 PASS | Optional second ledger |
| Omit batch TSV, unmodified master | 1 FAIL | Master catches missing file |
| Duplicate exact GCD row, refresh both TSVs and direction hash, direct CLI | 0 PASS | Canonical ledger multiplicity not enforced |
| Same duplicate input, master | 1 FAIL | Stronger second pinned direction phase protects this particular entrypoint |
| Genuine W93 bounded canary + actual census + negative controls | 0 scoped PASS | Eight-proof independent arithmetic checker works |
| W93 bounded canary with malformed join only | 0 scoped PASS | Join was intentionally outside its advertised scope, not evidence of join authentication |
| W93 bounded canary with duplicate ledger | 1 FAIL | Pinned GCD table rejects |
| W93 bounded canary with changed census | 1 FAIL | Independent census pin rejects |
| Substitute a status-only contradictory child in isolated source copy and four garbage fixtures | 0 PASS | Mocked compromised-source trust-boundary defect, not a false arithmetic proof accepted by genuine verifier |

The first two probes use the actual unmodified incoming source and actual numerical fixtures (three of four unchanged in the second probe). The last is a separate mock. Never conflate these categories. Source inspection also confirms the gate peer only runs eight actual directional certificates, then accepts nine per-track status declarations under independently computed hashes; checks for true replay, nonzero count and no errors remain caller assertions. The residual and provenance teams demonstrated separate arithmetic and semantic counterexamples; do not elevate hash integrity to mathematical correctness.

## Ranked acceptance criteria

1. **P0: Bind actual inputs and execution.** Require explicit paths, exact schema and pin roots from approved Git history, strict duplicate-free fixed eight-ID ledgers, matching independently computed full and folded GCDs, freshly derived canonical census and exact factor/bin coverage. Run the W92 peer arithmetic on fresh artifacts including residual minimal joint orders and exact mass. Require exact eight-row summary (768 known incidences, 6 bins, worst 209171/234600 at L=10322400), exact row IDs, every strict bound below one, and all negative controls. If artifacts or native dependencies absent, return nonzero or clearly non-promoting SKIP, never PASS. This is the fixed canary's acceptance rule and does not generalize to arbitrary new IDs.
2. **P0: Authenticate the actual join.** Check full externally anchored join bytes and semantic disjoint set union, identity counts, canonical census rows, all 160/53/344 cohort assignments, and an 8+152 finite union. Do not accept a standalone list hash or contradictory root metadata. Master must invoke the actual joined validation, not require the file only. Missing, wrong, malformed and different rehashed joins all reject. Historical intersection remains unknown; no subtraction from 748.
3. **P0: Separate status receipts from proof evidence.** Replace nine asserted status rows with mandatory per-track replay over typed artifacts and deterministic verifier source pins; check exact cohort memberships, true boolean flags, complete result contents, expected checks and error states. No successful child invocation with contradictory status or false checks. Explicitly model the script-integrity trust boundary; an arbitrary replacement executable can always lie, so independently pinned verifier code and reviewed output semantics matter more than invented cryptographic receipt fields.
4. **P1: Portable, fail-closed tests.** Remove implicitly discovered hardcoded fixture directory, correct the L12 synthetic expected 1/4 bound and make standalone/fixture/native modes explicit, run with and without optional dependencies, verify malformed input returns structured failure. Extend strict JSON decoding to exact integer schema (reject float syntax including nonfinite exponent overflow), duplicate ledger rows, symlink ancestors and unknown fields. Add genuine-versus-mocked regressions to CI. Passing staged fixtures is not a clean package pass.
5. **P1: Keep proof-level scope separate.** Generalization to Batch 1B requires actual recomputation and typed evidence for each newly reviewed period (not simply reusing the pinned eight canaries) and independent certificate acceptance. Historical #3 missing provenance and #4 original all-row/all-k arithmetic transfer are independent blockers. Explicitly preserve PR #2 DRAFT/HOLD, issues #3/#4 OPEN and the 160/557 status until genuine new certs are established.

The prior W93 bounded checker and fresh W92 upstream replay jointly support the eight scoped certificates, not the complete W94 gate. Reject a release decision that equates the successful eight proofs, staged test counts, or reissued hashes with general acceptance.
