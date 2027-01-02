# W97 independent CDCL producer peer review

**Scoped improvement proposed; generic proof-producing release HOLD until upstream applies and tests it.** I independently reproduced the earlier producer initialization defect on ordinary small Boolean formulae. A mathematical classification of UNSAT and a valid RUP certificate are separate outputs.

## Root cause and direct examples

The constructor assigns original clause IDs while simultaneously emitting learned empty-clause IDs when it sees contradictory units. DIMACS IDs are fixed by original clause position, so emitting learned IDs before allocating all originals shifts later original IDs. For `[[1],[-1],[2]]`, the unmodified solver gives UNSAT but emits `3 0 2 1 0`, colliding with original ID 3. In `[[]]`, it gives UNSAT but emits no proof. In `[[1],[-1],[2],[-2]]`, it emits two empty-clause lines, despite the checker requiring that proof finish at the first empty clause.

An ordinary propagated contradiction `[[1],[-1,2],[-2]]` already emits a valid proof `4 0 1 3 2 0`. This illustrates that the identified defect is constructor proof emission, not evidence of incorrect mathematical truth classification in these examples.

## Minimal proposed fix and measured results

Allocate all originals and their activity counts before beginning a second pass over clauses. In the second pass, at the first original empty clause emit a single learned empty clause using its original ID as the sole RUP hint; at the first contradictory unit emit a single learned empty clause using the two original unit IDs as hints. Set the corresponding existing conflict flag, advance the learned ID exactly once, and stop the scan. No general algorithm changes or relaxed checker rules are needed.

The accompanying `cdcl_peer.py` constructs only a temporary local patched copy from the exact stock source; the incoming source is unchanged. It compares the stock and proposed results against full truth tables on all 512 subsets of the nine distinct non-tautological clauses (including empty) over two variables plus 200 seeded three-variable clause subsets (712 total).

| Implementation | SAT true cases | UNSAT true cases | Incorrect or unknown classifications | Invalid SAT models | Invalid UNSAT receipts |
|---|---:|---:|---:|---:|---:|
| Stock | 142 | 570 | 0 | 0 | 469 |
| Proposed local patch | 142 | 570 | 0 | 0 | 0 |

All 570 proposed UNSAT receipts are accepted by the existing unmodified RUP checker. The repaired contradictory-unit example emits `4 0 2 1 0`; the original-empty case emits `2 0 1 0`; the two-conflict example emits exactly `5 0 2 1 0`. These ordinary test cases supplement (and do not replace) the W97 small-period proofs. This is finite verification of the proposal only, not a general CDCL correctness theorem or claim of new frontier exclusion.

Replay: `python -BO cdcl_peer.py PATH_TO_W97_SOURCE`. Exact results are in `cdcl_peer.json`. Recommend implementing the patch upstream and making accepted proof receipts mandatory for each UNSAT result across generic CNF and auxiliary AMO regressions; retain separate complete-arithmetic/CNF binding gate. PR #2 stays HOLD; Issues #3/#4 remain open.
