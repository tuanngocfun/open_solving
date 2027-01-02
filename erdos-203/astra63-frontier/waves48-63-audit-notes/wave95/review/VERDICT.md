# Wave 95 independent review — HOLD

**Erdős Problem #203 remains open. No default-branch merge, no Issue #3/#4 closure, and no Batch 1B clearance.** Reviewed W95 against public review head `28f52820da9a2bf056763332c3241da3091f85c5` and default branch `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009`.

## What independently passed
- Source ZIP: 48,227 bytes, 15 regular files, CRC clean, SHA-256 `2afc5b0907eac341785d216f6cd3f035856e5b980bd529e26c94010d391b5efd`. All 15 supplied source hashes match; incoming source itself is not published in this review.
- Clean portable master test under -B and -BO: **11/11 children PASS**, all five checks green; -BO master still invokes its children under -B.
- Full native replay through the W94 independent bounded driver regenerated the 22M census, folded and full GMP GCD, exact directional/peer proofs and join. **8/8**, 768 known incidences, six residual primes and six bins, strict worst bound 209171/234600 at L=10322400, margin 25429/234600. 18 direct +11 peer mutations reject. W95 genuine master live entrypoint also passed all four checks.
- Core factor-free residual order-support math improved: 76,752 independent small support comparisons, 4,984 AP/cutoff comparisons, all six existing bins match; no novel exclusions. W95 typed registry all 15 metadata roles match; a separate C++ census implementation reproduced all 49,240 rows and authenticated 14 available public objects (historical 748 remains unavailable).
- Corrected QR/NQR geometry and explicit subgroup examples verified; no arithmetic transfer theorem established.

## Confirmed remaining proof-level blockers

| Group | Defect | Acceptance criterion |
|---|---|---|
| Native GCD | A coherent candidate bundle with G=7 instead of the actual G for L=10920000, equal rehashed fold/batch, and recomputed fractions returns PASS in direct, gate and master. A separate G=1 for L10701600 passes direct and gate. | Independently compute the exact full/folded native GCD, then bind all known/residual factors to it. The provided truncation test only deletes a row. |
| Cohort | Replacing an inherited period with an unrelated ID while preserving counts/joins still passes. The census hash is not checked; arbitrary batch1B/1C/tail content is ignored. | Regenerate/authenticate canonical IDs and typed per-cohort membership; check exact join/batches and expected digests against trusted inputs. |
| Residual/Fresh | Core residual row arithmetic improved; standalone bundle wrapper accepts forged tail even for R=1 and invalid q/k; fresh helper accepts supplied counterfeit G and does not compute correct conditioned known mass. TSV command is parsing only. | One shared strict row implementation, verified GCD, exact conditioned known/coset law and cutoff; explicit scope for parsing. |
| Master | Positive headers and contradictory child results can still be accepted in controlled source-compromise mocks; production actual coherent-data false acceptances are separate from mocked child receipts. | Authentic source/proof entrypoints and typed exact reports; test real arithmetic rather than just self-reported counts. |
| Issue #3 | Corrected typed metadata constants, but only a selftest; no verification of original raw artifacts. 748 historical hash remains UNKNOWN. | Verify parsed/hashes of original data and exact record-level historical intersection; do not subtract 748. |
| Issue #4 | Corrected local construction, but source selftest tests wrong core quadrant and incomplete extension; H3 reformulation does not prove original algebra/actual-prime transfer. | Original branch-union/rank, reciprocal root, mixed convolution, all48 and all-k/r=1 proofs plus actual arithmetic realization. |

Numerical conclusion unchanged: **160/557 already independently certified**, 397 remaining (53 prior claims +344 other). 152 earlier results are inherited, not individually re-proved by this canary replay. No new period, no mathematical counterexample to the global problem. The historical 748 is unsubtracted. No external submission.

## Evidence
- [Native replay](live95.md), [gate](gate95.md), [master](master95.md)
- [Residual](residual95.md), [fresh](fresh95.md), [exact GCD proof contract](native_math95.md), [conditional stripe lemma](conditional95.md), [provenance](prov95.md), [independent registry/census](registry95.md)
- [H3/realization](h395.md), [geometry council](geometrycouncil95.md), [QR miss lemma](lemma95.md)
- [Exp1](exp1_95.md), [Exp2](exp2_95.md), [Exp3](exp3_95.md), [Exp4](exp4_95.md), [exploration council](expcouncil95.md), [restricted-point peer](satpilotpeer95.md)
- [Council](COUNCIL.md), [final council](final95.md), [next steps](rank95.md), [replay](REPLAY.md)

Only scoped independent results and review artifacts are published on the review branch. New general proof promotion remains blocked.
