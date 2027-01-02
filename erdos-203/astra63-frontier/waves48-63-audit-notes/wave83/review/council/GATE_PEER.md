# W83 council: live gate and detailed report reconciliation

**PASS, scoped execution/evidence; governance HOLD.** The council independently re-read the actual full preflight JSON at pinned 035e23d, reconciled it against the separate specialists' fresh evidence (not against mock fixtures), and executed `gate_peer.py` under Python optimized mode, exit 0.

| Measurement | Actual live / independently reconciled |
|---|---:|
| Pin chain | 664/664 Git-object and worktree byte hashes |
| Archive members | 15 entries, 14 payload hashes |
| Archive negative controls | 17/17 rejected |
| Unified live tracks | 9/9 |
| T01–T09 checks | 12 + 18 + 12 + 15 + 15 + 13 + 21 + 9 + 6 = 121 |
| T08 report-interface mocks | 152/152 rejected, 9/9 positive controls |
| T09 certificate-schema controls | 24/24 rejected |
| T09 prime certificate roots/nodes | 90/100 |

The outer dispatch and live gate both have empty errors. The independent T08 and T09 actual reports match the corresponding embedded live reports exactly apart from execution timing. The archive controls, report mocks and certificate-schema controls are **different tests**; do not count them as further mathematics evidence or conflate the 9 T08 checks with its 152 fixtures.

The independent detail reconciliation establishes:

- All 13 T01 periods join one-to-one to the independent fresh GMP computations; product of exact factor valuations equals the actual GCD hex, bit counts and SHA-256 agree. The disjoint matches have distinct endpoints, correct support membership and exact overlap charges. Recomputed additive charge minus overlap plus the tail agrees with every full bound and conservative AP bound, all strictly below 1. The 10 batch IDs are exactly the first 10 independently ranked positive-margin candidates. The 306 count refers to known-only margins before this batch, not proofs for the remaining 296 promising candidates.
- T02 modular classifications and ranks agree with independent row calculations; all three omission strata (17,136,680) reconcile. The original report's 90 sharpness check is separately supplemented by specialist direct evidence; the 29-slot conclusion has fixed-projection singleton A/B/C assumptions.
- All 6 T03 CRT counts and all original 4 prime-slope count dictionaries match independent enumeration. Rounded density numbers in the original are not exact rigorous upper bounds.
- T04 ledger counts, unique keys and all 8 local witness sets were checked directly, with every pair covered. The separate zero-v2/weight elimination evidence is in the roots specialist results, not implied by witness validation.
- T05 exact 2136 width-128 lower bound, deficit at 2135 and both AP aggregate partitions agree with independent solvers; no unrestricted arithmetic result follows.
- T06 57 residuals/92 roots/117 nodes and 75 rank-two/112 finite-root counts match separate certificate and rank checks.
- T07 public census counts and digest agree with independent provenance computation (557 periods, 49,240 incidences, 10,157 prime/order pairs and 9,169 distinct order values). Cross-track join accounts for all 13 exclusions and leaves exactly 544 outside the pilot, without decrementing an unrelated historical pool. The 85 S19 numerical replacements and missing historical originals remain distinct.

These checks improve on the wrapper's current report interface, which still does not independently enforce all detail-level arithmetic and ID joins (as noted in [T08/T09 specialist review](../gate/REVIEW.md)). Future general-purpose expansion must **not** count an unproved probable-prime residual as one exact prime beyond the deterministic range; this current batch is unaffected, with exact small-prime factors and matching conservative AP caps. The original synthesis's displayed GCD should read gcd(2^L−1,3^L−1). No new mock exploits or external tests were needed: independent evidence resolves the actual submitted report.

The gate label mentioning RELEASE should not override the source's HOLD governance. Keep PR #2 draft and issues #3/#4 OPEN pending complete provenance/census and unrestricted arithmetic lifting/CRT proof obligations. This is an independently reconciled scoped result, not a solution of Erdős #203.

Replay from W83's review folder:

```sh
python3 -B -O council/gate_peer.py --review . --out /tmp/w83_gate_peer.json
```
