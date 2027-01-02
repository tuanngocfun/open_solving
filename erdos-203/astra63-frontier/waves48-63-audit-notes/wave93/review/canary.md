# Batch 1A live replay / W93 CLI independent receipt cross-check

**Scoped PASS:** W92's already-accepted eight finite directional exclusions independently replayed. W93 CLI reports four successful two-period shards, each genuinely testing the same joint GCD only; **no increment** to W92’s 160/557. No full W93 verifier certification is inferred. No additional large GCD executed by this reviewer.

* The W92 public replay command regenerates the canonical census, runs fold/direct, checks W92 stored files with `cmp`, regenerates directional results, invokes its peer checker, regenerates join, and runs H3/neg1 local checks. Live log reports census digest OK, eight full-power GCD bit lengths, 18 mutations rejected, both fold and batch 8/8, directional peer PASS (768 known prime rows; 6 residual factors and 6 bins), 11 directional field mutations rejected, exact join160, H3 affine-local PASS, and neg1 533 rows/11 strict/0 Kummer. Log reaches the final command under `set -euo pipefail`.
* Fresh W93 production CLI receipts: all four shard JSON files say `PASS`, `all_passed=true`, exact scope `JOINT_GCD_REPLAY_ONLY_NOT_FULL_CERTIFICATION`, report the correct W92 pinned SHA, and each lists exactly its paired input IDs. All 16 TSV rows match the expected columns, positive canonical decimals, both bases 2 and 3 once per L, modulus equal to claimed GCD, and exact claimed GCD equal to W92's hex ledger. No missing or duplicated shard keys across the eight IDs.
* The source's `verify_tsv_file` calls the dual-route GMP joint-GCD verifier for each joined pair, comparing the supplied `claimed_gcd` against both routes. Its `modulus` column is not consumed; the separate crosscheck confirms this particular input's modulus agrees with its GCD. A true CLI PASS is therefore only a joint-GCD equality receipt, not a proof about `modulus`, directional prime completeness, or residual coverage. The public W92 directional peer remains necessary.
* The separate diagnostic `canary.py` (in the audit ZIP) verifies fold/batch byte equality and directional GCD hash/row join, independently checks exact W91/W92 set partitions and W92 log, and binds each shard TSV/JSON by SHA256. The result is in `canary.json`. Replay: `python canary.py PATH_TO_AUDIT_WORKSPACE` (requires sibling `waves/` and `live/`).

Eight IDs (sorted): 10225800, 10299960, 10322400, 10474200, 10701600, 10867500, 10909800, 10920000.

GCD ledger SHA256: `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9`. Direction SHA256 `7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96`. Join SHA256 `4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582`. Exact worst directional bound 209171/234600 at L=10322400; strict margin 25429/234600.

| Exact partition | Count |
| --- | ---: |
| canonical | 557 |
| W91 finite union | 152 |
| W92 Batch 1A disjoint accepted IDs | 8 |
| W92 union, W93 unchanged | 160 |
| remaining | 397 |
| old unverified claims remaining | 53 |
| outside old claims | 344 |

W93's joint-GCD CLI canary is not new finite evidence and provides no basis to close either global proof issue. This review verifies receipt/ledger consistency, not process exit status independently; parent orchestrator owns exit status of concurrent CLI jobs and public replay.
