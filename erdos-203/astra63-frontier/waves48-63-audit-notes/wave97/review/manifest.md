# W97 manifest binding and public cohort audit

**Scoped PASS for exact historical W92 canary fixture authentication; HOLD as a general production gate.** Checked repository head `817a414600f7f38b698587624d8a4b8406aea408`. The incoming W97 script's live master `--verify-live-manifest` exited 0 under `-BO`, with empty errors, 15 role constants, 4 ordered batches and 61 LPF values. The manifest standalone eight selftests also PASS. This is an input-byte receipt, not a new replay of native GCD/conditional exclusion proofs (W96 did that).

Independent public reconstruction from W67 selected S17/S18/S19 actual shards, W89–W92 receipts and separately recompiled W95 C++ census:
- Raw disjoint canonical selected cohorts: 183+182+192=557.
- 85+45+22+8=160 certified; 397 open = 53 still unverified +344 other.
- **15/15** role pins match independently computed typed SHA-256 and row counts, including 49,240-row regenerated contemporary census, and 8-row full/folded fixture equality.
- Ordered 1A/1B/1C/tail membership and sorted/ordered digests match (8/12/4/37); all 61 largest prime factors reconstructed independently, min 13 max 2179, LF and JSON hashes match; direction row order equals 1A.
- Fixture files 4/4 actual length and SHA-256 pins match the committed W92 bytes.
- No Batch 1B run or new exclusion; 160/557 remains unchanged.

## Scope limits and next acceptance gate

The production fixture-directory path is correctly strict for the four pinned files and rejected each ordinary altered-data example in `manifest_scope.json`. It does not regenerate the 15 typed streams, recompute actual GCDs or prove residual conditional geometry; `roles_bound` is the length of an internal dictionary. The live command calls only this fixture binder. The lower-level `verify_join_and_direction` has a limited object-level contract: it checks top-level keys, exact batch order/hashes, LPF alignment, row/bin key sets and claimed GCD/census digests, not the nested ID/count lists, scope text, or numeric row proof. Such object fields are therefore only authenticated by the immutable file-byte pins via the main path. They are not independently verified mathematical semantics. The governance locks are embedded constants, not live GitHub or current-run receipts. Thus label `PASS` as exact pinned W92 fixture authentication, not a complete general gate nor authorization for Batch 1B; to generalize, build explicit versioned typed raw role reconstruction and complete proof replay for the new exact cohort, with the expected track receipt and live CI/state checks separate. Continue to distinguish the independent oracle evidence here from the stock checker behavior.

Historical original W87/W88 748, raw CNT_E/S17/S18/S19 missing shards and original cohort joins remain unverified and unsubtracted. Issue #3 OPEN, #4 OPEN, PR #2 HOLD.

## Replay

```bash
python -BO manifest_oracle.py "$WAVES" "$W97_SOURCE"
python -BO manifest_scope.py "$W97_SOURCE" "$WAVES/wave92/review"
python -BO "$W97_SOURCE/test_w97_master_regression.py" --verify-live-manifest "$WAVES/wave92/review"
```
Independent reconstruction receipt `manifest_oracle.json`; stock live receipt `manifest_live.json`; object-versus-pinned-fixture scope receipt `manifest_scope.json`. No repository mutations.
