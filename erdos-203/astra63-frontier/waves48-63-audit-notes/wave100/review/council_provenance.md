# Wave 100 provenance council verdict

**Vote: scoped RELEASE of inherited finite replay and independently checked fan certificates; HOLD PR #2 and keep Issue #3 OPEN.** Issue #4 also remains OPEN under its separate mathematical obligations. This vote is grounded in exact artifact checks, not the number of agent votes or self-test passes.

## Independent identity and membership reconciliation

The parent checkout resolves to `98634971af2f17aea98ada06fa72a9f8959e0e5e`. I independently read the raw four W92 files from the parent, parsed the incoming standalone v4 pin declaration, and verified exact bytes against each SHA-256:

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| join.json | 28,859 | `4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582` |
| direction.json | 15,984 | `7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96` |
| fold.tsv | 2,459 | `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9` |
| batch.tsv | 2,459 | `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9` |

Fold and batch are identical byte streams, so four pinned names represent three distinct contents. The incoming zip has no raw copies of these files. The independent archive replay, not the v4 label, provides verification.

All seven archived membership arrays are strictly typed integer lists with no duplicates. Three exact pairwise-disjoint partitions pass:
- canonical = finite_union + remaining = 557 = 160 + 397;
- finite_union = inherited + canary = 160 = 152 + 8;
- remaining = unverified_claims + outside_claims = 397 = 53 + 344.

Canonical period range is 10,002,960–10,999,800. Neither 55,440 nor 65,520 belongs to this cohort. Their valid fan proof is separate method-level evidence; the canonical count must stay 160/557. Batch 1B stays NOT_EXECUTED.

The archive specialist's fresh replay also records 49,240 regenerated census rows, eight accepted directional bounds, 768 known incidences and six residual primes/bins, maximum 209171/234600 at 10,322,400. I reviewed the completed native replay receipt: all eight rows agree across full-power and modular exact-GCD routes. This re-establishes the eight canaries, not all 152 inherited exclusions. The separately recorded checkpoint ancestry chain agrees with pinned checkout identity, but previously archived input ZIP digests are prior-report strings, not a new byte-level verification of the old ZIPs.

## Why the original Issue #3 remains unresolved

The standalone v4 implementation checks literal metadata, arithmetic table pins, and direct-directory file inventory. It does not verify the semantic preimages behind the declared receipt hashes, nor authenticate the bytes of the separately referenced W92 files. A reference label is not proof, and direct-directory inventory should not be described as recursive coverage.

The adjacent redteam module defines a structurally different verifier under the same schema name (standalone has lineage_chain, parent_audit_commit and issue_3_historical_provenance; redteam has provenance_chain, reference_fixtures and bindings). The specialist's cross-verification found those schemas incompatible. The claimed 42/42 test outcome therefore cannot certify a single unified production v4 contract. Scope it to the tested entrypoints.

Historical W87/W88 original artifact, historical membership, and the requested original raw CNT_E/S17/S18/S19 provenance have not been recovered. Modern archived evidence cannot establish the historical 748 partition. Keep LEGACY_PROXY_748 UNSUBTRACTED and HISTORICAL_HASH_UNKNOWN.

## Closure criteria

1. Unify manifest schema and production verification; bind actual typed receipt preimages and verify the mathematical artifact appropriate to each role. Have regression tests exercise that same entrypoint.
2. Validate authenticated referenced bytes and declared ancestry, make inventory scope explicit, and publish deterministic replay records.
3. Recover original historical receipts, counts and identifiers and reconcile them exactly before changing historical exclusions or executing gated batches.
4. Keep independently ratified finite fan bounds separate from the historical ledger: these two small periods were already excluded by earlier repository claims; this is a useful independent direct fan-bound proof route, not two new GE100 exclusions or a solution of Erdős #203.

Scope limitation: this council independently checked raw pins, typed membership and source semantics and inspected the specialist's native/directional replay results; it did not recompute each native GCD a second time.
