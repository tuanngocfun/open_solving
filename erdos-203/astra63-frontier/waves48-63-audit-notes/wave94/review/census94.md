# W94 independent canonical census / typed registry audit

**PASS for existing public finite membership; HOLD for Issue #3 provenance and Batch 1B.** This is a separate bookkeeping and displayed-row arithmetic audit, not a fresh proof of earlier exclusions or completeness of a historical corpus.

## Replay

```sh
python -BO census94.py PATH_TO_WAVES PATH_TO_REGENERATED_CENSUS.tsv PATH_TO_W94_SOURCE > census94.json
```

Run after the independent W92 native replay regenerates the census. The script reads checked-in W67 archived selected S17/S18/S19 GE100 period lists, W89 cohort reconciliation, W90 actual arithmetic-row receipt and membership record, W91 cohort and cumulative join, and W92 direction rows and bookkeeping join. It additionally checks **every** regenerated census row with pure Python trial-division primality, exact pow and removal-of-prime-divisor joint-order minimality. No target W94 verifier is imported or used to decide these results; the incoming registry is extracted statically via AST.

## Independently reconciled

- Shards 183 + 182 + 192 are pairwise disjoint and yield 557 distinct positive periods.
- W89's 85, W90's 45 actual arithmetic receipt IDs, W91's 22 and W92's 8 direction row IDs are pairwise disjoint subsets of those 557. Their union is exactly the 160 in W92's join.
- Recomputing from W89's 213 historical claims produces 53 unverified claimed IDs and 344 other open IDs, disjoint, covering the 397 remaining. The 8/12/4/37 batch partition agrees exactly with the W92 join.
- Regenerated modern census SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`. 49,240 distinct (L,p) rows, 557 distinct periods, 10,157 distinct prime/order pairs. Each p is an actual prime in [5,22,000,000]; e is the exact minimal joint order and divides both L and p−1. All eight canary rows contain **exactly** the 768 known census incidences. Row checking by itself does not establish completeness; rely on independent generation replay for that.
- All seven W94 playbook §3 digest anchors match. Batch 1B/1C/tail digests use **sorted-ID** LF serialization, not rank order; pin the execution order separately if required.

## Registry type confusion (P0 for claimed provenance)

All ID-list digests below refer to ascending decimal integer lines with trailing LF. A GCD TSV and a census TSV are different schemas, with different row meanings. The incoming registry has three incorrect semantic bindings, independent of whether all bytes match a digest.

| Incoming record | Claimed rows | Actual pinned object | Correct SHA-256 |
|---|---:|---|---|
| W90_CERTIFIED_45 | 45 | Certified160, not W90 additions | `d82d4a02d4eb962a5dd76f766542d5ef021761a5aee468b42babc0a9f26be928` |
| W91_CERTIFIED_22 | 22 | Other344 OPEN, not W91 additions | `12fd7e00de6c6c0f99d1f03174cd127ce2242f66ddcb4f135f30008761a6d58a` |
| W92_BATCH1A_8 | 8 | Correct W92 GCD TSV, but must type as `L,hex(G)` rather than ID list | `631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9` |
| W89_UNVERIFIED_53 | 53 | Correct 53 pending IDs | `c06b17ac448eb7b46715886413495b6308afad17eecd33cf69613cf2aacb008e` |
| LEGACY_PROXY_748_READONLY | 748 | Modern 49,240-incidence cutoff census, not historical unresolved set | **unknown** |

A comprehensive typed-registry proposal with hashes and counts is in the generated JSON. Use distinct roles `W92_BATCH1A_IDS_8` and `W92_BATCH1A_GCD_8`; require actual parsed row count, exact schema, ID membership, and disjoint union to be recomputed. Preserve `MODERN_CENSUS_GE100_22M` as its own role. The legacy proxy has unavailable original data and must be represented as a missing record with an explicit HOLD/UNSUBTRACTED state, not assigned an unrelated valid hash.

No evidence here recovers the historical missing shards, `CNT_E` data or original 65,145/10,163 overlap; no subtraction of historical 748, no change to 160/557, and no original all-period/global claim. This audit does not authorize Batch 1B.
