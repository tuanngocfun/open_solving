# Council — provenance, ledger and Issue #3

**Vote: RELEASE scoped authentic input integrity and inherited finite registers; HOLD archive/provenance claim and PR #2 / Issues #3–4.**

Reviewed specialist `provenance/REPORT.md` and root `lineage.json`. Ten fixed checkpoints, nine real Git ancestor tests with rc=0. The independent SHA and manifest checks establish exact identity for the received archive (201161 bytes, 43 unique ZIP members, 42 manifested files, SHA-256 `3708627ce28918ff3172e39d58ed39ea4af30f0c2b42c90bbec06ecb1167ef07`); they do not prove an archive contains all historical records. Stock checker is an internal consistency verifier, not an externally authenticated origin or required-membership proof. A self-consistent incomplete inventory is insufficient.

## Independent read-only register cross-check

Read immutable `41bc2c7` Git blobs for W101 `review/finite_ge100_register.json` and W102 `review/finite_beyond_ge100_register.json`. Compared their integer period sets directly to the received W105 witness and W102 certificate IDs. Results:

- prior 160, new 397, canonical 557; the prior/new sets are disjoint and their union is exactly canonical;
- 32 distinct Beyond-GE100 periods disjoint from canonical GE100; W105 inherited certificate list has exactly those 32 IDs;
- all three W105 cutoff-free base periods (10004400, 10208880, 10462320) already belong to the ratified W101 397 subset. Zero new pure-period IDs from these receipts. A conditional hybrid envelope does not create new entries or change the pure-cover cohort;
- both prior registers explicitly label historical748 UNKNOWN_UNSUBTRACTED and original Batch1B NOT_EXECUTED.

The W101 actual mathematical finite exclusion of 12 Batch1B IDs by an alternative method is not execution of the original historical protocol. The missing S17/S18/S19 original shards and historical 748 cannot be inferred from hash-linked descendants or mathematical agreement, nor should 748 be subtracted from a denominator/ledger. W105 contains no authenticated original archives supplying that missing scope. No governance closure follows from the numerical passes or provenance check.

## Acceptance criteria

Recover externally identified original bytes with archive inventory and source provenance, pin their actual hashes and validate the expected row identities, completeness and disjoint joins; execute the original protocol with checks and receipts if claiming it was executed. Otherwise retain explicit UNKNOWN_UNSUBTRACTED / NOT_EXECUTED and record separately labeled alternative exclusions or an explicit scoped replacement agreed for Issue #3, without rewriting history. Keep authentic original W105 archive immutable and separate review artifacts. Externally pin expected package SHA and membership; do not label syntactic lineage as actual ancestry unless Git or equivalent independently verified evidence is included.

Existing default branch stays untouched; publish accurate scoped findings on review branch only.
