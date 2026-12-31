# W93 independent council: Gate, provenance, fresh verifier

**Decision: old W92-specific regression fixes accepted in scope; W93 release gate remains HOLD.** No new certified finite period, no historical cohort subtraction, no unlock of Batch 1B. PR #2 HOLD, Issues #3/#4 OPEN. This council did not modify the source or repository.

## Independent reproduction

From the audit directory I independently reran:

    python -B review/gate.py source
    python -B review/prov.py
    python -B review/fresh.py source/w93_fresh_verifier.py

All observations in the separate audit package’s gate.md, prov.md and fresh.md reproduced with exit status 0 of these *probe runners*; their deliberately accepted invalid inputs do not become valid evidence.

- Gate now rejects consistent hashes over nine explicit FAIL artifacts, shared paths, stale W90 revision even if rehashed, negative/arbitrary Batch 1A IDs and explicit boolean pooled=true. The status fields are now tested, but any party can supply PASS status and recompute all hashes over content that explicitly states no replay took place. The genuine arithmetic payload, expected digests, complete 557-row membership, authenticated origin and metadata-to-track binding are absent. Four false acceptance probes reproduced.
- Issue #3 checks missing/tampered files even with implicit base-dir, canonical record names, unique registry completeness, revision literal, unknown/null status and intersection arithmetic. Five arbitrary byte strings with matching self-issued digests, swapped canonical record IDs, and both contradictory fabricated joins (0 and 10,163) were all accepted. These are record-label and hash-consistency improvements, not provenance authentication. Actual original rows are still absent; do not unlock or subtract.
- Fresh exact GCD helper genuinely rejects an incomplete claim of 5 at L=12 and accepts 455. Production CLI rejects fallback and extra columns; it explicitly scopes itself to joint GCD only. Zero-tail helper nevertheless accepts an incomplete list [5] (quotient 91), repeated 5s and a full list with fabricated known mass; caller-controlled rational bins accept both a tiny forged sum and an entirely absent proof. The CLI ignores modulus and accepts reverse base order/internal blank lines. The actual verified W92 directional record for L=10322400 has zero tail, not the unbound synthetic nonzero tail supplied in W93 fixtures.

## Additional independent CLI probe

    python -B source/w93_gate_peer_validator.py --selftest --manifest /tmp/nonexistent.json --base-dir /tmp

returns exit 0 and PASS. The exact same invocation without --selftest returns exit 2 and E_MANIFEST_FILE_NOT_FOUND. The provenance and fresh CLI mode bypasses were also reproduced by their respective runners. Require mutually exclusive action modes, and label fixture/AST-only outputs independently of production verification.

## Trusted prior finite partition check

The W92 review/join.json checkout matches the bytes from git show at the locally verified exact commit 23e4de8e6870552d85dcfc4d2f2739ecf53850f5. SHA-256 4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582. Independently loaded those Git-object bytes, checked each ID list has no duplicates and cardinality matches its count; every canonical ID is a positive strict integer. Checked all three partitions by set equality and disjointness:
- inherited 152 + canary 8 = finite_union 160
- finite_union 160 + remaining 397 = canonical 557
- unverified_claims 53 + outside_claims 344 = remaining 397.

This is a pinned **set-membership check**, not a new arithmetic replay or proof. W92 join.json itself states conditional scope; rely on previously independently accepted eight directional proofs for the 160/557 finite status, never on W93 synthetic headers. The artifact gives W94 a legitimate expected-ID source; T09 should compare derived exact membership with these pinned lists, rather than checking constants.

## Minimum release conditions

1. Explicit closed per-track schemas, authoritative source paths/digests from a trusted revision, actual independent calculations (not status booleans), full joins including subgroup sets and track-to-manifest identity.
2. Authenticate provenance content and forbid claimed historical reconstruction until original rows are recovered, independently pinned, parsed and joined. Leave intersection UNKNOWN/null.
3. Residual verifiers must derive gcd stripping/valuations, distinct prime factors, true minimal orders, directional stripe conditions, residual bins and exact total from the certificate and live math; enforce strict TSV/mode validation.
4. Canonically bind all proof metadata and file identities, enforce strict pooled=false and authenticated live-vs-fixture origin. No end-to-end W93 mathematical release artifact was supplied.

Separate structural preflight PASS from semantic arithmetic replay PASS and independent release approval. W93's partial repairs deserve credit, but do not change the certified finite cohort or establish global proof.
