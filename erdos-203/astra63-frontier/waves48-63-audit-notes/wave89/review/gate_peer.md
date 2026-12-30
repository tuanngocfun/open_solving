# Independent Wave 89 gate review (HOLD)
 
## Verified integrity of inputs
On pinned a188d1a, independently parsed cache JSON rejecting duplicate keys; AST literal preflight map contained 1,034 entries and exactly matched the cache. The 970 W86 pins were unchanged; the 64 additions exactly matched the tracked W86 inventory. SHA-256 checks against **both** pinned Git object bytes and checkout bytes matched all 1,034. This establishes input provenance, not numerical proof.
 
## Actual execution meaning
- T01 emits literal claimed ID and count lists, plus 16 literal witness summaries. It executes no GMP or factor/order checks; its `dual_route_gmp_all_match` merely describes the consistency of literal fractions. Its census lookup misses the pinned W86 cohort ledger, and the fallback emits placeholder IDs. The validator tests complement cardinality and disjointness but fails to bind the union to the canonical census set.
- T02 emits four literal Q60 rows and count claims without replaying the other 41 certificates, exact GMP or primality. It does not even join the four certificate IDs to the exact four expected IDs. T03 emits literal scan counts and closure flags without executing the prime scan.
- The witness-record validator checks shapes, coprimality, rational addition and strict inequality; it does not reconstruct the arithmetic meaning of the prime sets, exact GCD, digest, factors and valuations, prime orders, selected lines, actual local normals, or residual bins. No witness-level evidence is bound by its reported hash.
- T08 accepts a live-directory argument but its self-test uses synthetic baseline documents and tests schema behavior. Treat mock counts as schema validation only.
- T09 reads files T01–07, then checks the two fixed T01 count numbers. It does not independently reconcile actual IDs or validate the mathematical evidence across tracks. Its claimed exact pin dictionary match is defined by successful hashing of the supplied map and count, rather than actual equality to the embedded reference map (the external archive preflight, unlike T09, does enforce equality).
 
## Required release gate changes
Derive canonical 557 population directly from pinned disjoint shard files or cross-check it against the W86 population. Eliminate synthetic remainder; enforce actual set equality, disjointness and complete coverage for every cohort. Require evidence artifacts for each proposed new period, independently re-evaluate exact GCD, factor product, prime/order/valuation, residual bound, selected CRT or packing witnesses, and compare the output bytes with the digest claim. A missing witness is not a proof. Derive T01 and T02 totals and ID sets from these rows and reconcile both against the earlier verified cohort. Require actual scan outputs and direct independent check for T03. T09 should independently bind the reference map, statuses and exact ID and certificate joins. Keep a schema-only PASS separate from mathematical replay PASS.
 
Issue 3 and Issue 4 remain OPEN. No additional periods are certified by the incoming gate alone; any independent new proof should be reported separately from the claimed 213.
