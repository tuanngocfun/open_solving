# Independent Wave 68 primality review

**PASS for all 155 distinct primes appearing in the root-bearing historical H3 cache. HOLD on exhaustiveness and Issue #4.**

The original Wave 68 executable could not complete here because `gp` was absent. The archived APR-CL log is not being represented as our own replay. Instead, the portable checker binds all seven input artifacts by independently observed SHA256, validates 48 rows, 511 distinct (row,q,m) pairs, 218 historical LIVE entries, and 269 distinct (row,q) incidences, then replays the submitted seven-base deterministic Miller–Rabin and Wave65's independent MR implementation on all 137 integers below 2^64. The 18 larger targets are **exactly** the disjoint union of the 17 Wave65 Pocklington targets (97 recursive proof nodes) and the Wave66 173-digit target certified by Wave67's corrected ECPP checker (23 links, terminal 2270707041304381, minimum Hasse-gap 2268992688399492). All 155 verified, no GP required. The evidence is the existing exact certificates, not an attempted replacement with probable-prime testing.

The submitted primality checker does not itself enforce its stated pinned 155/511/48 input contract; it reads arbitrary cache JSON and counts whatever is present, checking only the ECPP artifact hash. Four controls (deleted entire row, empty live projection, duplicate pair, deleted q) are accepted by the original when its GP subprocess is replaced solely for this test by the already-proved large-prime set. All four then fail both digest and structural checks in our wrapper. No APR-CL result is inferred from this stub. Seven composite MR controls rejected.

### Scope

The old Wave65 factor-support summary claims 523 candidate (row,q) incidences, but the historical cache has 269 incidences (511 root-bearing (row,q,m) pairs): the producer records a tested pair only when roots_mod_p finds a root. Therefore 254 candidate incidences are not represented in the cache. Three maximum candidate primes are absent from their own row's root-bearing cache: row 43 (147939959), row 44 (1751621012430827), row 46 (584349321811). The 155 primes are certified; this is not an exhaustive prime-factor support ledger, proof of rootless-prime treatment, or global lifting obstruction. Independent primality certification of all factor support should use a complete per-row ledger, exact factorizations with multiplicity and pinned dependency hashes.

### Replay

Run `python3 -B -O verify_pinned_cache_primality.py CACHE W68_MR_SCRIPT W65_POCK_SCRIPT W65_CERTS_JSON W67_ECPP_SCRIPT W66_ECPP_JSON W65_SUMMARY_TSV`, substituting the pinned historical upstream paths from the review tree. The script checks all seven hashes itself before importing or parsing. Then run `python3 -B -O test_primality_gate.py CACHE W68_MR_SCRIPT W66_ECPP_JSON`. Both observed logs are included. Generated test fixtures use a temporary directory; no changes to the original submission or source artifacts.
