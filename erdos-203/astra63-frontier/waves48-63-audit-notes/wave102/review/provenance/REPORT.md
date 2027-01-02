# Wave 102 archive/provenance audit

**Scoped archive integrity PASS; generalized provenance/completeness gate HOLD.**

## Independent evidence

- Exact input ZIP SHA-256 `fb1a03976fdbd570292b59fbb959dbf3f0e525d102fdbbc98c3414bf6b9cb0fd`, 86,489 bytes, 15 unique files, CRC PASS; every extracted byte agrees with ZIP.
- Inventory excluding `MANIFEST_SHA256.json` exactly equals all 14 manifest names and their SHA-256 digests; no unexpected or missing files.
- Local review checkout HEAD is exactly `c66d7a22aaa848c04c52fe5e94de87047c4474e9`, which matches W102 parent anchor. Its W101 VERDICT records the W100 parent and W101 input ZIP hash. Eight numerical reference fields independently match committed W101 council artifacts: 8,429 Lucas nodes, 8,426 submitted primes, 34,258 incidences, 1,283,894 trial divisions, 16,695 center assignments, 397 exact GCD matches, margins 1 to 81. These are genuine inherited results, not new W102 operations.
- `replay.py` emits identical `replay_B.json` and `replay_BO.json` under normal and optimized Python.

## Provenance v6 limits

The v6 CLI does remove the previous fixed base-directory dependency; defaults anchor to the script directory. However:
- Its default artifact set consists of **only two** scripts, not the 14-member archive or all historical evidence; the separate master checks hashes of the package list but is a different operation.
- Its seven-checkpoint chain uses a BASE prefix and bare W96–W99 labels instead of full authenticated commit object IDs. Only W100/W101 literal refs are compared by the validator. The audit compares W101 against actual parent HEAD; no claim of complete ancestor verification follows from a shallow checkout.
- `validate_manifest` validates selected fields, path syntax, integer types and inherited/new count arithmetic; it does not verify actual file presence/digests, compare every historical numerical pin to a committed reference, or validate the Direction-3 lock block and the declared checkpoint count as complete semantic contracts. A manifest generated for a fresh empty directory reports both tracked files absent yet returns `valid=true`, `governance_locks_verified=true`. This is adequate as a descriptive inventory of absence, not a successful required-evidence completeness test.
- The input master does not call a real Lean compiler, and both H3 scripts have fixed output directories under /tmp (separate clean-room master runs observed the dependency). Portable provenance CLI does not make the entire package portable.
- The historical 748 and original Batch 1B execution remain unchanged/unverified. A new mathematical certificate cannot retroactively recover historical evidence.

## Red-team scope

The stock red-team suite passes 8/8 with 8 distinct codes under B/BO; its own functions are **toy fixture** arithmetic/algebra tests. The unchanged baseline has 21 fictitious rows and 42 declared factor occurrences, of which just 1 satisfies both modular identities defining actual G(L) membership. Member test is direct exact pow for bases 2 and 3. This confirms toy baseline is not a real finite certificate, not a defect merely in the fixture's existence. The suite does not call the production GMP/Python gate, generate exact production fibres, or execute the original all-48-row H3 proof. Treat it as an isolated regression suite; production master separately tests four stock gate rejection paths. No comprehensive gate assurance follows from 8/8 toy mutations.

## Recommended closure criteria

Keep immutable input archive and W101 register. Require a versioned manifest with required artifact inventory and digests checked against actual bytes, full lineage commit/hash pins and explicit absent historical evidence; bind each new claim to independently replayed finite arithmetic, fan certificate, theorem scope, and verifier build. Integrate portable output paths and authentic stock/independent production checks into a fresh-environment one-command replay. Use the review branch only pending resolution of general gate, Lean and original historical/H3 blockers.

Erdős #203 OPEN; PR #2 draft/HOLD; Issues #3/#4 OPEN; canonical GE100 unchanged 557/557, original Batch 1B protocol NOT_EXECUTED.
