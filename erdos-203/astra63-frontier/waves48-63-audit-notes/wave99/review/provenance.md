# W99 provenance v3 — independent audit

**Verdict: HOLD on complete provenance; scoped metadata consistency only.** No new finite period exclusion or governance change.

## Reproduction
Run `python3 -B provenance_audit.py PATH_TO_UNPACKED_W99`; report stored in `provenance_results.json`. The supplied archive contained 11 top-level source/playbook files. None of the four W92 references (`join.json`, `direction.json`, `fold.tsv`, `batch.tsv`) or a persisted v3 manifest was present.

The verifier regenerates four pinned arithmetic table hashes and checks top-level package-file bytes against its manifest. It compares governance expected values and fixed parent/ZIP digest strings. These are useful consistency checks but do not demonstrate that the referenced artifacts were obtained, inspected, or used.

## Material gaps

| Check | Observed result |
|---|---|
| Manifest built with empty receipt map | Accepted |
| Non-digest receipt value | Accepted |
| Missing receipt map | Accepted |
| Extra nested governance key | Accepted |
| Floating role / largest-prime counts | Accepted |
| W92 join declared VERIFIED without actual file | Accepted |
| Empty package | Accepted |
| Unlisted nested file | Accepted |
| Additional top-level file after manifest | Rejected (positive control) |
| Non-object governance field | Raises AttributeError |

The "additionalProperties: false at every level" contract is not implemented; only the top-level allowed-key set is strict. Directory scanning is top-level only and there is no fixed required source inventory. The role and largest-prime counters and ordered-batch names are constants compared by value, not checked against role identities or rows. The advertised four historic fixture hashes are only compared as declared strings, not compared to read raw bytes.

Importantly, the redteam's `good_manifest` labels the L=36 binder receipt as `minimal_cores_L6_48`, the L=12 binder receipt as `qr_circulant_theorem_audit`, and the G=1 binder receipt as `cegar_receipts`. These are not the stated artifacts. The verifier never reads or verifies these labels' contents. The 36/36 stock checks do not establish a general semantic provenance gate.

## Acceptance criteria

- Require the authenticated raw cohort artifacts and genuine receipts (schema, role, ordered IDs, actual bytes, independently fixed expected digests).
- Compare strict recursively typed schema and exact required relative-path inventory; make missing or malformed data return a clear rejection.
- Verify each receipt's claimed kind and independently recompute its actual mathematical payload. Do not treat matching digest strings as a mathematical proof.
- Recover original historical W64/S17/S18/S19 evidence before subtracting the legacy 748. Keep Batch 1B locked while its entry criteria remain unmet.

Current frontier stays 160/557; 397 unresolved; Issue #3 and #4 OPEN and PR #2 HOLD.

### Supplement: independent parent-checkout verification
The parent checkout later became available at exact `38021833ceb0e06531bf9191089b47d2d1738814`. Reading W92 raw files there independently reproduced **4/4 pinned SHA-256 digests**, and checking the JSON partition reproduced duplicate-free 557=160+397; 160=152+8; 397=53+344. Ordered canary rows match batch 1A, all 61 batch identifiers are unique and cover canary plus unverified claims, and the archived largest-prime list contains 61 entries. See `provenance_parent_bytes.py` and `provenance_parent_bytes.json`. This confirms the archived byte references and set partition, not the W99 verifier's use of those raw files, the original historical 748 claims, or a fresh mathematical directional proof replay.
