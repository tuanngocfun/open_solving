# Wave 105 provenance and scope audit (independent Track 9)

**Verdict: PASS for exact incoming artifact identity, internal membership/hash integrity and independently checked Git lineage. HOLD original historical proof recovery and PR #2 release.** This track does not add any mathematical period exclusions.

## Actual verification

- Incoming ZIP 201,161 bytes, SHA-256 `3708627ce28918ff3172e39d58ed39ea4af30f0c2b42c90bbec06ecb1167ef07` matches handoff. All 43 ZIP member names unique; CRC succeeds; expected 42 manifest entries plus manifest itself, exact set equality, 42/42 SHA-256 and length. Manifest exact SHA `1966ab618c81107eb9d00b9531684bef2a789ce88affa77403f983f2fafbe8f7`.
- Stock provenance script independently executed under `python3 -B` and `python3 -BO`; both exit 0, valid=true, 42 matching entries, zero SyntaxWarnings, no stderr. Reproduce via `python3 -BO check_provenance.py <audit workspace>`; results in [check_provenance.json](check_provenance.json).
- Actual local cloned Git history: 9/9 consecutive checkpoint ancestor tests succeeded, BASE through W104. Remote HEAD and default branch returned `b4437020f3761252f5f7538008176fa3496f2009`; both the review branch and PR #2 head ref were `41bc2c7ea236f38e52e2500b0f0f88014c3edd4e` at audit time. Repository connector confirms default branch `erdos-203-binomial-hybrids` and Issues #3/#4 OPEN. Connector retrieving full PR metadata returned a transport failure; draft state should be reconfirmed separately before a governance action.
- Independently compared seven inherited files with immutable W104 Git blobs: W102 certificates, W103 exact-GCD source, W103 fan-engine source, W103 5M TSV, W104 H3 support, W105 heavy weights and W105 cutoff-free witness table all byte-identical. W105 Lean begins with byte-identical 38,309-byte repaired W104 source; actual new appended proof compilation is a separate track. Exact digests in [inherited_files.json](inherited_files.json).

## Scope limitations

The bundled provenance checker confirms hash consistency relative to the supplied manifest, not authenticated membership against an independently identified release. Its lineage routine checks checkpoint syntax/shape and labels edges externally audited; it does not inspect Git. Actual independent ancestry tests above close that narrow issue for this artifact. The manifest metadata fields are not validated, including declared file count, package status and schema version. Local contract boundary examples consisting of an empty or single-member archive with internally consistent manifests passed despite declared 42 members. This property is independent of the valid actual 43-member package above; the package must be separately pinned by original ZIP/manifest digests and expected canonical filename set. The report labels should distinguish integrity from external origin and mathematical completeness.

The tool's historical scope ledger still explicitly states S17/S18/S19 and historical 748 **UNKNOWN_UNSUBTRACTED**; original Batch 1B **NOT_EXECUTED**. No provenance of those original artifacts is supplied simply because later computations agree. No issue closure or merge follows from the provenance pass. Existing GE100 557/557 and separate Beyond-GE100 32/32 remain unchanged.

## Recommendation

Keep the genuine input exactly as submitted, independently pin SHA, member count and filename set in a release record, verify actual Git ancestry where available, and keep historical unknowns visible until authenticated original bytes arrive or a separately labeled replacement theorem is produced. Do not call this a recovered historical archive.

No GitHub writes performed.
