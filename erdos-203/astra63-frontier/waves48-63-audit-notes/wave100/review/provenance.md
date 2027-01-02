# Wave 100 provenance and canonical-cohort review

**Verdict:** scoped archive identity PASS; provenance v4 remains an inventory/metadata checker, not a semantic certification gate. Issue #3 stays OPEN. PR #2 stays HOLD regardless of separately ratifiable fixed-period mathematics.

## Independently recovered evidence

- Actual parent review checkout HEAD: `98634971af2f17aea98ada06fa72a9f8959e0e5e`. Four GitHub read-only comparisons independently confirmed each named checkpoint as an ancestor of the next (ahead 463/9/9/7 commits, behind zero, merge base equal to each earlier checkpoint). These are checkpoint-ancestry links, not immediate Git parent links. The four W96–W99 input-ZIP SHA strings in v4 agree with the archived VERDICT.md statements; old ZIP bytes were not downloaded or freshly verified here.
- W92 `join.json`, `direction.json`, `fold.tsv`, `batch.tsv` read from actual parent repository all match 4/4 pinned SHA-256 values (three distinct raw digests, fold and batch identical). None of those reference artifacts is physically present in the 13-file W100 package.
- Seven typed duplicate-free period arrays yield exact disjoint ledger partitions: `557=160+397`, `160=152+8` and `397=53+344`. Direction ledger has eight rows. The canonical period range is **10,002,960 through 10,999,800**, so **neither 55,440 nor 65,520 is in the canonical 557**. The new strict exclusions, once independently established, must be recorded separately and cannot raise the GE100 count to 162/557.
- Historical W87/W88 artifact, authentic historical IDs and raw CNT_E/S17/S18/S19 completion artifacts remain missing. The original 748 historical total cannot be subtracted or reconciled. Prior verified modern W92 evidence does not prove the entire historical cohort.

## Contract and test scope

The standalone `w100_provenance_manifest_v4.py` genuinely tightens exact field sets and types of the lineage/governance block, checks four arithmetic table hashes from the producer and pins the expected checkpoint metadata. However, it does not authenticate the actual referenced repository bytes or recompute any of the four receipt digest values: they only must be 64 lowercase hex characters. Independent ordinary inventory checks demonstrate acceptance of an all-zero placeholder receipt map, an empty package inventory, unlisted nested files, and a reference marked VERIFIED without its bytes. A digest over self-generated metadata is not proof that the labeled mathematical artifact exists or is correct. The CLI itself intentionally supplies dummy zero receipt hashes. The master builds a manifest over actual suite summaries, but the verifier is not bound to those summaries independently.

Most importantly, the redteam script defines a **separate incompatible implementation with exactly the same schema-version name**. The standalone has `lineage_chain`, `parent_audit_commit`, and `issue_3_historical_provenance`; the redteam version has `provenance_chain`, `issue3_provenance`, `reference_fixtures` and `bindings`. Each rejects the other's clean baseline manifest as UNKNOWN_EXTRA_KEY. Its internal receipt assignments also do not map all roles to corresponding actual proof artifacts (e.g. the QR label is a binder receipt; CEGAR label is a G=1 binder receipt). Therefore the 42-mutation tally is not evidence of 42 tests against the actual standalone v4, nor of an integrated proof gate. Avoid interpreting that tally as closure of Issue #3.

## Required next closure evidence

1. One schema/one shared verifier, with all mutation/regression tests calling the production verification entrypoint. Bind exact receipt preimages, typed mathematical semantics and their actual role labels, not just valid-looking hashes.
2. Authenticate actual pinned bytes from a trusted archive/commit and fail closed if referenced files are absent. Require complete expected recursive inventory where claimed; verify actual lineage rather than only declared links.
3. Recover authenticated historical W87/W88, raw CNT_E and original S17/S18/S19 evidence before changing the historical 748 status. No Batch 1B before its gate; no new GE100 exclusion without canonical membership and exact verification.
4. Separate historical/global governance from the independently ratified fixed-period 55,440/65,520 results; no assumption that the latter resolve general Erdős #203.

Reproduction: `python3 -B provenance_audit.py <parent_repo> <incoming>` and `python3 -BO provenance_audit.py <parent_repo> <incoming>` produce identical JSON. `provenance_lineage.json` records independently checked GitHub ancestry comparisons. All tests here used copies or temporary inventories; input package unchanged.
