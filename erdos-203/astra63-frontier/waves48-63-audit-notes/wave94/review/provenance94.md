# W94 Issue #3 independent provenance audit — HOLD

Pinned input checkout `fe59da3d0836d8d05afc8f00c5b501afa9192b65`.
Reviewed incoming `w94_issue3_provenance_verifier.py` from W94 archive
SHA-256 `32b1ae909cb27a69729c5b15b8e921898270e248299eddc0fe1b32781ffc6a6c`.
Scope: public records only; no private queue accessed; no new period excluded.

## Positive fixes

The original selftest exits 0 with 6/6 named checks PASS (synthetic pinned registry).
Mixed `--selftest --ledger` exits 2 in a separate CLI invocation. Explicit
unhashable row objects, arbitrary self-authorized digests, switched paths,
duplicate keys, nonfinite JSON and inline original-set arrays have targeted
guards. These are useful improvements over W93. They do not fix the actual
canonical record ontology and row-level join.

## P0: genuine canonical bytes produce semantically false LIVE PASS

The source registry's SHA values are **real but misassigned**. Reconstruct
the authentic public sets directly from the three W67 GE100 shards and the
W89–W92 prior certified/claim records (not an injected registry or the
W92 aggregate join). This reconstruction gives disjoint 85 + 45 + 22 + 8
certified = 160; pending 53 and outside-claim 344 together leave 397 of 557
open. These are inherited finite decisions, not a fresh mathematical proof.

| Production registry label | Declared count | Actual pinned content | Actual rows |
|---|---:|---|---:|
| W90_CERTIFIED_45 | 45 | Certified160 sorted LF decimal IDs | 160 |
| W91_CERTIFIED_22 | 22 | Other344 OPEN sorted LF decimal IDs | 344 |
| W92_BATCH1A_8 | 8 | Real W92 GCD TSV | 8 |
| W89_UNVERIFIED_53 | 53 | Pending53 sorted LF decimal IDs | 53 |
| LEGACY_PROXY_748_READONLY | 748 | Regenerated 22M modern prime census TSV | 49,240 |

The exact digest semantics are independently reproduced and recorded in
`provenance94.json`. The incoming playbook acknowledges the correct
Certified160 / Other344 / census meanings at its anchor list, contradicting
the production registry. In particular, labeling the 344 still OPEN periods
as a 22 certified cohort is an unsafe semantic inversion, even though no
actual new arithmetic promotion has occurred. The 49,240-row modern census
contains (L, p, e) rows, not an original historical 748-member period list.

I staged these exact authenticated bytes at the five expected relative paths,
with the original registry's counts and roles, and ran the production CLI
`--ledger ... --base-dir ...` (no registry override, no hash forgery, no monkeypatch).
Result: exit 0, `LIVE_LEDGER_PINNED_CANONICAL`, **PASS**, five verified records,
no errors. This is a concrete production false acceptance, not merely a
hypothetical schema concern. The validator compares caller-provided count
against the same hardcoded count, then hashes the file. It never parses rows,
checks actual row counts, or joins IDs and record semantics. Its own positive
selftest constructs distinct one-data-row fixtures while accepting all five
arbitrary multirow count claims.

True specific-cohort sorted LF ID list SHA-256 values:
- W90 45: `d82d4a02d4eb962a5dd76f766542d5ef021761a5aee468b42babc0a9f26be928`
- W91 22: `12fd7e00de6c6c0f99d1f03174cd127ce2242f66ddcb4f135f30008761a6d58a`

These are valid ID-list pins, not automatically full arithmetic certificate
pins. Bind to the parent pinned checkout and row sources, not the input
ledger's own summary.

## Additional production probes

- With the same real source files and production CLI, an arbitrary unique
  sample ID list (`not-an-L`, `out-of-universe`, empty string), a claimed
  historical intersection 10,163, and contradictory historical residual pool
  count 0 produce exit 0 PASS. The schema does not require a historical
  intersection field, let alone compute it; those deliberately bogus unknown
  fields do not change its declared governance invariants. This proves
  arbitrary sample membership is accepted and extra misleading fields are
  silently ignored, not that the program computes an incorrect intersection.
- Replacing the `manifests` directory with a symlink to the directory of genuine
  pins also returns PASS. `os.path.islink(abs_target)` checks only the leaf;
  the lexical path check does not reject traversed symlink ancestors.
- `verified_record_count` increments even where a digest mismatch was
  recorded. Overall status remains FAIL in that case, but the counter is
  misleading and should count only fully validated rows.

## Replay

Run in a disposable copy of the pinned public checkout and with W94 source
extracted; use the regenerated canonical census obtained by the documented
W92 replay. The peer replay provided the real digest-verified census TSV;
this probe independently rehashed and counted those bytes before invoking
the incoming CLI.

```bash
python3 -B provenance94.py PATH_TO_waves48-63-audit-notes PATH_TO_W94_SOURCE PATH_TO_REGENERATED_CENSUS
```

The receipt `provenance94.json` contains the full outputs of the three
accepted live probes with real stock registry plus mixed flag rejection.
This test deliberately demonstrates incorrect acceptance and must not be
re-used as release evidence.

## Required correction and closure

Define distinct record schemas and scopes for sorted unique period lists,
actual certificate rows, modern census (L,p,e), and historical archival
originals. Bind each to its own independently derived typed object and SHA.
Parse canonical LF rows; count actual records, reject duplicate/out-of-range
IDs and unknown fields, compare exact cohort memberships, enforce all
parent-path no-symlink and physical containment checks, and derive—not
trust—complements/intersections from authenticated distinct IDs. Reject all
three positive adversarial probes even when reported hashes remain valid.
Keep modern census separate from historical claims and return explicit
`HISTORICAL_INTERSECTION_UNKNOWN`/HOLD until original source records exist.

W94 supplies no original W87/W88 archival bytes, full 65,145 residual
pool, 10,163 archived Stage B full exact GCD/stripping replay, raw CNT_E
and chunk inputs, or missing 678 S18 / 85 S19 historical originals. Earlier
modern census regeneration does not reconstruct these historical
provenance obligations. The historical 748 stays UNSUBTRACTED; no
claim of a complete million-period reconciliation. Issue #3 remains OPEN.
No default merge or issue closure. Evidence is scoped and does not clear
a general Batch 1B gate.
