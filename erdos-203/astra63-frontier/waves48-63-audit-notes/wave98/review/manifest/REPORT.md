# Wave 98 evidence-manifest / provenance audit

**Scoped PASS for archived W92 byte hashes; HOLD for a general fresh finite-certificate gate.** Source and artifact inventory review against repository head `ea435c8bc3c35a492f63a6b3de8ae385d71ad8a0`, original Wave 98 ZIP SHA-256 supplied as `fe86c028f3ea1fc233dd0b5cafe459312f2852b2c37e62dca01b82e1b012ccff`.

## Actual artifacts independently read

`recheck.py` extracts constants via AST, inventories the unchanged input files, reads the actual repository W92 files, computes SHA-256, checks references inside the manifest function, and writes `results.json`. All four existing W92 files match the reported pins:

| Artifact | Bytes | SHA-256 check |
|---|---:|---|
| join.json | 28,859 | PASS |
| direction.json | 15,984 | PASS |
| fold.tsv | 2,459 | PASS |
| batch.tsv | 2,459 | PASS |

These are archive byte hashes, not fresh proof replay; fold and batch have identical bytes and digest. The supplied W98 ZIP contains 11 files (10 source/harness files and one playbook) and no W92 fixture files, raw cohort, census, historical shard or independently produced raw evidence receipt.

## Source contract and scope

- `w98_redteam_and_manifest.py:36–41` stores four W92 pin constants. `verify_manifest_v2` (48–68) does not reference them, load fixture files, authenticate the previous W92 fixture, or reconstruct the canonical cohort. The pins are emitted as constants at line 259 only. This does not supersede W97's live raw-byte fixture authentication.
- The envelope checks schema and governance declarations. It conditionally verifies a proof bundle for the fresh-complete-pool kind and an optional forest certificate. The stated governance is a declaration, not live GitHub evidence or a fresh mathematical provenance receipt. Other kinds have no corresponding mathematical evidence reconstruction in this function. An explicit permitted bundle-kind enumeration, a required per-kind evidence contract, and typed validation are needed before this can be a general proof gate.
- The proof binder itself independently regenerates the exact complete arithmetic pool and clauses, a genuine mathematical improvement. The manifest does not tie proof result and mathematical scope to a specific cohort period, require UNSAT for a finite exclusion claim, or compare period/point membership between the optional forest and proof objects. It calls the binder without its optional C++ checker argument. A valid SAT witness of a restricted point set and a valid UNSAT proof of a different point set are different mathematical results, neither should be promoted via an envelope's generic status alone.
- The packaged manifest positive control uses a known L36 UNSAT bundle, a L36 forest certificate, and declared locks. This does not prove Batch 1B or resolve the original historical obligations. The selftest's mutation count demonstrates specified regression checks, not the completeness of the general gate. No additional malformed-input probes were undertaken in this review.

## Historical state

W97 independently reported 15 typed role pins, reconstruction of 49,240 modern census rows, and 61 ordered LPFs; W98's manifest function does not repeat those replays. W97's scope remains: 557 canonical = 160 verified + 397 unresolved (53 previously claimed but not verified here + 344 outside those claims). W87/W88 original 748, original raw census/period intersections, missing raw CNT_E and S17/S18/S19 shards remain unknown and unsubtracted. Do not use modern proxy data as the original historical dataset. Original H3 all-48 / all-k and actual-prime transfer remain separate obligations. PR #2 remains draft/HOLD, issues #3/#4 OPEN; no Batch 1B and no new exclusion.

## Suggested next gate (mathematical verification contract)

Preserve the archived W92 raw pin checker as a separately scoped entry point. For new certificates, version the typed inputs and exact ordered cohort membership, compare recomputed canonical arithmetic/CNF/proof summaries, explicitly distinguish SAT-restricted and UNSAT-exclusion receipts, and require independent proof replay plus the separately required residual/provenance checks for new frontier claims. Optional forest objects should be labeled separately or match the primary certificate's period and support. Only a complete evidence-backed verified result updates the ledger. Historical unavailable entries must remain explicitly unknown/unsubtracted.

## Reproduction

```sh
python3 -B recheck.py /path/to/w98/input /path/to/w97/repo > results.json
```

No source modifications; no repository or external writes.
