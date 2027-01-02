# W95 live certificate audit (existing Batch 1A only)

**Scoped arithmetic PASS; production gate HOLD.** Checkout 28f52820da9a2bf056763332c3241da3091f85c5. No source changes, new periods, or Batch 1B execution.

## Native re-execution

The W94 pinned native driver freshly regenerated the census, two separate GMP GCD results (folded and full), direction ledger, independent exact peer and cohort join. Installed gmpy2 2.3.2 / GMP 6.3.0; exit 0; see `live95_native.log`.

- 557 canonical periods; regenerated 22M census SHA-256 fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d.
- Folded/full 8/8, 18 direct and 11 peer mutations rejected.
- 768 known incidences; six actual residual prime factors in six bins; worst strict bound 209171/234600 at L=10322400; margin 25429/234600.
- Existing 160/557 certified finite exclusions (152 inherited, eight reverified); 397 remaining (53 unverified earlier claims, 344 other).
- The independently regenerated fold/batch, direction, join all match the pinned public artifacts byte-for-byte:
  - fold.tsv and batch.tsv: 631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9
  - direction.json: 7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96
  - join.json: 4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582

The incoming W95 master actually passed its `--verify-live-bundle` entry point against these pinned public fixtures, under -BO, with all four checks true: residual peer, gate peer, eleven mutations killed, corrupt join rejection. Receipt: `live95_master.json`. This is not evidence that its standalone gate itself performs whole GCD regeneration or canonical source authentication.

## Two additional independent production false ACCEPTs

Runnable `live95_attack.py`, receipt `live95_attack.json` (no source edits; copies in temporary directories).

1. **P0 exact GCD substitution.** L=10701600 true pinned GCD has 1193 bits. Set GCD to 1 in direction, fold, batch; set known, selected and bins empty; residual=1; global/directional known mass, tail and bound=0; margin=1; refresh fold hash in direction. Both the untouched real `--verify-dir` and gate `--real-dir` return exit 0 PASS, 8 verified periods and just 5 bins. This differs from the incoming `truncated_gcd` test, which only deletes the last row of fold/batch and therefore tests a missing-row mismatch. The incoming verifier validates exact factorization of the supplied GCD but never independently proves it equals the full mathematical GCD; equal rehashable TSVs are not independent proofs. The residual-order peer checks only supplied residuals. Require actual independent full/folded native GCD recomputation for new certificates (or pinned immutable previously independently proven baseline bytes for the eight). Also bind known factor cutoffs and directional proof premises before promotion.

2. **P0 canonical membership substitution.** Replace inherited period 10022400 by 999999999 in inherited, finite_union and canonical arrays of join, leaving counts, all other arrays and real certificate arithmetic unchanged. Both untouched real and gate entry points return exit 0 PASS, 8 certificates and 6 bins. The conservation identities do not authenticate the canonical ID universe or inherited certified IDs independently. Require exact canonical/inherited membership bound to the typed authenticated source census and separately verified certificate ledger, not a self-consistent join supplied by the candidate bundle.

These attacks do not invalidate the eight genuine certificates (the separate pinned W94 native replay still succeeds) and do not show a global counterexample; they defeat the standalone W95 gate's sufficiency for releasing new proofs.

## Replay

Set A to the repository path ending in erdos-203/astra63-frontier/waves48-63-audit-notes and S to the extracted authentic W95 source (ZIP SHA-256 2afc5b0907eac341785d216f6cd3f035856e5b980bd529e26c94010d391b5efd). From an environment with native gmpy2 and g++:

```sh
python -B "$A/wave94/review/bounded94.py" "$A"
python -BO -W error::SyntaxWarning "$S/test_w95_real_cert_regression.py" --verify-live-bundle "$A/wave92/review"
python -BO live95_attack.py "$S" "$A/wave92/review"
```

First two should pass with genuine fixtures. Third demonstrates false acceptance in incoming source; its zero exit is diagnostic only. Keep PR draft/HOLD, #3/#4 open, historical overlap unknown/748 unsubtracted. No Batch 1B clearance.
