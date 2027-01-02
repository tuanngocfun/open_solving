# Independent W94 live-bundle and W92 native replay

**Result: scoped PASS for the same eight finite Batch 1A certificates; HOLD for general release or Batch 1B entry.**

Checkout pinned `fe59da3d0836d8d05afc8f00c5b501afa9192b65`. On Linux with Python and native gmpy2 2.3.2 / GMP 6.3.0, the complete public W92 REPLAY.md sequence ran from a separate scratch copy with exit 0, using checked-in sources only. The 22M cutoff census was compiled and regenerated (49,240 rows), folded modular-GCD and direct full-power GCD calculations each independently matched all eight stored rows. All 18 direct and 11 independent peer mutation controls rejected. Fresh direction.json and join.json exactly matched checked-in bytes. Results:

| L | Known | Residual bins | Strict bound |
|---:|---:|---:|---:|
| 10701600 | 98 | 1 | 18515849/21403200 |
| 10920000 | 99 | 0 | 1352407/1560000 |
| 10299960 | 103 | 1 | 111591/127160 |
| 10225800 | 106 | 2 | 388487/444600 |
| 10322400 | 90 | 0 | 209171/234600 |
| 10474200 | 78 | 0 | 1162529/1309275 |
| 10867500 | 94 | 1 | 9394687/10867500 |
| 10909800 | 100 | 1 | 9643169/10909800 |

768 known incidences; 6 exact residual primes across 6 bins in peer replay; worst margin 25429/234600. Recomputed SHA-256:
- census.tsv: fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d
- fold.tsv and batch.tsv: 631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9
- direction.json: 7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96
- join.json: 4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582

W94's documented `python -B -W error::SyntaxWarning test_w94_real_cert_regression.py --verify-live-bundle <fixtures>` command passed both on untouched pinned fixtures and on fresh W92 artifacts, with byte-identical result JSONs, 8/8 listed updated-hash arithmetic mutations rejected, and correct exact totals. The W94 CLI checks recorded GCDs, not new exponentiation; the fresh independent native replay supplies that missing link for these eight only. W92 h3.py passed five finite affine cases each as applicable; neg1.py replayed 533 W rows, 11 strict neg1 and 0 Kummer, q53 Kummer-only control. Neither is an unrestricted H3 proof.

## Additional adversarial tests (executed, not hypothetical)

1. Copy untouched genuine four fixtures and replace only join.json with `{"status":"FAIL","public_total":0,"certified":557}`. W94 master --verify-live-bundle returns code 0, PASS, both checks true. It merely checks that join.json is a non-symlink file; neither child reads its contents or authenticates cohort join. A genuine direction pin does not bind this field. Treat the gate's output as a narrow arithmetic replay, not a provenance or cohort release ticket.
2. Replace row L=10920000 by a fake but internally consistent GCD=7, known=[[7,6,1]], residual 1, no bins, global mass 1/6, directional/tail/bound 0, margin 1. Rewrite fold.tsv and batch.tsv with GCD 7 for that row and refresh the direction's gcd_sha256. All other rows remain genuine. W94 direct `w94_real_cert_verifier.py --verify-batch1a <fixtures>` returns code 0 PASS (including the misleading pinned_commit_sha constant, 670 rather than 768 known incidences, all 8 mutation tests rejected). The master *does* reject the forged direction through the second selftest path's pinned direction SHA. Thus distinguish direct CLI from master.
3. Source inspection: W94 primary CLI does not require expected direction SHA or GCD SHA, treats missing batch.tsv as optional, accepts duplicate GCD TSV IDs via last-value wins, and never consumes the actual census or proves each residual bin's exact order assignment. AP capacity and product identity alone do not prove bin membership. On this pinned real fixture, the independent W92 peer supplied the missing verification, including exact residual prime/order checks. No general clearance follows.

Reproducer (public source fixture only): `python -BO repro_live_mutations.py <incoming-wave94-source> <pinned-W92-review-directory>`. It intentionally expects vulnerable behavior (not a proof gate). See audit receipts in companion release.

**Cohort accounting:** independently regenerated W92 join yields canonical 557, inherited 152, canary 8, finite union 160, remaining 397 = 53 unverified claims + 344 outside claims. These eight were already accepted in W92; no new period. No Batch 1B computation performed. Historical provenance issue and global theorem remain open. Recommend pin authentic files at every CLI, require genuine native recomputation (including bin membership), strict join and canonical census checks before any Batch 1B.
