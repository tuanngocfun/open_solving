# Scoped eight-certificate replay driver

**Scope only:** W92's already accepted Batch 1A, using 15 content hashes anchored to the inspected review checkout at fe59da3d0836d8d05afc8f00c5b501afa9192b65. It is not an unrestricted proof verifier, not a replacement for the release gate, and never clears Batch 1B. Nothing in the incoming W94 code is executed by this driver.

Run from a checkout containing the pinned review files with Python 3.11+, gmpy2 and g++:

```bash
A="$PWD/erdos-203/astra63-frontier/waves48-63-audit-notes"
python -B "$A/wave94/review/bounded94.py" "$A"
```

The driver authenticates source and input bytes against embedded SHA-256 pins, copies snapshots into a temporary directory, compiles the pinned census source, reconstructs all 557 periods, regenerates the census, computes the folded GCDs and full GMP GCDs independently, regenerates the direction ledger, runs the exact independent peer (which rechecks actual residual factors and orders), and regenerates the join from the pinned prior ledger. It checks output digests, exact counts and the complete expected peer rejection outputs. A PASS concerns only the eight pre-existing finite exclusions; earlier 152 are inherited, not re-proved. This is a bounded replay, not a security sandbox: Python and native GMP/compiler/OS and hash authenticity are trusted.

For just checking an existing flat directory containing census.tsv, fold.tsv, batch.tsv, direction.json and join.json, use `--check-artifacts DIRECTORY`. This prints **PINNED_ARTIFACTS_ONLY_NOT_FRESH**. It does not assert that the files were freshly calculated. The separate `bounded94_test.py WAVES ARTIFACTS` script tests this limited mode without modifying the supplied directory.

Peer attack checks: existing fixture check passes; independent altered join counts, GCD fold bytes, batch bytes, census bytes and direction bound all fail closed with exit 1, 5/5. These are authentication checks, not arithmetic mutation controls. The full native replay separately exercises 18 direct and 11 arithmetic peer mutations; completed with exit 0 using gmpy2 2.3.2 / GMP 6.3.0. Exact replay log: bounded94.log. Eight certificates, 768 known incidences, 6 residual primes and 6 bins, worst bound 209171/234600 at L=10322400, 160/557 unchanged. Mutation authentication log: bounded94_test.log.

No added exclusions, no Batch 1B clearance, no recovery of historical Issue #3 artifacts, no solution of Issue #4 or Erdős #203.
