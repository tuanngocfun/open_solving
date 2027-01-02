# T07 independent public provenance audit — PASS, scoped

Fresh source invocation under `python -B -O` at pinned HEAD `035e23d5e6073bad03737d4460c7500e370c69a0`: **21/21 checks PASS**. See `t07_live.json`.

The independent verifier `independent_provenance.py` uses SymPy primality/order computation (different from source trial division + modular minimality checks), exact fractions and modular valuation checks on every certificate occurrence, and a freshly compiled public known-order census. It reconciles all six public lists; 15 pairwise disjoint intersections and 1,126 distinct IDs. S19 gap = 191 public W64 IDs minus 106 public W62 IDs = 85.

- S19: 6,045 known + 36 residual = 6,081 occurrences, 2,633 distinct primes, 2,353 distinct order values, exponent sum 6,328, max valuation 6, worst mass 194447/194796 at L=10713780. All 85 products verified against the pinned W79 certificate and W80 GMP exact-match log, plus independent modular maximal valuation checks. Equal bit length and established integer divisibility imply equality (a strict multiple has at least twice the size). This is numerical replacement closure, not recovery of the historical original artifacts. No fresh full GMP rerun of all 85 in this track.
- GE100: 557 targets, 49,240 (L,p) incidences; 10,157 distinct (p,e) pairs but 9,169 distinct order values e. All 557 unchanged additive masses >= 1. This does not invalidate overlap-adjusted exclusions computed separately in T01. Full fresh census digest matches prior pinned output.
- Independent public ID join: 3 W82 pilots and 10 W83 batch targets are each in the stated public GE100 shard, all 13 distinct, leaving 544 outside the combined pilot. The T07 source itself only checks the W82 3 and 554 count; the W83 batch10 validity belongs to T01. No inverse inference from this membership check to a new bound. Historical 85 missing S19 originals and 678 missing S18 delta records remain distinct from public numerical results; do not subtract 13 from historic unresolved counts without an explicit ID join to the historic ledger.

## Replay
From this directory:
```sh
python -B -O SOURCE/w83_t07_provenance_and_issue3_audit.py --repo CHECKOUT --out t07_live.json
python -B -O independent_provenance.py --repo CHECKOUT --ledger SOURCE/WAVES_48_TO_83_DELTA_LEDGER.json --out independent_provenance.json
```

The script uses only explicit public file paths and no private queue. Source scans tracked **filenames** (3,647 paths, zero matching private-queue pattern); it is not a proof of absence of private content in arbitrary files. Source's default branch check is pinned-doc-only fallback because the single-branch checkout lacks the default ref, not a live remote assertion. Parent separately verifies GitHub state.

## Issue #3 remains OPEN
The original obligations include complete duplicate-resistant census, raw chunk inputs and historical shard provenance and exact replay (including original 45,000/65,145 and 10,163 Stage B rows). None are discharged by these scoped public replacement certificates. Retain HOLD; scale T01 only with per-ID evidence.
