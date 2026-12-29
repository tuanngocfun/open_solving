# Wave 84 T07–T09 scoped audit

Pinned checkout: `9bc26314f58b79f950fc30ef8277b8be8708ad64`. Actual fresh optimized-mode runs:

| Track | Checks | Evidence |
|---|---:|---|
| T07 | 7/7 | 90 certified prime roots, 100 recursive proof nodes, 24/24 certificate-schema negatives |
| T08 | 8/8 | 162/162 negative report mocks, 9 positive track controls, outer positive accepted |
| T09 | 7/7 | 557 direct public IDs, disjoint 13+10 union, 534 outside pilot, 102 Wave 83 files |

Independent verification: parsed literal pin dictionary from source without importing it, checked all 766 distinct paths against SHA-256 of exact pinned Git blob bytes AND worktree bytes via `git cat-file --batch`; reconstructed three public GE100 shards separately (183+182+192 distinct IDs), independently joined both batches, and checked Wave 82/83 source/review manifests (14/71 and 14/86 respectively). The same verifier checks the residual factorization products, recursively checks complete n−1 Lucas/Pocklington conditions, and uses independent SymPy primality for the <2^64 nodes (45 residuals, 79 small, 11 large, 100 recursive nodes).

## Scope and remaining interface gaps

W84 improves W83's contract: new audit-not-release label; ordered W84 batch IDs bound; exact K1000 direction sums; q17 membership counts; three count-level cross-track equalities; no known false actual mathematical outputs established by this review. These are useful controls, not full arithmetic proof. The wrapper checks reports rather than reconstructing most underlying certificates.

- T09's “expected_pins_766” is comparison of a passed integer argument, not a hash audit; its Wave 83 manifest checks are file count + hash reporting, not manifest validation. T07 checks W83 manifest existence and replays W83 T09's **Wave 82** manifest and strict cert checks, allowing only the expected HEAD mismatch. Actual W83 manifests are verified in T06/external preflight. Run the full outer preflight, not T09 alone, for full pin verification.
- Cross-track “ID join” wrapper `validate_cross_track_consistency` compares 557/23/534 counts only, not actual IDs. T01 constrains new batch tuple but prior 13 are checked for uniqueness and disjointness from new IDs, not membership in exact prior set. T09 reads direct public IDs via first `rglob` match and set-deduplicates (does not verify raw shard cardinality/bijection). Independent join here explicitly checks canonical public lists and exact disjoint identities; all current recorded census counts agree. T09’s “remaining open” means outside pilot, not all historical unresolved claims.
- T01 semantic report contract parses strict fractions and batch statuses/counts, not full prime factor/product equality, prime support, overlap matching weights/disjointness, recomputed GCD digest or exact bound arithmetic. The actual T01 computation and separate mathematical peer evidence carry these obligations. The max-weight promotion list is only checked for length, not exact two IDs/margins or optimization certificate.
- T02 binds totals and direction sum, not each exact capacity offset or individual per-direction minimum. T03 only binds per-pair prime counts, not actual slope distributions, diagonal/off-diagonal classification or exact charges. T04 binds membership counts (source rechecks actual terms), not proof rows. T05 binds partitions/counters, not witness identities. These remain report-level limits, not proof of faulty actual outputs.
- T07 governance fields are independently reproducible declarations and pinned-doc checks, not live remote issue/branch status; live GitHub confirmation is separate. The private queue field is a declaration/filename-scope audit, not a content leak certification.
- Outer audit label and exact count reconciliation are improvements, but gate PASS remains execution PASS. No implication of release, default merge, or Issue #3/#4 closure.

## Replay

Run from Wave 84 source, with `CHECKOUT` the pinned repository:

```sh
python3 -B -O w84_t07_certs_schema_and_governance.py --repo CHECKOUT --out t07_live.json
python3 -B -O w84_t08_gate_selftest.py --repo CHECKOUT --out t08_live.json
python3 -B -O w84_t09_cross_track_reconciler.py --repo CHECKOUT --out t09_live.json
python3 -B -O independent_pins.py CHECKOUT SOURCE > independent_pins.json
```

**HOLD / scoped PASS**. The historical complete-census/provenance and global mathematical obligations remain unresolved.
