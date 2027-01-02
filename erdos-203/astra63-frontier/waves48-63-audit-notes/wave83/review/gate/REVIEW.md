# W83 T08/T09 independent report-interface and integrity review

**Pinned input:** 035e23d5e6073bad03737d4460c7500e370c69a0. Scope is local mathematical report consistency, not external security testing or release authorization.

## Live executed checks

- `python -B -O SOURCE/w83_t08_gate_selftest.py --repo CHECKOUT --out t08_live.json`: exit 0, 9/9 checks, 152/152 negative mocks, 9/9 positive controls, 165 ms. The five earlier W81 gaps are now rejected by these fixtures.
- `python -B -O SOURCE/w83_t09_certs_and_w82_manifest.py --repo CHECKOUT --out t09_live.json`: exit 0, 6/6 checks, 588 ms. Verified 45 residual rows, 90 prime roots (79 deterministic MR64, 11 large Pocklington), 100 recursive nodes, 24/24 schema controls. W82 source 14/14 and review 71/71 hashes, no extra/missing payload, hygiene check zero.
- Independent script `python -B -O independent_pins.py --repo CHECKOUT --source SOURCE --out independent_pins.json`: 664 unique pin keys, 664 worktree and Git object bytes exact. Pin input is read via AST literals, not via importing the preflight. Counts include 87 W82 files and 577 earlier files.

## Interface hardening and limitations

The gate is stricter than W82. It now requires 3 pilot and 10 batch records, strict below-one bound flags, distinct batch period IDs separated from the pilot IDs, the 13/544 partition, q17 pair counts distinguished from q>=19, exact unimodular summary values, separated T04 aggregate partitions, T05 orbit ties, T07 distinct-order and prime/order-pair counts, nested empty error list and outer total-check-count reconciliation.

However, this is not complete independent validation of every detailed mathematical report. Source inspection shows the following remaining boundaries, even though the actual source tracks perform stronger checks:

- T01 contract (lines 170–225) parses each full bound and requires it to be less than one; it does not recompute the reported charge identity additive mass minus disjoint matching plus residual tail, verify matching disjointness or support in the same prime census row, reconcile residual factors with the full GCD, recompute the GCD hash, or require the batch IDs to be the reported ranked public candidates. The digest field is only length-checked. This is an interface limitation, not an observed false GCD or wrong proof.
- T02 contract binds summary integers but not the full 833 omission evidence, row identities or the determinant certificate's actual matrix. Distinguish exact proof/independent replay from report assertions.
- T03 contract (lines 257–269) requires six nonempty CRT rows and a nonempty prime bridge dictionary; it does not itself reconcile CRT counts, slopes, primes, offsets or the finite keys. Actual source mathematical computation must be verified separately.
- T04 contract (lines 271–323) checks ledger sizes and aggregate counts but not individual record keys, uniqueness, witness coverage, or the zero-v2 subbranch evidence. Actual source computes those stronger invariants.
- T05 contract (lines 325–350) checks that the width-64 and width-128 dictionaries contain at least three entries each, not the exact numerical K_min values or the multi-atom deficit. The actual T05 source computes and checks these values; its proof is separate from wrapper schema.
- T07 contract binds the 554 figure outside W82 pilot, not the 544 figure outside W83's newly tested ten. T01 separately binds 544; cross-track linkage is not independently checked by the wrapper.
- Outer dispatch (lines 492–540) reconciles the count to the supplied checks, not the names and complete expected set per track. The gate label includes RELEASE but governance is HOLD in the source, so reader-facing wording should be **live execution PASS / governance HOLD**.

No fabricated report or external endpoint tests were used. These observations identify validation coverage boundaries rather than proving actual arithmetic errors. The submitted source remains unchanged.

## Mathematical wording

The synthesis §1 says GCD of differences `3^e−2^e` and `3^{e'}−2^{e'}` when describing the prior pilot. T01 computes `gcd(2^L−1,3^L−1)` instead, which is the correct quantity for the pure-period support. Treat this as a prose correction, not a changed computation.

## Recommendation

Retain HOLD. Neither successful report-schema self-tests nor matching checksums imply proof/provenance completion. Close no outstanding issue solely on this gate. The verified 664-pin chain and T08/T09 results are scoped PASS. Further detailed report reconciliation should be driven by independently computed mathematical certificates.
