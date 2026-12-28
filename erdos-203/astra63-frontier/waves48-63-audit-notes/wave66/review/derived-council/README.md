# Independent council gate and proof scope review (Wave66)
**HOLD.** Issue #3 and #4 must remain open. A proof-gate failure is not a counterexample to a mathematical theorem; synthetic rows in this folder are only used to determine whether the submitted checker actually validates its claimed acceptance contract.

## Reproduced gate regressions
- The Wave66 finite replay accepts two synthetic Stage B rows at L=4, both with zero density and either G=1 (not the full gcd) or G=5 (the full gcd). The actual gcd is 5 and its joint order is 4. A proof that G divides the full gcd does not prove that it is the complete stripped G, nor that its weights are correct.
- Its 14-column D1 checker also accepts a synthetic L=4, G=5 row claiming residual weight 1/5, although the correct joint order weight is 1/4. This pinpoints the need to compute exact joint orders, or a sound upper bound for 1/e, instead of 1/p.
- No-argument finite replay returns process success with 0/0 PASS across 0 tracks.
- The H3 LIVE audit accepts an empty --cache-json, reports unfac=0/tested=0/live=0, and writes an empty audit. No cache pin, row-ID completeness, or status-histogram validation is enforced.
- These deliberately invalid synthetic fixtures say nothing about whether the actual submitted rows correspond to true exclusions. The corrected implementation should reject them without conflating success with sample coverage or full verification.

Run from this directory or any working directory:
```sh
python3 -B -O reproduce_gate_scope.py <Wave66-source-path> <Wave65-pinned-H3-script-path>
```

## Step4 scope
The shipped standalone Step4 code computes `pole_expected = 6*comb(4*k+1,4)`, but never checks the actual specialization against that value. Its `lc_eps` is calculated but never compared to the expected normalized coefficient or emitted by the CLI. The per-stage claimed order-of-vanishing conditions are not checked. Its valid (when replayed) generic rank and obstruction-minor evidence is narrower than a full unreduced-system proof; general induction and finite characteristic specialization remain open.

## Archive hygiene
The 47-member supplied ZIP passes all 46 checksum entries but includes one 26,920-byte compiled Python cache file. Keep it as immutable original archive provenance if needed, but do not execute or import the cached bytecode or track it as source. Explicitly separate the original archive manifest from the repository's text-only subset. 
