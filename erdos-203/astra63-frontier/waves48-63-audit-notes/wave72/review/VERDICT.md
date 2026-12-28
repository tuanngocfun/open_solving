# Wave 72 independent audit — HOLD, new scoped results

Reviewed original ZIP SHA-256 `65dfb747d7df035e3192f46c5aee63934a20799a5ae467aa4d0958e1d42a86f1` against PR #2 head `346920af68101f709d384a24066d3c3ba33f2cb9`. All 11 files preserved byte-for-byte (10 manifest entries). The original release command passes its seven checks; they are not seven mathematical replays.

**Release decision: HOLD.** Preserve Wave 72 and independent evidence on the draft review branch. Do not merge into default `erdos-203-binomial-hybrids` or close #3/#4. Erdős #203 is OPEN.

## Actual verification

- Fresh independent 50M linear-SPF census: 3,001,132 primes above 3, 388,513 odd joint orders, 75,249 G1/G2 hits across six q. All six K=1 exact fractions and K-infinity bounds reproduced. The q=5 odd floor is 91,828,776 at scale 1e9, not 91,828,777 (the latter is the upper ceiling). Five other odd floors agree. A separately implemented denominator-grouped checker confirms the correction.
- Uniform affine dual: 1,086 affine lines and 648 CRT lift cases checked. The source's 0.9514–0.9960 deficits use K=1, not all-hits. The latter give conservative lower gaps 0.828287445, 0.915141383, 0.978304701, 0.942343792, 0.984741244, 0.992922164.
- Actual 7/7-pin strict primality/geometry rerun passes 155 root-bearing primes + three distinct absent maxima; 431 covector classes, 26,756,368 lift points, 9/9 ECPP regressions. This is not complete support.
- Fresh 250/250 full-power GMP D1 replay, 186 EQ1 +64 GT1, 76 distinct residual primes, independent 4,590 divisor checks. Worst 796123552721/10^12. Inherited savings/known terms pinned, not independently re-derived.
- Public S18 slices: 187/187 unique target rows and 1,683/1,683 deterministic fields, closure/margins/G bit lengths checked. This is a supplied-certificate check, not a new full producer or exhaustive GMP replay. Prior 10 delta rows remain historical evidence; 678 of the 875 total original rows still outstanding. No private queue published.

## New progress beyond supplied summary

1. [Bounded-order exact certificate](tail.md), [independent council review](tail_review.md): factorize the complete 192 GCDs of 2^e−1 and 3^e−1 for every eligible low order e. The exact product and primality checks cover all possible low-order primes, **without imposing a prime-size cutoff**. For at most 2q distinct G1/G2 prime cosets (repeated slopes allowed), all six exact conservative charge bounds stay below one.

| q | charge upper bound | necessary number of G1/G2 primes for pure depth-two escape-fiber coverage |
|---:|---:|---:|
|5|10/13|52|
|7|7/9|108|
|11|22/25|250|
|13|54443/58233|679|
|17|551/616|669|
|19|38/41|738|

These are necessary cardinalities for the restricted families, not a construction or an unrestricted lower bound. Other depths, slopes and larger selections remain open. The positive-density unrestricted fixed-slope pool has divergent reciprocal charge; a blanket summable tail is not available.

2. [Maximal cofactor peeling](global_lift.md): a minimal periodic cover needs at least r distinct congruences at the largest r-adic valuation of their moduli. If exactly r, normals mod r must be parallel. Two independently implemented finite peeling runs give remaining G1/G2 candidates 7,381; 1,779; 224; 83; 0; 0 (q=5,7,11,13,17,19). In particular q17 (1,263) and q19 (851) peel entirely, using counts alone and regardless of intercepts, **only in the finite 50M restricted pool**.
3. [Mixed-depth CRT components](depth_bound.md): conditional uncovered fraction factors over coprime residual-modulus components. Some active component must have charge at least one. Stronger than summed charges, modest numeric gain for this census. Whole-origin vs escape-set weights differ; residual exclusions must be established.
4. [H3 support ledger recovery pilot](support_ledger.md): rows 1–8 yield 76 incidences, 36 zero-admissible-root incidences newly enumerated, all 77 historical root records match, 36 distinct moduli pass deterministic MR64. Thus 215 of prior 251 unenumerated incidences remain at this arithmetic/provenance scope. This is pinned-generator instrumentation, not independent derivation of support lemmas or a complete root proof.

## Gate and priority

Original gate: archive/pin/summary checks only for primality, D1, and most weighted fields; S18 field comparison only. A partial run misleadingly prints 7/7. Generic manifest parser does not enforce row uniqueness or regular-file metadata. Authentic original archive is clean. Independent `replay_tracks.py` explicitly performs real census, primality, D1 and S18 scoped comparisons and labels omitted tracks. It is not a global release gate.

Ranked next moves:
1. Complete the 40 remaining H3 support rows, factor products/valuations, deterministic primality and explicit root completeness. High impact, directly closes a concrete Issue #4 blocker.
2. Combine cofactor peeling with the exact order certificate and actual depth-zero/one residual budgets. High impact on lifting; don't merely grow p cutoff. Require an explicit admissible escape set and distinct-prime model.
3. Restore remaining authorized S18 and S17/S19 provenance and replay Issue #3. Keep unavailable/private input separate. Full counts and inherited debit derivations needed.
4. Harden archive verifier and label all scopes; no further claim of global solution.
