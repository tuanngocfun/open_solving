# Wave 84 independent final council — HOLD

Pinned review input: `9bc26314f58b79f950fc30ef8277b8be8708ad64` (W83). The actual default branch before this audit is `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009`. This council separates the submitted W84 source, subsequent independently verified extensions, actual command status, and mathematical scope.

## 1. Pure finite-period GE100

The submitted 10 new exclusions have independently verified complete prime-power GCD support, exact joint orders and disjoint CRT matching; all full upper bounds, including conservative AP residual caps, are strictly below one. The 13 inherited exclusions remain separate and the submitted union is 23/557. The two candidates promoted by the exact top-16 matching screen were also independently completed, rather than stopping at a known-only margin:

| L | Full GCD bits | Distinct factors | Residual >22M | Full bound |
|---|---:|---:|---:|---|
| 10805760 | 959 | 82 | 1 | 2700221/2701440 < 1 |
| 10783080 | 722 | 63 | 1 | 474374611/474455520 < 1 |

Separate fresh GMP recomputation of both promoted GCDs matches the specialist output; the peer independently verifies exact prime-power products, deterministic primality, joint orders and maximum-weight matching. Each pair subtraction is safe because the selected prime pairs are disjoint and the joint image size is the product of the two cyclic orders. The 13+12 exact ID union has 25 distinct public GE100 periods; **25/557 scoped exclusions, 532 outside the pilot**. Never decrement separate historical counts by these 25 without a complete exact ID-set join. No private W62 queue was accessed. The submitted source's residual certification rule avoids charging large merely probable primes as certified; when certification is absent, use complete residual-bin AP packing caps. A schema pass does not prove the factor/support identity on its own.

Evidence: [GE100 peer](GE100_PEER.md), [Issue #3 council](ISSUE3.md).

## 2. Arithmetic bridge and two-modulus extensions

A fresh alternative exact primitive-support GCD computation checks 16,000 direction caps, including all K=1,000 cases. For the restricted four-family, fixed-support, one-coset-per-distinct-prime model with q dividing every selected e_p, the necessary total prime counts are 31,926 / 35,941 / 43,990 / 55,985 for q=17/19/23/29 respectively. These are necessary counts, not an upper budget on available primes. The same arithmetic can be extended to mixed orders only with an independently certified background-union budget.

For arbitrary Q and e=e_p, g=gcd(Q,e), a selected coset occupies exactly g/e of a Q-fiber when its target belongs to that fiber's image, and otherwise has zero mass. The projected support is a coset of a kernel of index g if the target is reachable. For Q=q1*q2 this gives full support, a line in one component, or a line pair, according to divisibility. This follows from H^Q's cardinality e/g and uniformity of finite homomorphism fibers. The entire nondividing-order background union, of order lcm L0 coprime to q, has uniform fiber mass U. On an exclusive cell q-dividing primes need total conditional mass at least 1−U. A valid upper budget U0≥U yields the corresponding modified integer count bound. If gcd(k,L0)=1 for each assigned dividing-order prime, conditional mass on the uncovered background remains 1/k and the original bound persists for U<1; without coprimality it need not. No unconditional mixing or independence is inferred.

The separate two-modulus computation checks 2,000 joint orders (32,000 direction-pair tests, 18 nontrivial support bins). With Q=q1q2 dividing every e_p, only the prescribed four-family supports in each component, and one coset per distinct prime, the necessary lower bounds are:

| q pair | Required line pairs | Lower bound |
|---|---:|---:|
| 17,19 | 1152 | 577143 |
| 17,23 | 1408 | 705399 |
| 19,23 | 1584 | 793583 |

One exclusively covered cell is charged per line pair, not every exclusive cell, and no prime is charged twice. Independent alternative modular-GCD and AP-ceiling calculation matches; the finite p≤200,000 slope census separately reproduces 233 records and exact rational masses. **These counts do not imply a contradiction for unrestricted actual-prime coverings**, which may have other directions, primes with only one or neither modulus dividing their order, and unrestricted offset assignment. Rising K alone is not a general obstruction. In particular an all-offset unrestricted fractional cell LP cannot beat additive mass solely with single-prime weighted supports: translation-uniform assignment is feasible whenever total mass reaches one. An improvement needs coupled groups, overlap or an integer constraint.

Evidence: [Bridge peer](BRIDGE_PEER.md), [CRT peer](CRT_PEER.md), [Issue #4 council](ISSUE4.md).

## 3. Local AP and lifting

Independent dense-integer certificate reconstruction verifies all 1,016 active subsets, 1,012 contradictions with 8,009 terms and four constructive two-label families. The strengthened argument applies to arbitrary r≥2 and m≡−1 mod q but m≠−1 mod q^r, q≥23, in the retained AP projection problem with at most two new distinct projected output labels and singleton C/D lifts. Combining mandatory C-only and D-only equations with an integer zero-vector certificate leaves (m+1)U=0 mod q^r, with U mod q a unit (absolute certified residual in {1,2,7,8,9,10}); thus even a delayed tilt cannot escape. Selecting one representative for every projected input residue shows the exclusion remains valid if A/B have arbitrary nonempty multiplicity. Existence for the four families is only proved by explicit singleton constructions, not arbitrary multiplied A/B. Output multiplicity is not covered.

The q17 74 mandatory rows/16 rectangles, ≥q19 76/22, 833 output-label omission checks and sharp 29 singleton-output bound remain valid. The ≥22 output-slot corollary is necessary only with fixed singleton A/B projections allowing C/D multiplicity; attainment of 22 not asserted. Fresh q17 certificate membership checks verify 4,330 terms in 224 covers; M6 2136 remains an inherited restricted bound. All finite root and M2/M3 regressions are scoped, not global arithmetic solutions: 74/4/0 and 4/4/0 separate ledgers, eight genuine local witnesses.

Evidence: [AP peer](AP_PEER.md), [cover peer](COVER_PEER.md).

## 4. Actual execution and report-interface limits

The first original external preflight with dispatch exited 1 with `unified_gate_failed:rc=1`; no child stderr or durable nested report survives, so the cause cannot be attributed conclusively (CPU contention is not an observed causal diagnosis). This is a failed dispatch, not a PASS. A separate real static preflight exit succeeded: 766/766 transitive pins, 14/14 payload hashes, 17/17 negative controls. Fresh separate T07/T08/T09 source runs and the independent checks support their reported local results; T08 records 162/162 negative mocks. At writing, the separate higher-timeout unified-gate retry had no saved result; **do not claim all 9 tracks or 81 checks passed until a real result exists**. The gate peer reconciles exact public IDs independently; source T09's count-only comparison does not by itself establish exact identity or verify hash content. Interface mock tests and executed arithmetic are separate evidence categories.

Evidence: `../first_preflight_failure.log`, `../preflight_static.json`, `gate_peer_w84.json`, specialist `../gate/REVIEW.md`; if a retry subsequently completes, preserve its own command, status and output separately.

## 5. Governance and recommended next action

**HOLD; no default-branch merge, keep PR #2 draft and Issues #3/#4 OPEN.** The exact exclusions, arithmetic bounds and AP theorem are substantive reproducible research milestones fit for scoped audit-branch publication; they do not establish Erdős #203. Historical issue #3 provenance is not closed: 85 S19 originals and 678 S18 historical deltas remain absent, full census and exact replay of original retained claims still needed. Issue #4 original 48-row and all-k including r=1 obligations and global actual-prime label assignment, unrestricted mixed orders/projections, simultaneous lifts and CRT/B1–B5 remain unresolved. Prioritize bounded exact GE100 candidates, proof-relevant overlap/coupled assignment, general mixed-support arithmetic with certified tail budgets, and historical provenance. Preserve submitted files unchanged; group independent evidence and correction reports distinctly. No external submission endorsed.

Coordinator follow-up: standalone source retry subsequently PASS (9/9 tracks, 81 checks, zero errors, 285108 ms); rerun of gate peer with --require-unified PASS. This supersedes only the pending status at the council handoff, not the initial failed dispatch or scoped HOLD.
