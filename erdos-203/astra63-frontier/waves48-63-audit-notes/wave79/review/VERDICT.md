# Wave 79 independent review — genuine engineering replay PASS; mathematical HOLD

**Erdős #203 remains open.** Seven subagents were actually dispatched (one PR scope review and six specialists), with two cross-review discussions and root integration. Original archive SHA-256 `40ad94655ba9b13f84db2734d80bf0593cb8fd2a2f30ed9e2e0450fe449fa866`, 106,829 bytes, 16 entries, 15/15 payload hashes, 301/301 pins, 17/17 archive mutations.

Pinned PR base for this audit: `70c6167b38ffe2e745abfa824d304f129e0824e9`. Actual default branch `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009`. The original draft PR #2 is not yet eligible for merge; Issues #3 and #4 remain OPEN.

## Engineering checks

All nine original tracks independently ran to completion. The original ZIP also passed a **full external preflight + real unified dispatch** (98.571 s inner wall clock, all nine track statuses PASS, no skipped/errors, 12 AST files), not just mocks or log replay. T03 1,234 covers with 22/22 digests and zero weight-two branch covers; T07 regenerated the 45 factor products and 90 primes with 100 certificate nodes and no PARI/GP process, matching the shipped certificate byte-for-byte. T08 54/54 negative and 9/9 positive controls. This closes the two W78 execution blockers.

The schema gate is materially improved, but local synthetic contradictory-summary controls show missing checks on some reported mathematical outcome fields; the outer dispatch wrapper does not validate success status itself. These are report consistency gaps, not observed false arithmetic claims. The actual genuine dispatch was independently checked and valid. Certificate metadata schema can still be stricter; no false primality certificate observed.

## New independently validated results

| Workstream | Independent result and exact scope |
|---|---|
| H3 (T01) | 61/61 centered beta11 Subbranch B reproduced. Analytic centering proof generalizes to all balanced local shapes a,b>=2, c,d>=1, proper prime q>max(shape), m!=0,1: simple roots of K via a hypergeometric ODE; CD determinant nonzero at K=0. A centered representative exists by translation. The remaining higher-weight elimination is still only the 61 shapes. Tested 3,375 broader shapes, 28,631 legal roots, plus 526 canonical roots; peer verified 181,447 integer recurrences. |
| q17 (T02) | 224/224 covers, 20 orbits, each with independent mandatory-C linear inconsistency certificate, so no singleton fixed-projection lift at q² or higher. Exact deletion-relaxation lower bounds on *required extra C labels*: shape (9,11,15,3) histogram 1 at 2, 3 at 4, 2 at 5, 4 at 6; shape (10,11,15,4) 2 at 3, 3 at 5, 4 at 6, 1 at 7. 61,192 smaller subsets solved or certificate-pruned and first consistent subsets checked. Not actual lift minima. Replacement pure-C witnesses 19–25 provide upper bounds only. |
| M2/AP (T03) | Actual 1,234 covers full re-enumeration; 729 packed-vs-direct remainders, 729 systems, 396 projective-ray and 313 affine lookahead checks. New exact AP slope rigidity for **all proper primes** (including q13 and q17) at every q^r, and even projected slope initially unspecified, for fixed singleton projections. Peer checked 28 base cases and sparse identities. Machine-specific CPU 38.57s, wall 64.56s; do not claim independently measured 24x speedup. |
| Orbits (T04) | 1,400 q13 containment cases, 40/42 strict drops; independent dense checker rules out 58,782 and 90,024 extra-support subsets spanning 98/89 minimal projected covers; sharp minima 20,22 at the two remaining orbits. No-drop result includes arbitrary repeated output slots in specified local model. |
| M6 (T05) | Reproduced necessary abstract K>=771/772 width8, K>=860/863 width16 (unfiltered/primitive); new width32 necessary K>=1034/1046 via exact penalty relaxation, not sharp realizability. Width1024 6,144 rows and 13 boundary GCD checks. |
| Finite trace (T06/T09) | 85/85 public S19 replay, fresh sieve full joint-order census: 6,081 prime occurrences, 2,633 distinct primes, 6,328 sum of exponents, max valuation 6. Explicit prime-power products match all pinned independently computed full-GCD bit lengths; every factor and order checked. Exact arithmetic conditional on pinned per-period bits, which came from W78 full-power GMP evidence. Worst 194447/194796<1. 222 prior pins and 78 manifest entries replay; no private queue accessed. |
| Primality (T07) | Full Python factor generation plus independent alternate deterministic 64-bit MR and recursive Pocklington verifier; 45/45 products, 90 distinct factors, 100 nodes, max166 bits. Byte-identical regenerated certificate. |

## Governance and priorities

No unconditional theorem or proof of Erdős #203 is claimed. The centering advance removes an assumption in a balanced local model; other v2/v3 branches and generic K0 rank exceptions remain. The AP and q17 multiplicity results explicitly require fixed projection slots. They do not impose global projection retention. The unrestricted B1–B5 bridge remains OPEN.

Issue #3: numerical public S19 closure is not original historical provenance; 85 originals still missing, S18 and GE100 remain unresolved. Private 688 queue was not accessed or published. Issue #4: other branch and global obligations. Original CI checks were absent at pinned PR head; passing a research gate is not a GitHub CI approval.

Keep the default branch unchanged. Preserve the original source and publish the independent evidence in grouped commits on the draft branch, without closing issues. Next priorities: (1) analytic treatment of v2!=0 and other generic H3 branches, (2) actual global retention/multiplicity and CRT bridge, (3) recover or explicitly narrow historical provenance claims; (4) tighten remaining report-contract predicates. Do not confuse an increasing wave number with progress toward the global theorem.
