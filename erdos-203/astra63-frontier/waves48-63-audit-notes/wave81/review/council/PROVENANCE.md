# Wave 81 provenance council — public GE100 triage

**HOLD Issue #3.** T07 correctly separates numerical closure of the 85 S19 rows (full GCD equality already established by W80, 3/3 fresh W81 sample) from 85 missing historical originals and 678 unresolved S18 delta rows. Current T07 is a fast pinned certificate replay, not a new full all85 GMP computation. T09 validates 375 prior pins and 74 W80 review files; the outer 450-pin preflight binds the review manifest itself. None of these facts reconstructs missing historical evidence.

## New exact triage of 557 public hard targets

Actual independent run at d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e used the public W64 target lists only. All six lists are sorted and individually unique, all 15 pairwise intersections empty; 1126 public distinct IDs. The three GE100 lists comprise 557 IDs (S17 183, S18 182, S19 192, not IDs 182/183/192). No private queue access.

Computed the W79 independent C++ full joint-order sieve up to p=22M for all 557 GE100 periods. Certified the returned 10,157 distinct (prime,order) pairs again in Python using deterministic primality at this size, modular exponentiation, and prime-factor order-reduction; all 49,240 (L,p) pairs unique and e_p divides L. For each L, calculated exact rational sum of 1/e_p over these known primes:

| Shard | Known sum >= 1 | Known prime occurrences | Minimum known sum | Maximum known sum |
|---|---:|---:|---|---|
| S17 | 183/183 | 16047 | 47893/47892 | 322417/252252 |
| S18 | 182/182 | 16039 | 5258677/5257800 | 4420793/3511200 |
| S19 | 192/192 | 17154 | 2733779/2733120 | 14341843/10810800 |

**All 557/557 already violate the additive sufficient non-cover threshold using only these known primes.** Additional factoring of the residual GCD adds nonnegative terms and cannot lower this sum. This is a rigorous screening result, not a proof of a covering system, non-cover theorem, or impossibility of improving with overlap/other bounds. In particular, avoid spending hundreds of full GMP runs solely to try to show the unmodified additive sum <1 on these same periods. Prioritize tighter overlap/distorted measure or exact residue-class constraints and run small pilot cases near the threshold separately; residual GCD completeness remains necessary before certifying any stronger full-domain bound.

New output is aggregate only, with precise input hashes and digest of regenerated census stream. Reproduce from the pinned checkout, not a mutable review branch:
```sh
B="$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes"
g++ -std=c++17 -O3 "$B/wave79/review/finite/census_known_orders.cpp" -o /tmp/ge100_census
python3 -B ge100_triage.py "$REPO" /tmp/ge100_census
```
Actual exit 0. See ge100_triage.json. No private W62 queue read, reconstructed or published.

Closure requires one exact, duplicate-free, semantically verified result per claimed public ID, complete factor/census evidence and truthful historical provenance labels. If maintainer explicitly narrows the claim to verified new arithmetic, separate historical recovery into a follow-up. Pending that decision, PR #2 and Issues #3/#4 stay OPEN/HOLD.
