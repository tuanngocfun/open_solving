# W96 restricted SAT/math peer — scoped PASS

Independent of both the supplied SAT proof and the first audit oracle, the complete prime pool for L=12 is obtained by direct exact GCD: 455=5·7·13. Every prime dividing that GCD allows a fixed multiplier residue to cover precisely those lattice points with matching value of `-(2^a3^b)^{-1} mod p`. On the four points (0,0), (0,1), (0,2), (1,8), the required residues are distinct at every prime:

| p | Required residues |
|---:|---|
| 5 | 4,3,1,2 |
| 7 | 6,2,3,5 |
| 13 | 12,4,10,5 |

Therefore any multiplier covers at most three of the four points. The contradiction needs only pigeonhole, not SAT. The proposed RUP proof encodes exactly this obstruction and is a valuable method demonstration. Exhausting all 455 multipliers independently recovers coverage histogram [27,212,192,24,0]; the *smallest* deleting-point witnesses are 17,62,44,38. This independently confirms minimality; the published 226/376/142/51 are also valid, not necessarily minimum representatives.

## Bounded exploration beyond the pilot
For each L=1..30, independently factor the complete exact GCD, enumerate the order-image of (a,b) on the L×L lattice for every prime, and enumerate **every** multiplier modulo the radical of G. This is exact for the stated finite model (prime divisibility only). All 30 cases have density sum strictly below 1, so no SAT proof is needed. Largest density bound is 1/2 at L=12,24. Examples:
- L=16: primes 5,17; mass 5/16; maximum 76/256 covered.
- L=24: primes 5,7,13; mass 1/2; maximum 248/576 covered.
- L=28: primes 5,29; mass 2/7; maximum 224/784 covered.
- L=30: primes 7,11,31; mass 3/10; maximum 252/900 covered.

For each p the subgroup size e is the number of distinct image residues. The map from (Z/LZ)^2 to this subgroup is a homomorphism, so every nonempty fiber has cardinality L²/e. Thus sum_p 1/e bounds the covered fraction for any multiplier, and the independent full enumeration agrees. The proof of complete exclusion of L=12 under this fixed periodic model already follows from mass 1/2; it was also independently studied in W95. These are method checks, **not new frontier exclusions**, and no update to the 160/557 cohort.

For actual higher density cases, target restricted-point UNSAT only after authenticating the complete prime pool and exact residue mapping; if two primes can cover the same point, use independent incidence truth tables. An UNSAT proof on necessary constraints is sufficient, but a SAT result for a small subset does not establish a covering on the complete lattice. The W96 routine is RUP, not full RAT/LRAT. Its honesty flags should remain negative; no Issue #4 closure or global Erdős proof.

Reproduce: `python -BO sat_peer.py` (log: `sat_peer.log`).
