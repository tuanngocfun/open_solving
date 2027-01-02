# W106 track 1 — independent audit

Verdict: **PASS_FINITE_ALTERNATE_METHOD**, not a new overall pure-cover record. The independent reproducer uses exact integer GCD and exact factor product for every L=1..1440, verifies each factor by primality trial division (maximum p=119191), records first appearance as minimal joint order, and requires exact set equality with the candidate census prefix. It does not import the candidate solver. It peels by independently computing prime divisors and rational q-adic weights, constructs each individual quotient partition from direct modular powers, classifies directions by *sets of kernel points* in F_11² rather than projective logarithms, does not group equivalent leaves, and enumerates all 5005 center states with exact integer weights.

| cap | support | peeled steps | residual | coprime/transverse/parallel leaves | bound |
|---|---:|---:|---:|---|---|
| 1350 | 312 | 72 | 108 | 82/19/2 | 60412763947651/62851915526400 |
| 1420 | 321 | 73 | 128 | 98/23/2 | 7470580883319511/7479377947641600 |
| 1440 | 328 | 74 | 131 | 101/23/2 | 7480262617781911/7479377947641600 |

The last value >1 is failure of this sufficient bound, not existence of a cover. Stock Track1 outputs identical JSON in -B and -BO; old cap1350 reproduces 1102520570029/1142762100480. Old cap1400 3406922048671411/3399717248928000 >1, newly transverse cap1400 7467200482645861/7479377947641600 <1. No exhaustive claim that 1420 is maximal (cap1421..1439 not examined here).

## Why the arithmetic is sound

Put P=lcm(residual e), and work uniformly on (Z/PZ)^2. All e divide P and 60 divides P for these cases. Each prime's covering set is a single fiber of the surjective map (x,y) ↦ 2^x3^y in the cyclic subgroup of order e. Condition on a quotient cell modulo 60. Its image lies in a quotient fiber of size d=gcd(60,e); if compatible, the exact conditional mass is d/e. Centers 5,7,11,13 have e dividing 60, so are fully exposed in quotient. Their covered union is counted once. On its complement, the pivot 23 has e=11 coprime to 60, so takes exactly 1/11 of every cell. For any other leaf with 11 not dividing e, CRT implies independence with pivot. For a leaf with 11|e, its reduction to its order-11 quotient gives a linear form over F_11; if its kernel differs from the pivot kernel, the two forms are independent, so conditioning on the leaf's full fiber leaves the pivot uniform. (Even if 11^v divides e, the surjective map from the q-adic module to the cyclic group of order 11^v has full kernel reduction to the order-11 kernel, since one coefficient is a unit.) Thus 10/11 of that leaf survives removing the pivot, whereas parallel leaves are bounded conservatively by their entire mass. Maximizing each leaf over its possible projected colors gives an upper bound even without mutual independence between tails. This proves strict noncoverage after valid q-adic peeling: a deleted family with sum of reciprocal q-primary orders <1 can be avoided by choosing q-primary coordinates while the other coordinates are fixed; reverse peel induction therefore preserves noncoverage.

## Scope and missing evidence

- C4 includes an additional numerical claim “coupled M=60 + odd-prime anchors reaches 4000 (0.998440 <1)” not implemented in track1; search the other tracks for an actual witness before accepting. No evidence here certifies that extra claim.
- Single prime-order pivot is indeed the one-line case of anchor deletion. “k>=2 strictly dominate single pivots” needs qualifications; generally adding admissible constraints can only promise weak improvement, and equality may occur. Do not assert strict improvement for arbitrary instances.
- Track1 imports supplied census; it does not itself verify prime pool completeness. The independent cap-prefix regeneration remedies that for the three tested bounds but is not a production receipt gate.
- The already recorded mod-36 order cap 35000 is stronger, so 1420 advances only this alternate M=60 method. No GE100 change, no canonical case closures, no unconditional bound on general set cardinality, no global solution. Keep PR2/issues unchanged pending other tracks.
