# Two separate finite-scope mathematical observations

## Pair-full non-Cartesian quartet

Let H be the image of a rank-two finite torus under four primitive linear cyclic characters of orders e_i. Suppose every pair projection is onto. For any offset pattern, singleton and pair event masses are fixed at $1/e_i$ and $1/(e_ie_j)$. A compatible triple has intersection measure $1/|H_{ijk}|$ and an incompatible one has zero. The analogous four-fold value is $1/|H|$ or zero.

All four triples compatible implies quadruple compatibility: at each prime-power component, select two rows with highest positive exponents. Pair surjectivity gives an invertible 2-by-2 reduction modulo the prime. The rows with weaker exponents are determined by the selected two residues modulo their own exponents; compatibility of their respective triples with those two forces the needed values. If at most two active constraints there is nothing more to check. CRT then gives a common torus value.

Therefore the maximum union is exactly
$$
\sum_i 1/e_i-\sum_{i<j}1/(e_ie_j)+\sum_{i<j<k}1/|H_{ijk}|-1/|H|.
$$
All-zero offsets attain it. When the quadruple is incompatible, at least one triple term is lost, of size at least $1/|H|$, so the same upper bound follows. No assertion here for alternating inclusion-exclusion with five or more events.

Independent exact enumeration: primes (5,7,11,23), orders (4,6,10,11), image 1320, pair sizes 24,40,44,60,66,110; triple sizes 120,264,440,660. All 2640 possible offset vectors: maximum 650/1320 = 65/132, saving 19/165. New safe opportunity: allow these non-Cartesian pair-full quartets in exact packing. No new exclusions claimed from this extension.

## Scope of the AP output-cardinality bound

The retained projected C,D label theorem is not an unrestricted minimum. In the canonical equal-input case A=B=[-5,5], choose C=[-9,9] (19 values) and D={-5-5m,5+5m} (2 values), under the delayed-tilt assumptions q>=23, m=-1 modulo q but not modulo q^r. Every pair is covered because only sums ±10 are absent from C. The two D values are distinct (their difference is 10(m+1)). Total 21 slots instead of the retained-label 22. For these canonical inputs the D outputs are injective across 121 pairs: equality mod q forces identical x-y; then (m+1)(y-y')=0 modulo q^r forces y=y' since |y-y'|<=10<q. Every omitted C sum requires its positive multiplicity in D; hence at least 21 slots unrestricted, attained above. This does not assert the same for arbitrary lifted inputs. Independent exact verification 7562 cases, q=23,29,31,47,53, depths 2–5. No actual-prime assignment or general covering result.
