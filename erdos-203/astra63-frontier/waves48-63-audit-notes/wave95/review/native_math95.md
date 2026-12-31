# Independent exact-GCD proof contract (W95)

## Mathematical identity and independently evaluated controls

For positive integer L define A=2^L−1 and G(L)=gcd(A,3^L−1). Exact Euclidean reduction establishes
G(L)=gcd(A,(3^L−1) mod A).
The modular route may calculate the second argument as (pow(3,L,A)−1) mod A. Independent execution with Python integers compared direct and reduced Euclidean GCD, with the following exact results:

| L | direct and reduced GCD |
|---:|---:|
|1|1|
|2|1|
|3|1|
|4|5|
|5|1|
|6|7|
|8|5|
|10|11|
|12|455|
|16|85|
|18|133|
|24|455|
|30|2387|
|36|23350145|

Reproduce with:

```python
from math import gcd
for L in [1,2,3,4,5,6,8,10,12,16,18,24,30,36]:
    A=(1<<L)-1
    print(L,gcd(A,3**L-1),gcd(A,(pow(3,L,A)-1)%A))
```

The case L=1 has modulus A=1, for which the result is exactly 1; no division by zero arises. Equality of two serialized GCD tables, even with a matching hash, entails only equality of their contents. Exact GCD equality additionally requires evaluation of the mathematical expression or an authenticated certificate proving it. Divisibility of a proposed GCD by both arguments proves it is a common divisor only, not greatest: e.g. the common divisor 5 at L=12 is strictly smaller than actual 455=5·7·13. The corresponding mass 1/4 omits two primes whose orders 6 and 12 contribute another 1/4. The independent full GCD calculation restores the proof premise.

A factor-free exact GCD witness can alternatively establish G|A, G|B (B=3^L−1), together with coprimality of A/G and B/G. A Bezout identity x(A/G)+y(B/G)=1 proves that coprimality without factoring either quotient. Modular reduction can replace B by the residue modulo A, with exact equivalence. This is a mathematical certificate; the submitted table and hash alone are not such a witness.

## Whole-period checking contract

1. Authenticate the period identity from the canonical input universe. For each L, compute actual mathematical G(L) with direct/full and independently implemented folded/modular Euclidean GCD. Compare both to the supplied value and require actual exit success. Any bound exceeded is INCOMPLETE/HOLD, never PASS. A pinned immutable prior GCD and proof ledger is suitable only for those exact previously independently replayed periods, not an untested new one.
2. Check all known p are distinct deterministic primes, p>=5, with exact exponent e>0 dividing L, maximal valuation and exact minimal joint order. The minimality check compares pow(2,e/r,p) and pow(3,e/r,p) for every prime r|e. Divide all exact prime powers from actual G(L). This proves that the leftover residual R is not merely a caller-selected product.
3. Require pairwise coprime bins with product R. For bin H and proposed order d|L, compute D=gcd(H,pow(2,d,H)-1,pow(3,d,H)-1). Repeated gcd stripping removes H completely exactly when all its prime divisors divide D, hence have joint order dividing d; direct congruences also exclude 2,3. For each prime r|d enforce gcd(H,pow(2,d/r,H)-1,pow(3,d/r,H)-1)=1, so no prime divisor has a proper joint order. This proves exact common order d for every prime factor without factoring H; multiplicities do not inflate the count of distinct primes. Independently exclude all factors at/below cutoff using a complete deterministic sieve and block-product gcd, not a caller claim. All p satisfy p≡1 mod lcm(d,2). If H is strictly smaller than the product of the first c+1 progression terms greater than cutoff, at most c distinct factors exist. Then c/d bounds raw union mass, with additional justified directional conditioning if used.
4. Exact known and residual arithmetic is conditional on the above GCD proof. Any stripe reduction also needs q|L and an independently proved density formula for the specific conditioning/anchors; do not infer conditioned known mass from global known mass alone. Compute a strict rational <1 endpoint. Neither a successful header nor an AST property implies mathematical soundness.

## Complexity and scope

A and B have O(L) bits, powers/modular exponentiation are computable in O(M(L) log L) bit operations with standard binary exponentiation (M(n) denotes n-bit multiplication), and fast Euclidean GCD can be O(M(L) log L); memory is O(L) bits for full integers excluding implementation overhead. Repeated stripping by factors ≥2 reduces bit length at every successful step and terminates in at most bit_length(H) iterations. For a composite bin H of h bits, modular support tests need 1+ω(d) modular exponentiation pairs of O(M(h) log d) cost plus gcd, and exact factorization of small d (trial division O(sqrt d) integer divisions, or bounded factor routine). A deterministic cutoff sieve costs O(P log log P) elementary operations and O(P) bits or bytes depending on implementation. A progression-capacity product has cost controlled by c and its integer bit size; stop/reject once above H, with count and memory limits applied before allocation. These resource bounds justify fail-closed limits without weakening mathematical requirements.

This independent small-period calculation and proof contract certifies no new frontier period and does not establish a global Erdős result. Preserve already replayed 160/557, no Batch 1B, historical intersection unknown, PR #2 draft/HOLD and Issues #3/#4 OPEN.
