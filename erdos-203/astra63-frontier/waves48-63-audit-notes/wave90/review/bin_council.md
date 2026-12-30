# W90 independent residual-bin council

**Scoped PASS of actual residual arithmetic.** Executed `python3 -B -O bin_council.py ../source/w90_new45_certificates.json --out bin_council.json`. This portable standard-library checker independently factors each submitted residual bin by scanning its progression and certifies every resulting prime by deterministic trial division, exact joint multiplicative order, and maximal valuation. It does not itself recompute the full integer GCD; the separate A/B/C exact GCD replay supplies that premise.

- 45/45 submitted rows passed; 25 nontrivial residuals and 20 unit residuals.
- 33 nonempty bins, 34 distinct-prime incidences, valuation sum 34; maximum residual prime 1,276,704,001.
- Every residual prime is >22,000,000, disjoint from the corresponding known list, with exact order equal to the declared bin divisor and exact valuation in the full GCD.
- All 33 maximal AP capacities and all 45 exact rational tail sums matched. No assumed probable primes or floating-point arithmetic.
- The provided source verifier's general omissions remain: it does not independently establish cutoff, order partition and maximal capacity. The specific submitted rows are nonetheless valid under the independently verified full-GCD premise.

## Why the capacity is an upper bound

For a bin $B_d$ consisting of residual primes $p$ with exact joint order $e_p=d$, each $p$ is odd and $d\mid p-1$. Thus $s=\operatorname{lcm}(d,2)$ divides $p-1$. Let $C=22,000,000$ and $a=1+s\left(\lfloor(C-1)/s\rfloor+1\right)$, the smallest integer congruent to 1 modulo $s$ that strictly exceeds $C$.

If the bin contains $t$ distinct primes ordered increasingly, the $i$-th prime (zero-based) is at least $a+i s$. As $B_d$ is the product of the prime powers, the product of the distinct primes divides $B_d$ and is at most $B_d$. Therefore $\prod_{i=0}^{t-1}(a+i s)\le B_d$. If $c$ satisfies both $\prod_{i=0}^{c-1}(a+i s)\le B_d$ and $ B_d < \prod_{i=0}^{c}(a+i s)$, the strict second inequality proves $t\le c$. A repeated valuation only increases the bin integer; it never permits a second independent event from that same prime. It can make the estimate conservative but cannot invalidate it. Checking only the first inequality would *not* prove an upper bound.

For the prescribed finite torus model, a prime of exact joint order $d$ excludes at most one coset of mass $1/d$. Conditioning by the selected stripes for pairwise coprime prime-power moduli $Q\mid L$ with at most $k<Q$ selected labels gives the applicable residual contribution $\min(\gcd(Q,d),Q/(Q-k))$ times the unconditioned mass at each modulus. The product bound depends on the independently verified uniform CRT model. Thus one bin contributes at most $\frac c d\prod_Q\min(\gcd(Q,d),Q/(Q-k))$. Summing gives the checked rational tail. The checker also compares every product of bins against the declared residual integer, checks disjoint factors and confirms exact valuations by modular exponentiation.

**Decision:** These residual-bin checks support promotion of the actual 45 finite-period witnesses if the exact GCD and known/stripe checks independently pass. They do not establish the unrestricted Erdős #203 claim or historical provenance and cannot by themselves close Issues #3/#4.
