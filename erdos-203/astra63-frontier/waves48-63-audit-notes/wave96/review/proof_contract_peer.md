# Council peer — exact finite directional proof contract

**SCOPED PASS for the existing eight Batch1A periods, HOLD for promotion.**

Work in the fixed period model T=(Z/L)^2, where each allowable prime p contributes at most one coset of K_p=ker(phi_p), phi_p(a,b)=2^a3^b mod p. Its order d_p is the order of the image of phi_p. The prime pool is exactly the distinct prime factors of G_L=gcd(2^L-1,3^L-1), with full G_L verified independently in W96. Exact known valuations and pairwise-coprime residual bins whose product accounts for the remaining factor ensure no prime is omitted or counted in multiple bins. A residual bin of exact joint order d contains primes congruent to 1 mod lcm(d,2); the cutoff and strict upper AP-product test bound its number of distinct prime factors. Repetition of a prime factor cannot add a new selectable coset.

For prime q dividing L and nonzero normal (u,v) over F_q, the map psi(a,b)=ua+vb mod q is well-defined and surjective. Its fibers have size L^2/q. The restriction psi|K_p is either zero or onto (because q is prime). When zero, psi factors through a nonzero homomorphism from the cyclic image of phi_p to F_q, equivalent to q dividing d and the order-q character phi_p^(d/q) being proportional to psi. Its kernel contains (-v,u), precisely the implemented character test. Each aligned coset consequently occupies one stripe; a nonaligned coset is uniform across all stripes.

Given arbitrary choices of targets/cosets for all primes, discard the stripes occupied by the selected aligned primes (at most k); pad to exactly k stripes. Since k<q, the complement is nonempty. On it, each remaining aligned coset has conditional density at most q/((q-k)d), while a nonaligned coset's density is exactly 1/d. Bound residual primes by the larger factor when q divides d and 1/d otherwise, using the proven AP count cap. The conditional union bound strictly below one therefore leaves at least one point uncovered for **every** choice of targets, even though the discarded stripes depend on those targets. This argument is a finite deterministic counting result, not a probability- or independence-based approximation. It applies to the stated fixed-period one-coset-per-prime model, not automatically to the original global Erdős question or a different arithmetic transfer model.

An independent Python exact check, without importing W96, read W92 direction.json, trial-divided all 768 known prime incidences plus all 6 residual bins (each a prime), checked joint order via prime-divisor minimality, reconstructed each complete pinned GCD by valuation products, and recomputed directional known sum, tail, bound and margin. The GCD equality to full exact arithmetic is independently established by native.md. All 8 rows match:

| L | known | residual primes | aligned known | bound |
|---:|---:|---:|---:|---:|
|10701600|98|1|16|18515849/21403200|
|10920000|99|0|13|1352407/1560000|
|10299960|103|1|22|111591/127160|
|10225800|106|2|23|388487/444600|
|10322400|90|0|28|209171/234600|
|10474200|78|0|14|1162529/1309275|
|10867500|94|1|25|9394687/10867500|
|10909800|100|1|20|9643169/10909800|

Worst bound = 209171/234600; margin = 25429/234600 > 0. This verifies the mathematics of eight already counted exclusions, independently of whether a general wrapper accepts malformed receipts. A residual-only receipt cannot stand in for a complete pinned exact GCD, aligned-prime, membership, and mass certificate. No further periods tested; no claim of new exclusions. Retain 160/557 and leave #3/#4 open, PR #2 HOLD until original separate obligations met.
