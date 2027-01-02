# Independent proof council — residual support and capacity lemma

**Scoped PASS; retain HOLD for general proof gate.** This check only concerns exact prime-order support of a given bin and its count/capacity bound. It neither certifies the full-period input GCD nor adds a new period.

## Proof review

For any integer H>1 and d dividing L, put g_s = gcd(H, 2^s-1, 3^s-1). Working modulo H computes the same gcd exactly. If repeated division of the remaining H by gcd(remaining,g_d) reaches 1, then every prime divisor p of H occurs in g_d: equivalently (2^d,3^d)=(1,1) mod p. Conversely, if every prime divisor occurs, stripping reaches 1 even when H has larger valuations than g_d. Thus p is neither 2 nor 3, and its minimal joint multiplicative order e_p divides d. If e_p is a proper divisor of d, some distinct prime r dividing d also satisfies e_p | d/r. Therefore the requirement gcd(H,2^(d/r)-1,3^(d/r)-1)=1 for every such r is equivalent to exact order d for **all prime factors**. This holds for composite H and arbitrary repeated powers, not merely prime H.

The independent cutoff sieve excludes every prime factor p<=P, not merely those present in a caller-supplied list. Together with exact order support, each distinct p lies in the progression 1 mod lcm(d,2). Let f be the first such integer above P, s=lcm(d,2). If H< product_{i=0}^c(f+i*s), then H cannot contain c+1 distinct prime factors; sorted factors each exceed or equal the corresponding progression member. This proves at most c distinct factors and the bound c/d on raw mass. Repeated valuations cannot invalidate the inequality.

For the directional tail, if the stripe conditioning is on a prime-q coordinate and the event has period dividing d with q not dividing d, CRT independence preserves its unconditional mass under that stripe. If q divides d, safe inflation by q/(q-k) follows from conditioning on a region of fraction (q-k)/q. These statements need actual stripe/coset model hypotheses, valid q and k, and a known mass 1/d; they are not granted by the bin checker alone.

## Independent execution

Run:

```sh
python -BO proofcouncil94.py residual_peer94.py PATH_TO_PINNED_W92_DIRECTION_JSON
```

The standalone oracle trial-factored H, independently brute-searched the joint order at each small prime, and compared against the submitted factor-free checker for 76,752 pairs H=2..1600 and d=1..48 (L=2d). All comparisons matched: 31 positives including 14 composite or repeated-power positives, all remaining cases rejected.

Independently trial-divided each of the six real bin integers through its square root, and verified the exact joint order by modular exponentiation and every prime divisor of d. All six were prime; cutoff, AP endpoints, capacity c=1, residual product and exact tail all matched. See log. This direct small-factor check supplies an independent check of the factor-free helper on these real bins without relying on its global sieve.

## Scope and integration limitations

- check_capacity() by itself does not invoke the cutoff sieve: require both order support/AP capacity and complete cutoff check, always. verify_real_rows() invokes the sieve on the product of residuals, which is mathematically safe for these eight fixed rows.
- The AP lower bracket is stronger than necessary for a sound upper bound; the strict upper bracket is decisive. Require integer endpoints, positive first and step, canonical exact count if using the exact bracket.
- The proof is conditional on exact H, period and bin assignment. Full GCD equality, known factor stripping/completeness, disjoint/exhaustive bins, authentic typed cohort membership, full joint directional arithmetic and strict bound must be checked independently; the helper does not claim these.
- Keep resource bounds for d factorization, H bit-length, AP loop and cutoff sieve. The supplied helper caps P at 22M and c by H bit-length, but unbounded d/H can still be expensive. No production untrusted general-purpose gate should inherit a caller's arbitrary resource size.
- No new period tested or excluded; support lemma has general mathematical merit, but independent arithmetic here is scoped to the six pinned real bins and small exhaustive oracle. Do not run Batch 1B on a mere subcheck PASS.

**Council verdict:** adopt the exact factor-free support + independently verified cutoff/upper-bracket method as a narrowly scoped verifier primitive. Retain PR #2 draft/HOLD and both issues open.
