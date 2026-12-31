# W91 batch 0: prior22 directional replay

22/22 strict bounds. Worst: 2632393/2664090 at L=10656360 (margin 31697/2664090). The 1,693 known (L,p) pairs leave 16 unit residuals and seven nonempty order bins across the remaining six periods. See direction.json for individual witnesses.

Inputs: the 22 IDs in cohort.json, the separately replayed realgcd.tsv (see REPLAY.md), and the pinned 22-million census. Run from this directory:
```
python3 -BO direction.py /path/to/census.tsv --out ./replay.json
cmp ./replay.json direction.json
```
The checker reuses the W86 direction_extra_a.py order, direction, partition and exact optimization helpers. It does not trust W89 bounds or supplied W91 summaries. Each known triple is (prime, joint order, valuation). Trial division proves primality; modular powers verify the exact joint order and both sides of each valuation. The stripped product reconstructs G, and an independent Eratosthenes sieve tests that no prime through 22 million divides the product of all residuals. For ascending divisors d of L, a joint gcd extracts the remaining primes of order d, with repeated stripping to remove full powers. Distinct primes in that bin exceed the cutoff and equal 1 modulo lcm(2,d); the product of the first c admissible progression terms cannot exceed the bin product if c such primes occur. This yields an upper cap without assuming primality of any residual.

For each distinct prime of order e, a translate of the kernel has mass 1/e. When q divides e, projection modulo q gives one line with normal determined by 2^(e/q), 3^(e/q). Delete the stripes occupied by k selected parallel lines. At least q−k stripes remain. Other directions are uniform across these stripes, as are kernels with q not dividing e. The surviving parallel mass is inflated by at most q/(q−k). A residual bin contributes at most c/d, multiplied by that same inflation if q divides d. If the resulting conditional union bound is below 1, coverage is impossible regardless of translate choices.

Scope: fixed-period finite model only. These are previous claims, not newly discovered targets, historical raw-shard recovery, unrestricted lifting, or a global proof.
