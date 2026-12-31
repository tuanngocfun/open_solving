# Batch 1A: independent finite exclusions

All eight periods admit strict rational bounds. The largest is 209171/234600 at L=10322400 (margin 25429/234600). Of 768 known period–prime pairs, none failed order or valuation checks. Three periods leave residual 1. The remaining five have six nonempty bins, each with capacity one. See direction.json for witnesses, including exact primes, normals, bins, and tail contributions.

Run in this directory with Python 3.10+ and gmpy2 installed:
```
python3 -BO fold.py
cmp fold.tsv batch.tsv
python3 -BO direction.py /path/to/census.tsv --out ./replay.json
cmp replay.json direction.json
```

Adapted from W91 review/mods.py and direction.py, not the supplied W92 verifier. The fixed list is Batch 1A in the playbook. Binary powering computes 3^L modulo M=2^L−1 by folding high bits into low bits (2^L ≡ 1 mod M), allowing M as another representation of zero. Thus gcd(M,r−1) is the desired common divisor. The census is SHA-256 pinned to the same 22-million replay as W91.
The checker reuses the W86 direction_extra_a.py order, direction, partition and exact optimization helpers. It does not trust W89 bounds or supplied W91 summaries. Each known triple is (prime, joint order, valuation). Trial division proves primality; modular powers verify the exact joint order and both sides of each valuation. The stripped product reconstructs G, and an independent Eratosthenes sieve tests that no prime through 22 million divides the product of all residuals. For ascending divisors d of L, a joint gcd extracts the remaining primes of order d, with repeated stripping to remove full powers. Distinct primes in that bin exceed the cutoff and equal 1 modulo lcm(2,d); the product of the first c admissible progression terms cannot exceed the bin product if c such primes occur. This yields an upper cap without assuming primality of any residual.

For each distinct prime of order e, a translate of the kernel has mass 1/e. When q divides e, projection modulo q gives one line with normal determined by 2^(e/q), 3^(e/q). Delete the stripes occupied by k selected parallel lines. At least q−k stripes remain. Other directions are uniform across these stripes, as are kernels with q not dividing e. The surviving parallel mass is inflated by at most q/(q−k). A residual bin contributes at most c/d, multiplied by that same inflation if q divides d. If the resulting conditional union bound is below 1, coverage is impossible regardless of translate choices.

Scope: fixed-period finite model only. These are previous claims, not newly discovered targets, historical raw-shard recovery, unrestricted lifting, or a global proof.
