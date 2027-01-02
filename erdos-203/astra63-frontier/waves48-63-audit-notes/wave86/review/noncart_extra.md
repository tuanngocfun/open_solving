# Peer promotion: two non-Cartesian T02 screens

Two top new T02 candidates (not among T01's 12 or the directional rank-2–4 batch) are promoted within the public 557 finite-period GE100 population. Each was independently checked by direct GMP powering and a separate modular GMP route, and by trial stripping **all primes** through 22,000,000 via an Eratosthenes sieve. Exact joint orders are recomputed by repeatedly removing prime factors of gcd(L,p−1), and exact valuations and the reconstructed full GCD product are checked. No historical queue was needed.

| L | GCD bits | Known primes | Residual | Residual joint-order bin | Tail upper bound | Full bound |
|---:|---:|---:|---:|---:|---:|---:|
| 10568880 | 887 | 77 | 42275521 | 10568880 | 1/10568880 | 41184427/42275520 |
| 10901520 | 1215 | 96 | 39453121 | 173040 | 1/173040 | 14166227/14535360 |

The residual bins are isolated in increasing divisor order by simultaneous power divisibility; all remaining valuations are stripped at their first qualifying joint order. Each nontrivial bin admits at most one distinct prime via a product cap on integers >22M congruent to 1 modulo lcm(d,2). Both residuals are also directly trial-divisible to no factors (prime), though the result does not need that stronger observation. Full bounds are strictly below one.

Both periods share five *disjoint* triple blocks. The peer computed every image point directly over the finite torus of side lcm of the three orders; every pair projection reaches its full product cardinality. Triple intersections have either zero mass or reciprocal image size. Therefore inclusion–exclusion gives an upper bound on union mass, and subtracting the resulting lower bound on overlap savings within each block (then summing over the disjoint blocks) is conservative. Image sizes 120,1344,18900,9072,28800 and per-block savings 3/40,13/1344,41/9450,1/504,1/800 yield the exact aggregate saving 797/8640. No independence is claimed between blocks.

## Reproduction

From the W86 review directory, with the W85 head checked out separately as REPO, and T02 live JSON from the unified gate:

```sh
g++ -O3 t01_peer_gcd.cpp -lgmpxx -lgmp -o /tmp/noncart_direct
g++ -O3 "$REPO"/erdos-203/astra63-frontier/waves48-63-audit-notes/wave85/review/council/promotion_modular_gcd.cpp -lgmpxx -lgmp -o /tmp/noncart_mod
/tmp/noncart_direct 10568880 10901520 > /tmp/noncart_direct.tsv
/tmp/noncart_mod 10568880 10901520 > /tmp/noncart_mod.tsv
cmp /tmp/noncart_direct.tsv noncart_extra_direct.tsv
cmp /tmp/noncart_mod.tsv noncart_extra_mod.tsv
python -B -O noncart_extra.py --direct /tmp/noncart_direct.tsv --modular /tmp/noncart_mod.tsv --t02 live/w86_t02_live.json --out /tmp/noncart_extra.json
cmp /tmp/noncart_extra.json noncart_extra.json
```

Result: both candidates fully excluded in the pinned finite fixed-period model; no unrestricted covering or historical-provenance claim.
