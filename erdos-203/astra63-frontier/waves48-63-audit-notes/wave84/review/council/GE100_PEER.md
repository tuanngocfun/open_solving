# GE100 peer: exact support and matching check

**Scoped arithmetic PASS** on all 12 new exclusions. The independent checker reads the first specialist's complete direct GMP GCD values and recomputes every factor's primality by deterministic trial division, its joint order by enumerating divisors of gcd(L,p−1), and the entire prime-power product. The latter equals the listed full GCD exactly; no factor or valuation can be omitted without changing that equality. It independently enumerates the simultaneous cyclic subgroup of 2 modulo each matched pair of primes and uses the quotient order of 3, confirming image size e_p e_q. Therefore the intersection of any two chosen cosets is exactly 1/(e_p e_q); disjoint prime matching pairs may subtract their intersections from the union upper bound without double-counting. Exact rational individual charges, overlap deductions, and residual AP caps reproduce all 12 strict <1 bounds. All four nontrivial residual factors are trial-certified. For the two promoted targets it independently solves a bitmask maximum-weight matching on the top-16 eligible prime graph, not merely the provided matching.

A separate direct GMP recomputation for both promoted periods uses the full power 3^L−1 reduced modulo 2^L−1 before the gcd; see source and resulting comparison output.

| Promoted L | GCD bit length | Distinct prime factors | Residual (>22M) | Exact matching charge | Full union upper bound |
|---:|---:|---:|---:|---|---|
| 10805760 | 959 | 82 | 1 | 8987/161280 | 2700221/2701440 |
| 10783080 | 722 | 63 | 1 | 23599/406560 | 474374611/474455520 |

Both promoted periods are S19. Full explicit factors and matched pairs reside in the specialist's targeted.json; peer mathematical results reside in ge100_peer.json. Independent membership join establishes 13 inherited pilot IDs and 12 newly verified IDs, all distinct members of 557 public GE100 targets, giving 25 scoped finite-period exclusions and 532 outside this pilot. This does not subtract from unrelated historical counts or establish global coverage obstruction. No private queue data accessed.

Reproduction:
```sh
cc -O3 -Wall -Wextra ge100_peer_gcd.c -lgmp -o /tmp/ge100-peer-gcd
/tmp/ge100-peer-gcd 10805760 10783080 > /tmp/ge100-peer-gcd.txt
python3 -B -O ge100_peer.py --repo CHECKOUT --geo REVIEW/ge100 --fresh /tmp/ge100-peer-gcd.txt --out /tmp/ge100-peer.json
```

Retain Issue #3 OPEN: further historical provenance, complete exact replay, and remaining public finite targets unresolved. Report-interface validation cannot substitute for these exact independent prime-product and intersection checks. **PR #2 HOLD.**
