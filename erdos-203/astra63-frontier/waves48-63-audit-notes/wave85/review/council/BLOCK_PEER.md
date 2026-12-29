# Peer review: the 102nd W85 exact block-packing screen

**PASS (full exact finite-period exclusion).** The independently published source set of 101 flips is included in the exact-packing set of 102. The one additional period is S17, L=10137600. This check used a separate single-period prime sieve, not the W84 multi-period census implementation, and direct orbit enumeration, not the other independent review's rank criterion.

The sieve tests joint orders dividing L for every prime from 5 through 22,000,000. It finds 84 primes; the Python verifier independently checks their primality, joint orders, membership in the top-16 pool for the selected blocks, pairwise disjointness of all block members, and exact image sizes. The exact orbit sizes under multiplication by 2 and 3 modulo the block primes are:

| primes | joint orders | image size | saving |
|---|---|---:|---:|
| 5,7,23,601 | 4,6,11,75 | 19800 | 269/3300 |
| 11,19 | 10,18 | 180 | 1/180 |
| 13,17 | 12,16 | 192 | 1/192 |
| 31,37 | 30,36 | 1080 | 1/1080 |
| 73,97 | 36,48 | 1728 | 1/1728 |
| 41,61 | 40,60 | 2400 | 1/2400 |
| 67,89 | 66,88 | 5808 | 1/5808 |

Every image size equals the product of the orders. By uniformity of a finite-group homomorphism on its image, the coset events in a block are independent under the uniform measure on a common finite period. Union bound across disjoint blocks (and the remaining primes) is valid regardless of cross-block dependence.

Total additive mass 11090087/10137600, overlap savings 61663/653400, known-only bound 66880283/66908160, gap 27877/66908160. The finite cutoff alone cannot certify a full exclusion. However, direct full-power GMP GCD now gives 1009 bits; all 84 prime valuations were stripped and the residual equals 1, with the exact product of prime powers equal to the GCD. Thus this period is promoted to a full pure finite-period exclusion, distinct from the source 35 and the separately attempted top three promotions. Other known-only flips are not promoted by this proof.

Replay from the council directory, with the adjacent blocks directory:

```sh
g++ -std=c++17 -O2 -Wall -Wextra block_peer_sieve.cpp -o /tmp/w85_block_peer_sieve
/tmp/w85_block_peer_sieve > /tmp/block_peer_inventory.tsv
g++ -O2 ../ge100/direct_gcd.cpp -lgmpxx -lgmp -o /tmp/w85_peer_gcd
/tmp/w85_peer_gcd 10137600 > /tmp/block_peer_gcd.tsv
python3 -B -O block_peer.py --inventory /tmp/block_peer_inventory.tsv --independent ../blocks/independent.json --gcd /tmp/block_peer_gcd.tsv --out /tmp/block_peer.json
```

No default-branch merge or issue closure follows from this independent screen.
