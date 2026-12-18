# Erdős #203: structural obstructions for the cube hybrid family

**Latest result:** see [FRONTIER_REPORT.md](FRONTIER_REPORT.md) for the strengthened 326-prime rank, exact audit tests and LP limitations. See also [the separate unrestricted 1,346/1,715 certificate](mod36/README.md). This README retains the historical Cube-61 inputs.

## Result and scope

Consider finite standard polynomial-coset hybrid covers with cube multiplier and with all covering primes of index at most two, where the index is (p-1)/e and e is the joint order of 2 and 3. Call a row **extra** if its index is two and its joint order is even. The following are simultaneous necessary conditions, not counts to add:

| Largest prime factor of the joint order is greater than | Number of distinct extra primes required |
|---:|---:|
| 31 | 163 |
| 37 | 122 |
| 41 | 74 |
| 43 | 45 |
| 47 | 33 |
| 53 | 16 |
| 59 | 7 |
| 61 | 2 |

In particular at least 163 such primes have an order factor at least 37, and at least two have an order factor at least 67. Old-family rows remain unrestricted; individual order and row-count cutoffs do not apply to the theorem. This is not a resolution of Erdős #203 or a proof that every index-at-most-two hybrid fails. It has not been submitted or externally reviewed.

## Reproduction

Use Bash, G++ with C++17 and 128-bit integers, Node.js, and Python 3.10+. The largest replay uses a byte sieve of about 256 MB. Each stage is run sequentially.

- Check the included fixed-point logs using python3 -B check_deep_ledger.py and python3 -B check_combined_rank_adaptive.py.
- Recompute the entire package and compare regenerated logs using `bash replay.sh`.
- Faster frontier-only run against the included old finite-stage logs: `FRONTIER_ONLY=1 bash replay.sh`. Both routes use only temporary working files.
- Dependencies inherited from the project: [odd-index-two certificate](https://github.com/tuanngocfun/open_solving/tree/13c5121640b8c70d084457a81f96539b05deb54c/erdos-203/astra63-frontier/odd-index-two), the [cube-40 tightening and starting budget](https://github.com/tuanngocfun/open_solving/blob/6d9812ff5674e0a3b10381387673106a1f8aeaec/erdos-203/astra63-frontier/even-index-two/check_cube40.py), and the preceding eight-anchor base replay (reproduced by check_cube_anchors.py from the cube pilot). The older claim is used as a breakdown of old charges, not as evidence that the enlarged family is excluded.

## Proof accounting

1. Construct the finite CRT space from the actual cover. For a chosen cutoff Q, include old rows at every stage and include extra rows only if their largest order factor is at most Q. Leave the remaining extra rows outside every distortion kernel. The new kernels preserve the earlier marginal laws and the same pointwise density caps under the same references. Pay the enlarged base union once. Old-old charge bounds apply under the new kernels because they used the reference caps and the base/anchor geometry, not the identity of the kernels; complementing the enlarged anchor union only shrinks the region to be charged.
2. Recover old-only slack in the purely analytic stages 503–997 (the old raw and live tables are empty there) and after 997. If a pair has a constraint at 3, retain the deeper saturated equation; on the punctured base this costs at most 3/4 of its old max-depth cap. If the two present 2-directions differ, keep the existing transverse bound unchanged. Otherwise retain the stronger 2-equation and use the precharged 5 or 17 anchor, giving factor 3/4 or 15/16 respectively. CRT justifies the product of those factors. Recompute the maximum over all 36,864 unit shifts after applying the new nonnegative base; never subtract a gain measured only at the former maximizer. Exact recovered credit: 280297286300883/10^16. The q>=503 old-only window is disjoint from the signed table complements and finite-only savings.
3. For each stage q<=Q, price only additional pairs: twice old–extra and once extra–extra. Genuine rows with both orders in the finite table use projected geometry. The exterior uses a typed max-power Euler majorant, with the verified 45/64 cube/anchor multiplier against its original max-depth 2,3 denominator (not against a transverse denominator). Current q powers remain separate. For q>7 the conditional 71 correction is bounded by inflating only preceding 7-support. The fixed-point complement is full minus invalid columns plus their double subtraction correction, minus genuine/genuine coarse charges. All signs receive directed rounding. Order e+1 and 2e+1 may both be prime for the same e; preserve both tags. The overflow regression witness e=54,835,404, p=109,670,809 is explicitly checked in both finite and analytic q=31 replays. IEEE-754 integer products alone give a false rejection for this prime.
4. Pay each extra row above Q once by its marginal under the same final law. Use the cube 3/4 factor and the previously budgeted 5/17 anchors, with the additional already charged 13-anchor cut for 1129 and 1489. For the latter two, the diagonal saturated condition at 3 implies the 13-anchor's depth-one 3-condition, and the 2-conditions are transverse. Thus the single-row off-anchor factor is 3/4 instead of 15/16, not their product. The old growth envelope 1/(16 n^(3/4)), e=12n, accounts for all above-table competitors. If the largest k individual caps still fit strictly inside the reserve, a cover needs at least k+1 such rows.

Exact Q=31 reserve before outside rows: 79863384369211693135171/2834352000000000000000000. Exact Q=61 reserve before outside rows: 2766551232800473339363/2834352000000000000000000. The rank replay uses the actual ledger from the saved logs, not independent rounded readouts.
