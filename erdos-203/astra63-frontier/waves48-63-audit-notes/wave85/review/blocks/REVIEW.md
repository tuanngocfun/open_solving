# T02 independent audit — PASS (known-only scope)

The base is PR #2 head `3c8d5de9b4fe4302ebfb6fded8e3049ca567d705`. The original source T02 uses a rank criterion and heuristic disjoint-block packing. We independently verified the rank condition, source witnesses, and performed exact integer block packing. These are bounds on the union of **known** prime cosets (`p <= 22,000,000`) for one fixed period, not full exclusions unless the residual is independently covered by a valid certificate.

## Mathematical check

For a finite period $L$, write $e_p$ for the joint order of 2 and 3 modulo $p$, with $e_p\mid L$. For a block of distinct primes, let $H_p=\langle2,3\rangle$ and consider the homomorphism

$$
(\mathbb Z/L\mathbb Z)^2 \longrightarrow \prod_{p\in B} H_p,\quad (x,y)\mapsto (2^x3^y\bmod p)_{p\in B}.
$$

For a prime $\ell$ dividing any $e_p$, the corresponding primary component is a product of cyclic $\ell$-groups. A set of elements generates that finite abelian $\ell$-group iff its images generate its quotient modulo multiplication by $\ell$ (lift iteratively, or apply Nakayama). That quotient has one dimension per order divisible by $\ell$, so at most two are permitted. When there are two, their character rows must have nonzero determinant modulo $\ell$. The criterion for an arbitrary block is therefore equivalent to requiring pairwise full products and no prime dividing three orders. The source's pair-only gate would not suffice without the triple gcd check; for example orders 4, 6, 10 at primes 5, 7, 11 yield pairwise surjections but total image size 120 instead of 240.

Under surjection, the uniform measure gives independent uniform coordinates; the exact union mass for arbitrary allowed offsets within a block is $1-\prod_{p\in B}(1-1/e_p)$. Thus the saving relative to individual additive bounds is $\sum_{p\in B}1/e_p-1+\prod_{p\in B}(1-1/e_p)$. For disjoint groups, add these exact union masses and the leftover singleton masses by the union bound. No independence **between** blocks is required. No prime may occur in two blocks, and no unverified residual mass may be dropped.

## Independent execution

- Rebuilt the pinned W84 census producer, obtained SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`, 49,240 incidences; recovered the disjoint 557 target IDs and the prior 25.
- Independent direct order-$\ell$ characters use $2^{e_p/\ell}$ and $3^{e_p/\ell}$ in the order-$\ell$ subgroup, avoiding the source's full joint-order generator/discrete-log procedure. Both equal the identity only if the proposed joint order is not minimal (assuming the stated order divides $e_p$).
- Exact integer-weight DP independently partitions 532 remaining targets into 286 positive greedy-known and 246 nonpositive after exact top-16 pairs; no further flips in the latter pair step.
- Counted 23,515 triples across 246 targets and 7,398 quads across 152 targets; exact pack improves all 246 over their exact top-16 pair-only bound.
- Verified all 101 source flip records against the rebuilt census: unique period ID, shard, exact mass, witness prime/order membership, no overlap, independent rank, exact saving and strict rational bound.
- Trial primality and exact modular order minimality independently tested for every distinct source and exact-pack witness prime/order pair; see `witness_orders.json`.
- Cross-checked 117 small-block images by full enumeration (41 pairs, 48 triples, 28 quads); 12 cases show pairwise surjection but non-surjective whole block. Generator-BFS additionally enumerated the full triple [5,7,23] and full quad [5,7,23,71] (264 and 9,240 image elements), with exact union at three distinct offset patterns. Savings respectively 5/66 and 37/420.
- Unlike source greedy/local-swap packing, exact DP considers every disjoint set of eligible blocks of orders 2–4 on these top-16 primes. It pivots on the earliest still available vertex, recursively choosing either its removal (singleton) or any fully available block whose least index is that vertex. Integer-scaled weights make all comparisons exact. This exhausts each feasible set, not merely a local optimum.

## New result: 102 known-only flips

All source 101 are included; one more target is identified by exact packing: S17 period **10137600**, known-only net **66880283/66908160**, margin **27877/66908160**. The exact witness is in `independent.json`; its unique four-prime block is [5,7,23,601] (orders [4,6,11,75], saving 269/3300), followed by six disjoint pair blocks. This is an additional screening candidate only, with a tight residual budget. No new full GCD is claimed in this track.

The source top-24 matching is a heuristic for large components and may not be optimal. Its count named `top24_non_optimal_heuristic_components` is incremented per target, not per graph component; this terminology should be improved. No optimality claim is used for the source top-24 matches. Source 101 does not mean 101 exact full exclusions.

### Replay

```sh
python3 -B -O independent_blocks.py --repo CHECKOUT --out independent.json --live LIVE_DIR/w85_t02_live.json
python3 -B -O block_math_checks.py > block_math_checks.json
python3 -B -O witness_orders.py --independent independent.json --live LIVE_DIR/w85_t02_live.json > witness_orders.json
```

The first replay requires a checkout pinned at the stated W84 head and the actual T02 live result. The census producer is inherited and verified by exact digest; this investigator independently implements the downstream rank/packing computation. The work does not discharge Issue #3 or #4 and is consistent with a HOLD verdict.
