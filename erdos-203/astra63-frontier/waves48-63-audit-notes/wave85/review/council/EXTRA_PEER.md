# Independent council confirmation of the additional W85 exclusion

**PASS (fixed pure finite period only).** For $L=10137600$, independently recomputed
$\gcd(2^L - 1, (3^L\bmod (2^L - 1)) - 1)$ using modular exponentiation rather than constructing the full power $3^L$.
The exact 1009-bit result matches the direct-power GMP result. It is equal to the product
of all 84 distinct prime powers in the independent inventory; thus there is no residual factor.
Trial factor checks and a separate reduction from $p-1$ verified all 84 minimal joint orders.

For each disjoint selected block, independently checked the order-$\ell$ characters of 2 and 3
on the $\ell$-primary quotient for every prime $\ell$ dividing a block order. Each quotient
has at most two cyclic factors and its character rows are linearly independent over
the finite field $\mathbb F_\ell$. Nakayama's generation criterion and CRT therefore give full Cartesian
surjectivity; the uniform measure on a common period pushes forward uniformly, so the exact
block savings are valid for arbitrary offsets. The union bound between disjoint blocks needs
no independence across blocks.

Exact mass $11090087/10137600$, saving $61663/653400$, net $66880283/66908160<1$.
The strictly positive margin is $27877/66908160$. This period is distinct from all 25 prior
IDs, 10 submitted W85 IDs and 3 newly promoted IDs; cumulative 39/557, 518 not covered by this
ledger. It belongs to the 102 known-only screen set; now its independent full GCD upgrades that
one screen only. No general theorem or historical-shard certification is implied.

Replay from this directory with the adjacent W85 review files:

```sh
g++ -O2 promotion_modular_gcd.cpp -lgmpxx -lgmp -o /tmp/w85_extra_mod_gcd
/tmp/w85_extra_mod_gcd 10137600 > extra_modular_gcd.tsv
python3 -B -O extra_peer.py --council . --live ../live --out extra_peer.json
```

Keep PR #2 HOLD and Issues #3/#4 open.
