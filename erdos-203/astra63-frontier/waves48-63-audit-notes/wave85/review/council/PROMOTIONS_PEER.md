# Independent peer audit: three block promotions

**PASS**, limited to fixed pure finite periods and one congruence coset per distinct prime. This audit uses the independently recomputed full GCD from the promotions investigation, and repeats the GCD through modular exponentiation as a separate algorithm.

The identity used in `promotion_modular_gcd.cpp` is

$$G(L)=\gcd(2^L-1, (3^L\bmod(2^L-1))-1).$$

This computes the identical full integer GCD without constructing the full power of 3. The Python review independently checks deterministic trial primality and minimal joint orders of every factor of G, exact factor product, exact AP cap arithmetic, distinctness of the period IDs, all 21 Cartesian group cardinalities via breadth-first subgroup enumeration, exact sums of disjoint-block savings, and strictly subunit total bounds.

| L | Known primes | Residual factors (prime, minimal joint order) | Strict bound |
|---:|---:|---|---|
| 10339560 | 70 | (41358241, 2584890), (31018681, 5169780) | 311760401/324957600 |
| 10173240 | 62 | (30519721, 2543310) | 238728137/248679200 |
| 10852380 | 109 | None; residual = 1 | 13899691/14469840 |

All residual factors are prime by deterministic trial division, not probable-prime tests. This is stronger than the AP cap required by the promoted certificates: each bin has capacity exactly one and the true residual factorization is independently determined. Exact multiplication, including known valuations, reproduces the GCD, so no additional charge is omitted. For each disjoint group, direct enumeration of the image of generators 2 and 3 in the finite product group shows full image cardinality equal to the product of all joint orders. Uniformity of a finite group homomorphism's fibers gives the exact union mass; disjoint blocks and remaining singleton charges combine by the union bound. No cross-block independence is asserted or needed.

All three new period IDs are in the public census and disjoint from the 25 W84 certified IDs and 10 W85 batch IDs. Cumulative **38/557** distinct verified pure finite-period exclusions; 519 outside this verified subset. This is not an update to the historical census without independently verified joins.

## Replay (from review/council)

```sh
g++ -O3 promotion_modular_gcd.cpp -lgmpxx -lgmp -o /tmp/promotion_modular_gcd
/tmp/promotion_modular_gcd 10339560 10173240 10852380 > promotion_modular_gcd.tsv
python3 -B -O promotion_peer.py --repo CHECKOUT \
  --promoted ../promoted/independent.json --new ../ge100/independent.json \
  --gcd promotion_modular_gcd.tsv --out promotion_peer.json
```

**Governance:** PR #2 HOLD, Issues #3/#4 OPEN, no claim of a global Erdős #203 solution.
