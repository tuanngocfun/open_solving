# Independent GE100 public-triage check

**PASS for additive screening; HOLD Issue #3.** Compiled the published W79 C++ census source from the pinned checkout; replayed the same 557 public GE100 IDs, using a separately written parser/aggregator. Independently certified every returned prime by trial division through its integer square root, computed each exact joint order from the LCM of separate SymPy `n_order(2,p)` and `n_order(3,p)`, checked e divides L, rejected duplicate (L,p), and aggregated exact Fraction values. Actual exit 0: 10,157 distinct prime orders and 49,240 occurrences; regenerated census SHA-256 fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d. This matches the independent provenance agent's digest and all aggregate extrema exactly.

| Shard | Known mass >= 1 | Occurrences | Min |
|---|---:|---:|---:|
| S17 | 183/183 | 16047 | 47893/47892 |
| S18 | 182/182 | 16039 | 5258677/5257800 |
| S19 | 192/192 | 17154 | 2733779/2733120 |

For every returned p, verified e divides L implies p divides gcd(2^L−1,3^L−1). Hence the known-prime sum is a lower bound for the sum over all eligible prime divisors, whether or not the census finds every eligible prime ≤22M. Additional distinct eligible primes contribute nonnegative reciprocal order, so none of these 557 periods can ever pass the *unchanged* sufficient criterion sum <1 solely by discovering more primes. This does not preclude tighter overlap or weighted measures; nor does mass >=1 prove existence of an actual cover. The known sum cannot automatically be used as the cost for a restricted subset of primes chosen under a different model. No private queues, historical provenance, or global closure claims.

Reproduce with:
```sh
B="$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes"
g++ -std=c++17 -O3 "$B/wave79/review/finite/census_known_orders.cpp" -o /tmp/ge100_peer_census
python3 -B ge100_peer.py "$REPO" /tmp/ge100_peer_census
```
The output is ge100_peer.json. This is an independent verification of the returned census and aggregation, not an independently implemented exhaustive sieve.
