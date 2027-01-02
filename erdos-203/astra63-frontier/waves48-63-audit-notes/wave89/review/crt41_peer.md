# Independent reconstruction of four claimed CRT-B periods

The archive provides IDs but not complete CRT-B witness records for these periods. We reconstruct them with a different valid conditional finite-period proof, searching coprime modulus families (2,3), (3,5), and (3,4,5) and choosing their minimum conservative bound, all four attaining the latter. This does not replay the original CRT-B bound.

Both full direct-power and modular GMP GCD routes exactly match. Direct route fresh Eratosthenes strips every known prime through 22M. Every known prime, exact joint order, valuation and multiplicative reconstruction is checked. Residual factors are bounded by disjoint ascending exact-order bins (all residual primes exceed 22M, hence exceed L), using the conservative AP count. The prime-power conditional inequality and proof are given in q60_peer.md; in particular gcd(e,q) is used and not solely q|e. No probabilistic primality evidence.

| L | Known | Residual tail | Total |
|---:|---:|---:|---:|
| 10024560 | 9700655/12029472 | 1/286416 | 9700697/12029472 |
| 10145520 | 23561437/30436560 | 0 | 23561437/30436560 |
| 10155600 | 3793919/5077800 | 0 | 3793919/5077800 |
| 10256400 | 2684551/3326400 | 1/17094 | 99335587/123076800 |

Normal rows (1,2),(1,3),(1,3), moduli 3,4,5. Strip counts (1,1,3) except L=10155600 counts (1,1,4). Exact selected IDs, gcd, factors, bins and rational arithmetic in the accompanying JSON. All totals strictly below one.

Replay with REPO the pinned a188d1a checkout and B the repo's erdos-203/astra63-frontier/waves48-63-audit-notes:
```sh
g++ -O3 "$B/wave86/review/direction_extra_a_gcd.cpp" -lgmpxx -lgmp -o direct
g++ -O3 "$B/wave85/review/council/promotion_modular_gcd.cpp" -lgmpxx -lgmp -o modular
./direct 10024560 10145520 10155600 10256400 > direct.tsv
./modular 10024560 10145520 10155600 10256400 > modular.tsv
python3 -B -O crt41_peer.py --repo "$REPO" --direct direct.tsv --modular modular.tsv --out checked.json
```

Four valid distinct scoped finite-period exclusions; no general theorem, no additional claim about other 37 CRT-B IDs.
