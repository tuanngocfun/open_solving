# Independent four additional CRT certificates

Targets 10034640, 10054800, 10085040, 10098000 are in the supplied Wave 89 CRT-B Batch 1. We reran the full direct GMP GCD with Eratosthenes stripping through 22M, then compared the independent modular GMP GCD. Every G value agrees exactly. The two routes execute different arithmetic. Exact known prime and joint-order/valuation checks, product reconstruction, and ascending order-bin/AP caps use the pinned Wave 86 independent witness helper. A separate fresh sieve using the pinned census C++ independently matches all 487 (L,p,e) incidences (371 distinct primes). Two residuals are 1, two are nontrivial.

The independent checker searches CRT moduli (2,3), (3,5), (3,4,5); --two-only restricts to first two. Each selected prime is entirely absent from the remaining strips; if g=gcd(e,q) and m is its primitive equation normal mod g, the upper bound on conditional-event inflation after k excluded strips in normal n is min(gcd(g,det(n,m)),q/(q-k)). Residual bins use min(g,q/(q-k)) without known normal. Since moduli pairwise coprime and divide L, the local inflation bounds multiply by CRT. This handles partial q=4 projection (g=2), and exact rational sums apply to fixed-period pure coverings. Full proof as in q60_peer.md.

| L | exact best Q=15 total | exact best Q=60 total | Q60 tail |
|---:|---:|---:|---:|
|10034640|3080879/3344880|14698169/20069280|0|
|10054800|9000413/10054800|766649/1077300|1/15960|
|10085040|764593/840420|4852789/6723360|1/168084|
|10098000|11048233/12117600|10820957/15147000|0|

All eight exact bounds are strictly less than 1. The artifact certifies only these four IDs, not the rest of W89. See both JSONs for selected primes, exact factorizations and residual bins. Q60 is stronger than Q15 on this set.

Replay with pinned a188d1a checkout as REPO:
```sh
B="$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes"
g++ -O3 "$B/wave86/review/direction_extra_a_gcd.cpp" -lgmpxx -lgmp -o direct
g++ -O3 "$B/wave85/review/council/promotion_modular_gcd.cpp" -lgmpxx -lgmp -o modular
g++ -O3 "$B/wave84/review/ge100/ge100_census.cpp" -o census
./direct 10034640 10054800 10085040 10098000 > direct.tsv
./modular 10034640 10054800 10085040 10098000 > modular.tsv
./census 22000000 10034640 10054800 10085040 10098000 > census.tsv
python3 -B -O crt_b_peer.py --repo "$REPO" --direct direct.tsv --modular modular.tsv --out checked.json
python3 -B -O crt_b_peer.py --two-only --repo "$REPO" --direct direct.tsv --modular modular.tsv --out checked_two.json
```
