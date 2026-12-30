# Independently certify four unpublished cases from prior-95 claims

These four distinct periods are the smallest IDs in prior-95 minus the pinned Wave 86 certified 57, and are disjoint from the W89 claimed new 118. This recovers numerical exclusions, not original W87/88 provenance.

Fresh independent GMP direct full-power route (including Eratosthenes known-prime stripping through 22M) and modular route agree. Fresh pinned GE100 census on just these four targets exactly agrees with the 268 known prime incidences and exact joint orders reconstructed independently. Exact valuations and GCD product reconstruction checked; residual partition and conservative AP caps handle remaining unknown factors. Conditional strip bound uses the proof documented in q60_peer.md, in particular gcd(e,q) and the determinant-based multiplier for the composite modulus 4. Coprime moduli search over (2,3), (3,5) and (3,4,5) gives the latter minimum for all four.

| L | Known bound | Residual tail | Total |
|---:|---:|---:|---:|
| 10022400 | 5449601/10022400 | 0 | 5449601/10022400 |
| 10036800 | 16845877/30110400 | 0 | 16845877/30110400 |
| 10108560 | 259231/481360 | 0 | 259231/481360 |
| 10113840 | 8366819/15170760 | 1/1011384 | 4183417/7585380 |

All four strict below one. Witnesses in prior_recover.json, raw GMP and census outputs alongside. Replay with B the pinned review tree base and REPO the pinned checkout:

```sh
g++ -O3 "$B/wave86/review/direction_extra_a_gcd.cpp" -lgmpxx -lgmp -o direct
g++ -O3 "$B/wave85/review/council/promotion_modular_gcd.cpp" -lgmpxx -lgmp -o modular
g++ -O3 "$B/wave84/review/ge100/ge100_census.cpp" -o census
./direct 10022400 10036800 10108560 10113840 > direct.tsv
./modular 10022400 10036800 10108560 10113840 > modular.tsv
./census 22000000 10022400 10036800 10108560 10113840 > census.tsv
python3 -B -O prior_recover.py --repo "$REPO" --direct direct.tsv --modular modular.tsv --out checked.json
```

Only four scoped pure finite-period exclusions, no historical input recovery or general theorem.
