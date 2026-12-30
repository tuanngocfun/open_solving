# Independent replay: middle 15 new Wave 90 certificates

Scope: sorted by period, IDs 16–30 of `w90_new45_certificates.json`. All 15 passed a fresh exact full-power GCD and independently recomputed modular-power GCD. Forward computation used GMP's generic `mpz_powm_ui`; reverse half used an independently implemented LSB-first binary exponentiation with Mersenne low/high folding modulo (2^L-1). The two overlapping outputs were compared for equality before deduplication. No floating-point arithmetic.

Independent Python verifier also checked:
- 1,860 known prime incidences by deterministic trial division, exact joint multiplicative order by reducing divisors of (gcd(L,p-1)), maximal valuations, product conservation and GCD hash.
- Nine residual prime incidences by full deterministic trial division of each small bin: exact orders, valuations, cutoff and products. For each residual bin, checked the first admissible point in the reference progression and both inequalities for maximum capacity; thus no reliance on claimed cap alone.
- Coprime moduli dividing the period, primitive stripe directions, exact selected prime divisibility and equality up to a unit multiple. Every selected event removed globally once.
- 41 distinct local torus cases exhaustively checked over all excluded stripe-label sets and all event cosets; exact bound factors and tail recomputed with Fraction.
- All 15 totals equal the submitted fractions and are strictly below 1. Worst (1956427/1965600) at (L=10483200).

Files: `replay_b_gcd.tsv` contains fresh complete dual GCD integers (hex). `replay_b.json` contains per-ID results. The independent verifier has explicit fail-closed PENDING for any missing live GCD record, not automatic promotion. The full proof relies on the finite-period model only.

To replay, compile `replay_b_gmp.cpp` and `replay_b_mersenne.cpp` with `g++ -O3 -std=c++17 ... -lgmpxx -lgmp`. Both accept whitespace-separated period IDs on stdin and emit period/direct/modular hex on stdout. For middle sorted IDs:

```sh
python3 -c 'import json; print(*[r["L"] for r in sorted(json.load(open("w90_new45_certificates.json"))["rows"],key=lambda r:r["L"])[15:30]],sep="\n")' > ids.txt
./replay_b_gmp <ids.txt >fresh.tsv
python3 replay_b.py . fresh.tsv replay_b_reproduced.json
```

The generic producer is sufficient (both routes); splitting forward/reverse merely reduces wall time, and `replay_b_merge.py` checks overlapping IDs before joining outputs.
