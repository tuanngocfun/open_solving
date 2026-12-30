# Wave 90 independent certificate replay, sorted rows 31–45

This check is restricted to the supplied finite-period covering model, not a proof of the open problem.

The independent C++ GMP producer computes the full integer powers and their GCD, computes the modular power by binary exponentiation with reduction modulo $2^L-1$, and checks equality. Its Eratosthenes sieve strips all primes through 22,000,000 with exact multiplicity. For the first two rows of the original fresh run, the modular route used GMP's `mpz_powm_ui`; the remaining rows used Mersenne bit folding (independently recomputed modular powers). The checked-in portable source uses bit folding throughout for reproducibility.

The Python verifier independently computes each minimal joint order from $\gcd(L,p-1)$, verifies valuations, enforces full conservation, and reconstructs every residual bin by increasing exact-order divisors. For each bin it enforces the largest number of distinct admissible progression terms whose product fits the bin; this is an upper bound on the number of residual primes, not an exact factorization claim. It verifies selected primitive stripe normals and the pairwise coprime CRT conditions, then recomputes the known and residual rational contributions. It also checks the local conditional inflation against the full torus occupancy for each event and each attainable affine label.

Run, with all source and output arguments relative to the chosen working directory:

```sh
g++ -O3 replay_c_gmp.cpp -lgmpxx -lgmp -o replay_c_gmp
L_VALUES="$(python3 -c 'import json; print(" ".join(str(r["L"]) for r in sorted(json.load(open("w90_new45_certificates.json"))["rows"],key=lambda r:r["L"])[30:]))')"
./replay_c_gmp $L_VALUES > replay_c_gmp.tsv
python3 replay_c_verify.py --cert w90_new45_certificates.json --gmp replay_c_gmp.tsv --out replay_c.json
```

All 15 target identities belong to the W89 outside-screen cohort's 33 unresolved rows. All are disjoint from W89's 85 certified rows.
