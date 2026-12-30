# W90 independent certificate replay: first 15 sorted IDs

The original verifier only compares supplied GCD values. It does not calculate maximal common divisibility from both powers. Its dual-route boolean can be true given just one companion TSV value. Its residual bin check verifies that the product of the first declared c residue-class candidates is at most the bin, but does not establish that c is an upper bound, verify cutoff stripping or classify primes by their exact joint order. It does not establish pairwise coprimality of moduli or that moduli divide L. A green original replay therefore does not independently certify its rows.

Independent replay:
- Reconstruct both full powers with GMP and compute their ordinary GCD.
- Independently calculate 3^L modulo 2^L−1 by binary exponentiation and Mersenne reduction, which collapses high L-bit limbs into low limbs, and compute GCD from the residue. The generic GMP powm route was also spot-checked on the first two periods.
- Verify exact integer equality with the incoming certificate and both complete stored TSV values.
- Use independent trial division for known prime identities (1,346 incidences), recompute joint orders by descending prime-factor stripping, verify exact valuations and full product.
- Factor each residual bin directly: 13 residual prime incidences, all proven prime by trial division, greater than 22 million, complete with exact joint order d and valuation. Reconstruct the full residual and check that each maximal AP product fits and the next does not. This establishes no omitted small prime factors for these rows.
- Check moduli divide L, pairwise coprimality, primitive stripe normals, selected-prime counts and actual local projected direction via independent cyclic generator search. Selected events are subtracted exactly once. Recompute the exact rational mass using determinant inflation and conservatively bounded residual bins, including partial modulo-4 projections.

All 15 exact rational bounds match the incoming values, highest 470207/589248 for L=10311840.

Final status and precise row results: replay_a.json. This is scoped finite-period exclusion only; not historical provenance recovery, nor a global proof.

Reproduction from an extracted source directory:
```sh
g++ -std=c++17 -O3 replay_a_mersenne.cpp -lgmp -o ./replay_a_mersenne
./replay_a_mersenne < replay_a_ids.txt > replay_a_mersenne.tsv
python3 -B -O replay_a.py --source /path/to/source --out-dir .
python3 -B -O replay_a_finish.py --source /path/to/source --out-dir .
```
