# W91 prior22 independent modular replay

Three workers computed each G = gcd(2^L−1, 3^L−1) by left-to-right binary powering, reducing the running residue by replacing high L-bit overflow with its unshifted value (2^L ≡ 1). The representative 2^L−1 for zero is harmless. This implementation shares GMP but not the direct-power or powmod code path. The fold follows the W90 replay_a_mersenne idea.

Run from review, with gmpy2 installed and realgcd.tsv and direction.json generated separately:

    python -BO mods.py
    python -BO mods_check.py PATH_TO_W90_CENSUS_TSV

Use the W90 provenance_census.cpp output (49,240 lines; SHA-256 pinned in the checker). mods.tsv has decimal L and hex G; mods_residual.tsv reports stripped counts and decimal residual factorizations. The checker rejects repeated or missing periods, validates trial primality, joint orders by removing prime divisors from L, and valuations by testing powers at the claimed exponent and the next. Each G reconstructed from census and residual powers with no missing factor. Across 22 rows there are 1,693 known prime incidences and seven residual primes of multiplicity one over six rows; sixteen residuals equal 1. This is arithmetic evidence only; it does not test stripe choices, coverage, or global claims.
All 22 G values, known triples, residuals and exact order-bin products matched direction.json. The cross-route check also requires realgcd.tsv.
All 22 G values also matched realgcd.tsv byte-for-byte.
