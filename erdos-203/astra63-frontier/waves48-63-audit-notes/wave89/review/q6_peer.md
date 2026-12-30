# Independent Q6 witness audit

The submitted W89 T01 contains literal witness rows but does not recompute their GCDs or conditional CRT bounds. This separate check recomputes rather than trusting flags. It reads the independent pinned GE100 census, verifies its complete SHA-256, and independently reruns both GMP GCD algorithms from the pinned W85 sources. It verifies trial primality, exact joint orders by prime divisor stripping, positive valuations, all factors against the full GCD, and ascending divisor residual bins with AP caps.

For the two coprime prime moduli 2 and 3, each row with order divisible by q projects onto a primitive line in the corresponding finite field. For selected distinct primes occupying at most k parallel strips, avoid all selected strips, leaving at least q-k. Their events vanish. A remaining line with a parallel normal can have relative conditional mass at most q/(q-k) times its uniform mass; transversal lines or q-coprime orders retain the uniform mass. The product of these factors bounds two-modulus conditional mass by CRT for each row. The exact retained fraction is summed after removing the selected primes; residual bins are conservatively scaled whenever q divides the bin order. The minimum conditional union mass is bounded by the resulting average. Thus a total below one establishes a non-covering result for the fixed-period pure family. It does not imply a global result.

The checker chooses disjoint strip-removal indices by exact exhaustive combinations in the first direction and greatest weighted contributions of the second direction excluding already selected indices. Results are in q6_peer.json and exact GCD TSVs; source hexadecimal digest format has no 0x prefix.

## Replay

Use pinned checkout `a188d1a`, set REPO to its directory and compile the W84 census and W85 direct/modular producers, as in the prior replay documents. Enumerate all 557 IDs from `wave86/review/cohort_reconciliation.json` field population, using cutoff 22000000. Compare full output SHA-256 to fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d.

Compile both GMP programs `wave85/review/promoted/direct_gcd.cpp` and `wave85/review/council/promotion_modular_gcd.cpp` with `g++ -O3 -lgmpxx -lgmp`, then run each for the 12 candidate IDs recorded in the two equivalent TSVs. Use fresh output paths. Execute:

```sh
python3 -B -O q6_peer.py --census <full_census.tsv> --direct q6_peer_direct.tsv --modular q6_peer_mod.tsv --source ../source/w89_t01_ge100_certified_213.py --out <fresh.json>
```

Only the rows having actual GMP evidence in the TSV files are verified here. No other W89 claimed IDs are implicitly promoted.
