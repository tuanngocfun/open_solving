# Wave 96 Exp4: exact finite prime/order receipt audit

**Scoped arithmetic PASS. General certification HOLD.**

Stock optimized selftest reproduced six checks, including all four mathematical negative controls. Independent implementation in `exp4_oracle.py` does not call the subject's factorization or order algorithm: it computes Euclidean GCD via modular reduction; independently sieves all primes through 1,000,000 and strips valuations until the remaining integer is exactly one; independently enumerates the multiplication cycles for 2 and 3 modulo each prime. Product reconstructs the full GCD, each joint order divides the period. Every exported arithmetic field and the table digest match exactly.

| L | GCD bits | Distinct primes | Max prime | Max valuation | Sum 1/(p−1) | Sum 1/joint order |
|---:|---:|---:|---:|---:|---:|---:|
| 55440 | 489 | 55 | 332641 | 2 | 281857/266112 | 21493/18480 |
| 65520 | 506 | 56 | 131041 | 2 | 230569/224640 | 4519/4095 |

Prime-record digest (sorted keys, compact JSON, ordered by increasing prime):
- 55440: `609ed2b61fcc4a6298cc12381645b13a5c20861666e1960aa0bce2d9606ee1bb`
- 65520: `09e4d23ec20a1724bfee7b98659b83fc062eda589ddde4d2a54664df9c27140e`

## Why this is not a covering certificate

For an admissible prime p, the homomorphism (a,b) ↦ 2^a 3^b mod p on the period-L product grid has image order d=lcm(ord_p(2),ord_p(3)). Each nonempty fiber has fraction 1/d of the grid. Hence the sum of these fractions over eligible distinct primes is a union-bound upper bound on the possible fraction of points covered by one class per prime. A sum less than one implies impossibility under this finite model; a sum exceeding one leaves the question indeterminate because of overlaps and constraints. The two joint sums exceed one. The exact enumeration eliminates ambiguity about candidate primes but must be connected to a sound SAT/CRT representation, one residue per prime, with independent proof of semantic equivalence and a verified satisfying assignment or UNSAT certificate. The present label `receipt_only` and `covers_all_residues_certified: false` are correct. No new exclusion or global proof.

## Receipt-integrity boundary

`verify_receipt` recomputes and checks the mathematical prime records, valuations, orders, and exact sums, but does not check the redundant exported `gcd_bit_length`, `primes` list, or `table_sha256` against those records. Independent local ordinary consistency checks set each of those three fields inconsistently and the verifier still accepted it for both periods. Therefore a downstream SAT consumer must exclusively use validated `prime_records`, recompute the digest and redundant fields, and validate schema strictly before consuming an external receipt. The arithmetic result itself is not invalidated. The public CLI merely exports fresh receipts or runs selftests, not an external receipt verification command.

**Priority:** fix exact metadata binding as part of the authenticated SAT input builder. The factorization/order work is useful foundation rather than evidence to close the original open issues.

Replay: `python -BO exp4_oracle.py PATH_TO_W96_INPUT` (receipt `exp4_oracle.log`).
