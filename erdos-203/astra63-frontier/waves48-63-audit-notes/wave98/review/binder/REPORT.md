# W98 binder peer review

**Scoped mathematical PASS, general receipt/typed API HOLD.** The new complete-pool authentication fixes the earlier wrong-subproblem issue for canonical integer periods and points. It recomputes exact GCD and checks the complete prime-factor product, then rebuilds the point clauses, mapping and exact DIMACS before proof replay.

Independent `binder_peer.py` uses modular GCD (not incoming full exponent GCD), a sieve to 400,000 to divide and certify every prime factor, repeated modular multiplication for orders, Fermat inversion for residues, independent canonical primary variables and point clauses, independently rebuilt pairwise clauses, and ownership checks across all auxiliary variables. For 7 periods it matched every record and density; 122 CNF builds matched exact point clauses, mappings and DIMACS formatting, including 17,409 vars / 43,643 clauses and 17,018 vars / 42,664 clauses at random 500-point samples of L=55,440 and 65,520, respectively, commander4. These sizes are sample-specific, not uniform upper bounds. Sixty small finite-pool certificate decisions across six encodings and ten point sets matched an exact independent reachable-coverage-mask oracle and each incoming Python proof verifier. No assertion failures.

| L | Primes | G bits | Sum of reciprocal joint orders |
|---|---:|---:|---:|
| 6 | 1 | 3 | 1/6 |
| 12 | 3 | 9 | 1/2 |
| 24 | 3 | 9 | 1/2 |
| 36 | 6 | 25 | 11/18 |
| 48 | 5 | 20 | 7/12 |
| 55,440 | 55 | 489 | 21493/18480 |
| 65,520 | 56 | 506 | 4519/4095 |

Large-period sums exceed 1, not exclusions. Small-set SAT/UNSAT applies to specified finite point sets, not arbitrary periods.

## Remaining obligations
- Valid empty-pool periods 1, 2, 3, 5, 7 have exact GCD 1; incoming arithmetic rejects because modular power mod 1 is 0, not 1. State supported nonempty-pool scope or fix residue check against 1 mod G and handle empty pool.
- Arithmetic uses exact full GCD; its advertised second GCD route merely checks divisibility, not independently computes maximality. This review independently used modular GCD and exact factorization for seven periods.
- General receipt validates canonical source CNF and proof, not every advertised metadata field. On an otherwise valid L=12 certificate, a separate local mathematical consistency check confirmed PASS when schema, claimed prime list, gcd bit length/digest, variable counts, clause count or auxiliary namespace were inconsistent with regenerated data. It also treats noninteger period 12.5 as integer 12. The certified theorem is only for integer-normalized canonical instance; never infer claim for reported noninteger period. Require strict integer JSON types, exact schema, and equality of all semantic receipt metadata to regeneration (and bounded unsupported input handling). No evidence of an incorrect UNSAT decision for an actual canonical integer instance.
- Generic factoring is trial division, not demonstrated scalable beyond known periods. C++ checker is optional in API and thus dual-checker assurance requires explicit caller setup. No production gate or historical provenance closure implied.

Reproduce after extraction: `W98_SOURCE=/path/to/incoming python -B binder_peer.py` (stdlib, unchanged incoming files).
