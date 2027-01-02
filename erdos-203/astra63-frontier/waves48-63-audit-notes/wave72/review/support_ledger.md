# Wave 72 support-ledger recovery pilot

**Decision: scoped recovery; Issue #4 remains open.**

The public pinned W65 derived generator `wave65/review/derived-h3/certify_beta11_h3_all_minors.py` (SHA-256 `69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd`) already populates `all_bad_primes` inside `analyze_h3_factor_z`. It then loops through `roots_mod_p` and returns only nonempty tested-root lists and aggregate counts. Thus the missing-incidence ledger can be recovered without the private W62 queue or a new number-theory method. Use the pinned derived generator, not the original lacking the recovered Row 32 factor pair.

The accompanying `support/recover_h3_support.py` is a minimal source-digest-pinned instrumentation of that generator. It preserves the original arithmetic and records (i) every support-producing integer, (ii) the exact valuation of each reported factor and residual, including the initial R4 partial factorization, and (iii) each candidate prime and its admissible roots (empty lists included). It compares row counts, maxima and root counts with pinned historical summary. It is a provenance reconstruction, not an independent derivation of all polynomial resultant and branch-union lemmas.

Actual pilot ran rows 1–8 under `python -B -O` and succeeded. Results:

| row | candidates | zero admissible roots |
|---:|---:|---:|
| 1 | 8 | 4 |
| 2 | 9 | 5 |
| 3 | 10 | 3 |
| 4 | 9 | 3 |
| 5 | 8 | 5 |
| 6 | 10 | 5 |
| 7 | 11 | 6 |
| 8 | 11 | 5 |
| **total** | **76** | **36** |

Independent `support/check_support_subset.py`: all recorded exact products and maximal valuations, residuals, factor-union bijection and all 77 admissible root records against historical cache matched. All 36 distinct candidate prime moduli in these eight rows are <2^64 and passed deterministic seven-base MR64. The 36 zero-root incidences are a subset of 251 previously unenumerated; at the arithmetic/provenance scope, 215 omitted incidences remain after this pilot (the three previously known absent maxima are in rows 43, 44, 46, disjoint). No claim of global elimination or new periods.

Next: parallelize rows 9–48; keep every support-producing integer with its exact prime-power decomposition, separate R4 partial residual and W5/W6 pruning constraints, certify larger moduli by Pocklington/ECPP instead of trusting SymPy's >64-bit probable-prime predicate, and add independent polynomial root-completeness check via gcd with (m^q-m), explicitly classifying excluded slopes 0,1,-1 and handling identically zero polynomials. A factor list alone does not certify the underlying algebraic necessary-support and global cofactor compatibility lemmas.
