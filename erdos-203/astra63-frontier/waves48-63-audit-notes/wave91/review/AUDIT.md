# Incoming Wave 91 audit

Reviewed archive SHA-256: `e313aebc32ca257115485e96d9c65da80e9fe4e9a4d4e11877d8b4634257dfbc` (39,371 bytes). CRC and all 12 supplied file hashes matched. The original source is not redistributed here. Line references describe this specific bundle, not the Wave 90 checkout.

Nine Python self-tests exited successfully under optimized Python. The fresh verifier passed 8/8 with gmpy2 2.3.2 and 9/9 in fallback mode, which includes the missing-GMP control. The 18 bundled controls passed. These test counts are not certificate counts.

## Blockers and retest criteria

1. **Evidence gate.** Keep only the first entry in the peer validator's own sample checks and run without artifacts: it still returns ALL_5_GAPS_PASS. A nonexistent manifest prints usage with exit zero, distinct from a positive JSON verdict. Require the exact registered track/key pairs, rehash actual files and rejoin unique canonical IDs. Reject invocation errors. The gate checks W90 scalar counts, not a new batch.
2. **Provenance (#3).** Remove artifact_records from the sample, replace it with an empty array, or change the pinned head to all zeroes: each gives ok=true. Duplicate IDs do fail. Require anchored IDs, paths, labels and file bytes; derive intersections from rows. Still missing: original 65,145/10,163 reconciliation, raw chunks and CNT_E, including 678 S18 and 85 S19 records. No recovery is implied by the new arithmetic.
3. **Verifier scope.** The fresh CLI exposes self-tests and an AST audit, not a complete certificate pipeline. At L=12 a supplied modulus 5 gives the correct local answer 5 for either base, but the joint GCD is 455. Derive the companion modulus internally. Zero tail with a syntactically valid zero digest does not prove a witness exists. Require exact proof bytes and complete recomputation.
4. **H3 (#4).** [Direct construction](h3.md) and [independent count](council_h3.md) disprove both stated R1-B thresholds. Run `python3 -BO h3_test.py` and `python3 -BO council_h3.py`. At q=43 the 65 lines cover every point, with just 23 directions and no full pencil. This refutes the proposed affine use, not a projective theorem. Do not simply replace 66 by 65: all 44 lines through a point also cover if that pencil is allowed. Rederive the actual constraints, original 48 rows, mixed terms and all-k step including r=1. Eleven local lifts were rechecked; none satisfy the different index event in the density argument. No simultaneous assignment follows.

## Exploratory code

- Exp 1 correctly filtered the supplied lists in 800 small and two large tests. It cannot detect omitted primes. No 100–1,000× speedup established.
- Exp 2: malformed floating proof weights can change LP and VIPR rejection into acceptance on feasible integer problems. Require exact integer types, checked coordinates, nonzero literals and valid references before arithmetic. No unsoundness established for valid integer inputs.
- Exp 3: direction (1,2) samples only even values of the second coordinate minus twice the first. For m=1, full means are 5/8 and 67/120, not 3/4 and 13/20. For m=3 on the 12-grid, the maximum is 3/4, not 1/2. Enumerate disjoint cosets and check their sizes and coverage. This diagnostic is separate from the fixed-period stripe proof.
- Exp 4: at 65,520 the sample mass 21233/21840 omits 79, 97 and 113. Adding even their reciprocal p−1 lower bounds gives at least 43871/43680. Neither this nor the sample proves coverage. No closure of 55,440 or 65,520.

**Priority:** repair evidence binding and add these regression cases before accepting new gate results. Keep the 61 remaining claims separate from the 344 unclaimed periods. Historical recovery and a new derivation of H3 are independent obligations.
