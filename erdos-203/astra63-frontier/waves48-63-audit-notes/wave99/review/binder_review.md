# W99 canonical receipt: independent finite audit

**Scoped verdict:** PASS on reproduced finite integer decisions; HOLD on claimed full-metadata/type canonicalization.

## Independent mathematics

For period L, compute G = gcd(2^L−1, 3^L−1) with Python integers, independently factor G by trial division, and for each point (a,c) and each prime p enumerate the residue −(2^a 3^c)⁻¹ mod p. A finite subset can be covered iff one residue per prime has a union of coverage masks containing every point. The oracle in `binder_independent.py` computes the set of all achievable coverage masks independently of DIMACS or the CDCL solver. It includes the empty subset (vacuously SAT).

- 11 periods: 1, 3, 5, 6, 8, 10, 12, 18, 24, 36, 48.
- 13 point sets per period (empty, singleton, full 3×3 grid and ten seeded subsets, including repeats).
- Six AMO encodings: 858/858 PASS (336 SAT, 522 UNSAT).
- `-B` and `-BO` produce identical JSON.
- Stock selftest with independent C++ compilation: 11/11 PASS. Its 500-point layout is 20×25, not the W98 grid. L=55,440: 19,299 variables/48,426 clauses; L=65,520: 18,606/46,693. Both under caps. This is sizing, not proof of UNSAT.

## Receipt metadata

The mathematical proof checker regenerates canonical DIMACS. However, exact JSON typing is not ensured. On a genuine L=12 integer core, the input API still accepts independently inconsistent metadata: declared variable and clause counts, float representations of integer metadata, unrecognized fields, fractional/extra coordinates that are silently coerced into integer pairs, and a nonboolean minimality flag. The actual mathematical integer core remains valid; these tests establish receipt/configuration disagreement, not a false integer UNSAT result.

Suggested acceptance conditions:
1. Require exact top-level and nested field sets, exact JSON scalar types, and length-two integer coordinate arrays. Do not truncate/coerce coordinates. State explicitly whether exponent representatives must be nonnegative or normalized modulo L.
2. Verify that the declared variable/clause counts equal the reconstructed CNF counts. Validate the supplied arithmetic and map digests against the actual canonical bytes as well as against the independent regeneration.
3. Enforce mutually exclusive SAT and UNSAT witnesses/proof fields, and require either explicit optional residue metadata or exact complete typed residue maps. Ensure malformed input rejects predictably.
4. Label independent C++ verification only when that verifier is actually invoked. A SHA digest alone does not bind the receipt to a separately authenticated target cohort.
5. Keep finite inclusion-minimality separate from minimum cardinality and full-period exclusion; no frontier change follows from these fixtures.

Reproduction: `PYTHONPATH=path/to/incoming python -B binder_independent.py`; repeat with `-BO`.
