> **SUPERSEDED in part (Wave66):** prior finite H3 active-slot higher-weight geometric elimination claims are withdrawn. A/B are reciprocal Lagrange moments, not polynomial coefficients vanishing above cardinality. The explicit local F13 Row4 cover refutes the old W6 elimination; corrected replay and scope appear in [Wave66 independent correction](../wave66/review/VERDICT.md). Other reported results retain only their documented, independently verified scope.

# Wave 64 H3 audit and new exact local checks

**Three original structural fixes verified. Row 8 cofactor blocker removed by independent repair. HOLD broader release. Erdős #203 remains open.**

The three original repairs are present in the supplied Wave64 source (union of branch supports via LCM; correct finite projective root; distinct-factor RHS5 both finite and symbolic). Shipped regression suite 4/4 PASS under Python -B -O. Independent oracles tested 7,968 degenerate projective root cases, 181,779 prime-support unions and 243 coefficient-convolution cases.

## Row 8: no 77-digit factorization required

The original W64 script truncates the augmented W6 minors loop to the first six combinations at line 1018. This is conservative, but misses a discriminating minor. Replace just

```python
for rows in list(combinations(range(7), nc6 + 1))[:6]:
```

with

```python
for rows in combinations(range(7), nc6 + 1):
```

The exact derived source is independent_w64/certify_beta11_h3_all_minors.py. The original remains unchanged under src/. Running `python3 -B -O certify_beta11_h3_all_minors.py --indices 8` in independent_w64 gives g_nz=g_z=g_union=1, unfac=0, 17 tested, two LIVE_LOW_RK1, W4_ELIM=12 and W6_ELIM=3; no W6 survivor with rk1>=2. This agrees with a separately derived quotient-ring consistency check modulo the 77-digit composite, using only invertible pivots. All relevant prime support from this cofactor is excluded by the complete minor set, not by factorization. No claim that the two low-rank cases are excluded.

## Ten W6 survivors: independent active-slot enumeration

The finite checker retained some coefficients beyond the direction's polynomial degree. The exact independent w64_w6_survivor_replay.py forces these slots to zero, uses one coefficient per directional factor, and enumerates every nonzero raw v2 vector without projective normalization, over the given finite field, in the h1=0 branch. Rerun under Python -B -O.

- Row 4 at q=13,m=2 eliminates at W6 (12,156,156,12,0 states).
- Seven other reported survivors eliminate at W8, matching W64.
- Row 48 q=13,m=3 and m=9 both eliminate at W12; counts from W2 through W12 are 12,156,156,12,12,12,12,12,12,12,0 in each case.

This is a scoped local result for ten given (tuple,q,m) cases; other LIVE statuses, v2=0, and other branches are not resolved. No algebraic-closure or global claim.

## Caveats and gate

The original 48-row report labels CERT_COMPLETE when the factorization list has no unfactored integers, not when all LIVE states vanish. The supplied run has 218 LIVE statuses (172 low rank 1, 22 low rank 4, two low rank 3, two Q_ZERO, six W4_FREE, 14 W6_SURV including the ten in scope). Reviewers investigated primitive integer-content removal in matrix minors: all six exceptional (q,m) cases from those contents with q>=11 and rk1>=2 were already caught by active M4 rank guards in the present 48 rows. Include raw content explicitly or prove this guard in future extensions.

The all-k generic matrix proof has an independent explicit Cramer/valuation supplement in W64_MATRIX_AUDIT.md. Keep issue #4 open until the full 48 rows are rerun with the complete-minor implementation, the status semantics and branch scope are documented, and residual LIVE cases are explicitly scoped or addressed. No default branch release yet.
