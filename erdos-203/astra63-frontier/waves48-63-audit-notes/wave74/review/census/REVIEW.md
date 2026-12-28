# Wave 74 Track 02 census audit

The original C++ sweep uses linear SPF sieve, exact joint order reduction, primitive normals via order-r logarithms (small direct search and BSGS), fixed-point top-depth peeling, and exact integer brackets in 10^18 units projected to floor 10^9. Its pools are finite:

- A: only G1/G2 depth >=2 primes, where q² divides e and projected ratio is 0 or 1.
- B: A plus every depth-one prime.
- C: B plus every depth-zero prime.

These are necessary-condition eliminations for a full-plane finite cover. They prove no existence of a cover and cannot discard candidates for a restricted escape set if varied top digits are constrained. Excluding ALL_D2 slopes outside G1/G2 is not legitimate for global covering without another theorem.

The W74 Python gate compares only 25 of 54 output rows to hardcoded expectations. It counts 54 distinct keys but does not require the exact Cartesian universe, nor reject overwritten duplicates, or verify count/charge monotonicity. The derived parser checks all keys/schema/invariants and cross-validates 12/12 old B/C corrected baselines (72 integer counts and floors total), not independent numeric expectations for each of the remaining 29 keys.

The original W74 C++ lacks an ALL_D2 branch. An explicit minimal source adaptation (same independent census algorithm, all q²|e primes, mode 1 only) reproduces all claimed initial and survivor counts:

| q | ALL_D2 | G1/G2 | ALL_D2 survivors |
|---:|---:|---:|---:|
| 5 | 145123 | 48510 | 33691 |
| 7 | 70249 | 17536 | 15878 |
| 11 | 27016 | 4407 | 5960 |
| 13 | 19141 | 2682 | 4164 |
| 17 | 11034 | 1263 | 2259 |
| 19 | 8747 | 851 | 1805 |

This matches the report, but sharply illustrates why an empty restricted G1/G2 pool cannot imply an empty all-depth-two pool.

A toy independent prime/order census at 5000 obtains orders by repeated powers separately (then lcm), enumerates full q² slopes and independently peels groups, checks all 54 rows of the adapted cutoff against exact Fraction charges. At this artificial cutoff some bracket floors differ by 1, and the original C++ appropriately throws "indeterminate floor"; the toy adaptation exposes both bracket endpoints without weakening the 50M production checks.

## Geometric correction

The full-plane T2 theorem is sound. Suppose the maximum normal multiplicity is t1<r and n=r+t1. Place that class vertically; its actual u<=t1 distinct columns leave r(r-u) points. Exactly r other lines must partition this region. A second parallel direction (t2>=2) can be made horizontal; its lines must all have distinct intercepts, otherwise overlap outside the removed verticals. Each remaining oblique line must avoid these t2 horizontal intercepts on the uncovered columns. Fix two such intercepts y1,y2. Their inverse images under any oblique line must lie in the removed u columns and be distinct; at most u(u-1)<=t1(t1-1) ordered choices exist, each defining at most one line. Since r−t2 oblique lines must be distinct, r−t2<=t1(t1−1) is necessary. Duplicates/incompatible lines do not invalidate the obstruction, because adding arbitrary lines to missing members can only increase union coverage. Thus peeling is valid for full-plane top-digit fibers.

But the source's escape bound n<(q−1)+t1 in the r=q projected torus is **false**: q−1 distinct lines y=mx for m nonzero already cover (F_q*)², with t1=1, n=q−1 < q. The submitted test adds a gratuitous vertical line, hiding the smaller counterexample. Only n<q−1 follows universally from each line meeting at most q−1 escape points; extra constraints or direct projected geometry are necessary for any stronger bound. Conversely, if top q-digit variation fixes the projected exclusion condition (e.g. period divisible by q² and condition only mod q), the full-plane proof may still apply; the relevant variable is whether the escape obligation is constant on the varied fiber, not merely r=q as an abstract equality.

## Reproducibility

- Compile and run original W74 source: g++ -O3 -std=c++17 SOURCE -o mixed && ./mixed > mixed_50m.log.
- python -B -O verify_output.py mixed_50m.log SOURCE_PY W73_FLOORS_JSON (strict output audit).
- python -B -O run_any_d2.py SOURCE > any_d2_50m.log (explicit altered predicate).
- python -B -O verify_toy.py SOURCE > toy.log.

These results are scoped, finite, and conditional on the modeled full-cover geometry. Keep global closure HOLD.
