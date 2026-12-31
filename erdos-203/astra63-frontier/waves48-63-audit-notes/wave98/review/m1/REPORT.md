# Independent Wave 98 M1 arithmetic freeze review

**Verdict: scoped PASS for pinned arithmetic, HOLD for unrestricted API.**

Run `python3 -B recheck.py /path/to/w98/incoming`. The standalone reference computes the full GCD using exact Python integers and a distinct modular reduction GCD; factors the actual GCD using independently sieved primes through 400,000, dividing until the residual equals 1; uses direct repeated multiplication to compute orders (rather than factor-reducing exponent); independently reconstructs every metadata field including GCD SHA-256, table SHA-256, both rational sums, prime count and records. It checked all periods 1–120 plus 55,440 and 65,520 with no unfactored remainder, 260 prime records. All 68 nonempty GCD cases exactly match the incoming output. For the pinned 12, 55,440, 65,520 periods the 114 records, W97 canonical digests, GCD bit lengths 9/489/506 and sums all match. Full details in `recheck.json`.

**Confirmed scope defect:** the remaining 54 small periods have GCD 1, yet valid positive periods raise `W98_ERR_GCD_ROUTE_MISMATCH`: at `w98_m1_arithmetic_freeze.py:120`, `pow(b,L,1)` returns 0, not 1. Compare to `1 % g1` or return 1 directly. Valid empty pools should be represented by an empty factor table and sums zero. This is a false rejection, not invalid mathematical acceptance. Add regression for L=1,2,3 and full small sweep. The incoming docstring claims two independent GCD routes, but its direct exact GCD plus checking divisibility is only one GCD route; our modular reduction GCD independently confirms it in scope. For general unpinned L, trial factorization may have unbounded runtime for a large unfactored composite; state the supported period scope and avoid extrapolating this finite sample.

Largest targets remain unexcluded: joint density sums 21493/18480 and 4519/4095 both exceed 1. No new frontier or global proof.

Native GMP supplemental replay: `PYTHONPATH=/path/to/deps python3 -B native_gmp.py` reproduced 122/122 full GMP GCD, modular GMP GCD and exact Python GCD results, gmpy2 2.3.2 / GMP 6.3.0. See native_gmp.json.
