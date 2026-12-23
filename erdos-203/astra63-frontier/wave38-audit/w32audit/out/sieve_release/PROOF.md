# Wave 33 independent reconstruction of 4-trial-prime analytic tail correction

**Scope.** Conditional on Wave 30's inherited nonnegative Model B generic pair kernel; this is not an unconditional global cover bound and not a solution of Erdős #203. The producer archive of Wave 31–32 supplies only a tier ledger, not the R5 generation scripts. This reconstruction begins from the previously audited Wave 30 single-divisor kernel, independently regenerates exact prime partners and residue sums, and does not merely check a reported total.

## Exact correction and disjointness

Fix stage prime q and a genuine partner p with order f ≤100M (here f<3000). The nonnegative kernel K(e,f) is the Wave 30 product of inverse maximum predecessor prime-power exponents and inverse sum of the stage q exponents. The inherited 2/3 support factor is `rho_table.json`; distortion D=20/17 is applied once to pooled 5/7 support and once per other predecessor prime with support. Both candidate branches i∈{1,2} are retained, subject to the necessary 2/3 exponent restrictions and wheel.

Let `A_l(W)` be the set of generic rows with e>400M, largest factor q, wheel gcd(i e+1,W)=1, and trial prime l dividing i e+1. Every such row is composite because i e+1>l. The generic kernel is positive, so weighted second-order Bonferroni gives

```text
K(union A_l(385), f) >= sum_l K(A_l(385), f)
                       - sum_{l<m} K(A_l(385) intersect A_m(385), f).
```

Here L={13,17,19,23}. Since the wheel 385 constraint implies the wheel 5 constraint, replacing each intersection with the larger wheel-5 intersection only decreases this lower bound. Intersections must use the same wheel for infinite convolution and finite debit. No disjointness is presumed among trial divisors. The lower bound can be negative, in which case zero or a single-trial lower bound is safe.

For each fixed genuine partner, unordered pairs have exactly one genuine head endpoint and one composite candidate e>400M. Different partners select disjoint pairs even if their numerical orders coincide (e.g. q37 p2221 and p4441, e=2220, are distinct prime/index rows). The old 100–200M and 200–400M shell corrections have both endpoints ≤400M, and the previous bad-head deductions have the bad endpoint ≤100M. Thus these supports are disjoint from the new correction. Replace the old q29 single-ell13 deduction; do not add it again. Other previous stage credits must be checked for same supports. The stage collision moment order factor is 2; applying charge coefficient C_q q²/2 gives total C_q q² times the unordered tail mass.

## Outward interval convolution

The analytic local residue mass for exponent k is exactly rational. After the largest exponent threshold for branch/rho factors and partner support, the local coefficient is geometric with ratio r^-period in each residue class mod M. Since the wheel modulus is squarefree, r^k is periodic for k≥1; for r∤M it is periodic from zero. Each local residue sum is calculated in Fraction and enclosed at T=10^36 by floors and ceilings. All intermediate convolutions involve nonnegative entries, and each output entry is rounded outward only after summing products of lower endpoints or of upper endpoints. The pooled 5/7 support is partitioned into disjoint cases, so no signed interval expression is needed. Final modular residue masks are exact integer tests. The complete finite debit e≤400M is calculated separately using exact Fraction for each partner and trial mask; it is subtracted from both endpoints. The result is a certified rational interval for the true infinite residual mass. Lower singles and upper intersections propagate in the appropriate directions. The exact integer floor of the combined Bonferroni bound is identified whenever floor(lower) = floor(upper). Every computed row passes this equal-floor condition.

The native optional convolution uses two 64-bit limbs per nonnegative integer, checked four-limb 256-bit schoolbook products and additions, and Python integer outward division. It rejects accumulations overflowing 256 bits; input intervals are checked before entering the C++ routine. The Python implementation does not depend on C++, and can rerun the proof slower with arbitrary precision.

## Partner selection and reproducibility

For each q∈{29,31,37,41}, enumerate candidate orders f in ascending multiples of q, requiring q-smoothness; enumerate necessary index branches in order (1 then 2); and check prime p=i f+1, simultaneous order conditions and minimality by every factor of f. First 10 valid prime/order rows are used. This regenerates all previous q29 partners exactly. Primality is independent exact trial division for these small partners.

Replay with standard Python (slower):
```sh
python3 -B -O interval_parity.py
python3 -B -O batch4.py --workers 3
python3 -B -O summarize.py
```
For optional C++ acceleration, build `g++ -std=c++17 -O3 -Wall -Wextra -Werror -shared -fPIC accel.cpp -o accel.so` and prefix commands with `SIEVE_NATIVE=1`. For **fresh** regeneration of already delivered rows, copy this folder to a clean directory and remove the copied `rows/` output folder before running. The batch script resumes saved row files, so existing files are output consistency checks, not independent regeneration.

## Independent validation done
- Exact Fraction convolution regenerated q29 p59 single ell13 and single ell23 using the same (wheel385) condition, and ell13∩ell17 on wheel5; all three exact rational masses lie in the new interval and floors agree.
- Finite cap=1 complete-enumeration parity on all four stages passed.
- 100 random native integer convolutions against Python arbitrary precision and explicit overflow rejection passed.
- q29 full ten partners: old single ell13 floor sum 5449350720198247656/S; new four-trial Bonferroni floor sum 15970569216223996655/S exactly reproduces the Wave 31 figure, net 10521218496025748999/S. No new statistical/analytic assumption beyond inherited kernel.
- See `summary_exact_floors.json` for the actual number of completed rows for each stage, and `rows/` for their interval certificates. The other stages are not to be claimed complete unless 10 rows per stage have regenerated.

**Interpretation:** A sound cut in the infinite tail, but tiny compared with the >1 global gap. It validates a precise mechanism, not a compelling path to solving the original unrestricted problem.

## Final result: 40/40 independent producer regeneration

| q | count | floor of Bonferroni charge, summed per partner (S=10^24) |
|---:|---:|---:|
|29|10|15970569216223996655|
|31|10|18449453679598674122|
|37|10|20587202891932913185|
|41|10|21698457736745795879|
|Total|40|76705683524501379841|

This matches the Wave 31 reported total exactly, not merely approximately. Replace the previous single-ell13 q29 10-partner correction 5449350720198247656: the net additional supported correction is **71256332804303132185/S**. Both stages and prime partners are independently checked. The floor of the full lower Bonferroni expression is certified on both sides by intervals; if using separate integer floors/ceilings of all ten terms (rather than the complete rational interval), the total is slightly weaker.

R5 verdict: **PASS conditional** with independent generation. As previously noted, inherited nonnegative Model B envelope and same-law supports remain explicit hypotheses. Stage 5/7 LP, later delta schedules, and other stage deductions are independent audit obligations. The savings are only about 7.126e-5, so extending this particular sieve is low priority for the large unresolved global gap.
