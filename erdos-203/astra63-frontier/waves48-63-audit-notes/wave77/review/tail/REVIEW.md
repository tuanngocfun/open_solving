# Wave 77 Track 03 independent review

**Scoped PASS (exact tail bounds and repaired abstract M6 optimum); global HOLD.** Original T03 ran live against the pinned Wave76 base and its 192-order certificate, with no exception (see original.log). Its ordinary output is a structured JSON summary. The new width-512 lower bounds follow from the same pure depth >=2 G1/G2 charge condition as Wave 76. They do not imply an unrestricted covering obstruction and cannot close either issue.

## Exact independent width-512 replay

`verify_tail_independent.py` enumerates all proper divisors (rather than just prime quotients) and strips their GCD supports with modular arithmetic. It reconstructs each of the 192 exact low-order GCD factorizations from the prime-certified factors; computes the individual orders separately via full divisor enumeration then takes their LCM; and calculates prime-filtered capacities using exact trial division. All six width-512 bounds, exact rational deficits at K-1 and aggregate capacities independently match the live original. See `independent-512.log`.

| q | width256 (prior) | width512 | aggregate capacity (window only) |
|---:|---:|---:|---:|
| 5 |930|1740|101|
| 7 |1499|2828|104|
| 11|2720|5145|78|
| 13|3572|6428|79|
| 17|4684|8658|75|
| 19|5283|9789|82|

Let $Q=q^2,e=Qk$. An exact joint-order prime p divides $G_e=\gcd(2^e-1,3^e-1)$, and its order divides $p-1$. A proper-order prime divides $G_d$ for some proper divisor $d\mid e$; conversely every prime divisor of a proper GCD has proper joint order. Stripping all valuations supported in those proper GCDs therefore leaves $G_e^{prim}$ containing exactly the prime divisors of order e. For any c distinct such primes their product divides $G_e^{prim}$ and is at least the product of the first c trial-proved primes in the progression $1+j\operatorname{lcm}(2,e)$. The maximum c passing this necessary product bound is an upper capacity, not a realizability test. These capacities overcount slopes and therefore safely relax the pure G1/G2 condition.

For the W72 certified finite low-order pool and window t to t+w-1, let every omitted tail slot be available without limit at weight $1/(t+w)$. Any selected set of distinct eligible primes has reciprocal mass at most the greedy sum of these hypothetical slots; the prior restricted dual requires mass >=q-1. A positive exact rational deficit at K-1 proves K is necessary, and says nothing about existence at K. This uses the pure depth >=2 G1/G2 finite-period covering model. No B1–B5 bridge follows.

## M6 abstract optimum repaired independently

The W77 original reports 16 candidates after forcing the core [2]+8[60]+2[64], optionally retaining 42/47/0..3 copies of 66, and choosing particular hardcoded upgrades. All candidate witness feasibility checks pass, but that search alone is not a proof of global optimality over every low-slot choice or arbitrary combinations of tail upgrades. I supplied the missing upper-bound proof in `verify_m6_optimum.py` and `m6-optimum.log`.

At q13, width8, K=769, all allowed low entries are 2,42,47 of capacity 1 each, 60 capacity 8, 64 capacity 2, 66 capacity 3. The tail is unrestricted integer k>=67 and may repeat. For each of all 864 choices of low multiplicities, every cofactor-feasible list with selected low 42,47 or 66 must contain respectively at least 7,47,11 entries divisible by the corresponding prime (max-valuation multiplicity is a stronger condition). Thus the tail has necessary deficit counts (max(0,7-n42) if n42>0 else 0, similarly for 11/47). Discard all other cofactor obligations in an upper relaxation.

For each nonempty subset of required r in {7,11,47}, a tail integer contributing to that subset must be divisible by their product. The least such integer at least 67 gives a lower bound on its loss of reciprocal mass relative to 1/67. An exact memoized dynamic program minimizes summed losses by decrementing clipped deficit vectors with each subset; every actual tail list is represented by such a sequence, so the DP gives a lower bound on cost and hence an upper bound on mass. Ignoring redundant restrictions cannot make the upper bound falsely low. We compute this for all 864 low choices, not just the original 16, without assuming a forced core or a greedy merged assignment.

Both upper bounds are attained by **explicit abstract multiplicity witnesses that satisfy every maximal prime-power cofactor count**, not merely the three relaxed constraints:

- All low cap slots forced: [2,42,47]+8[60]+2[64]+3[66]+699[67]+8[77]+46[94], mass 457060349/38795680, margin 8487811/38795680.
- All low choices allowed: [2,42]+8[60]+2[64]+751[67]+6[70], mass **899209/75040**, margin 1271/75040.

This proves exact optimality for the *abstract width-8 parity-cap plus cofactor count model* stated above, including all maximal cofactor obligations because the relaxation upper bound is attained by a full-feasible witness. It does not claim these integer lists can be realized by distinct primes, covers, or actual moduli. The original W76 relaxed M6 already excluded K=769; this independent repair sharpens its margin and validates the full abstract optimization label only.

## Reproduction

From the pinned checkout, set `B=erdos-203/astra63-frontier/waves48-63-audit-notes` and `CERT="$B/wave72/review/tail/low_order_certificate.json"`:

```sh
ERDOS_REPO_DIR="$REPO" python -B -O "$PKG/02_tail_m6_and_mod_q2_lifts/w77_t03_m6_fixed_and_w512_tail.py" > original.log
python -B -O verify_tail_independent.py "$CERT" 512 > independent-512.log
python -B -O compare_512.py original.log independent-512.log
python -B -O verify_m6_optimum.py
```

Keep PR #2 on HOLD and #3/#4 OPEN. No private queue accessed or reconstructed.

## New width-1024 extension (full live exact run)

A separate C++17/GMP implementation computes full integer powers, takes their exact GCDs, strips all proper-order valuations, and computes capacities via direct trial primality. The 6144-row census completed in 72.341 seconds wall time (71.376s user). `verify_wide_capacity.py` rejects missing/duplicate rows and recomputes exact Fraction deficits; both width256 and width512 aggregate counts, nonunit primitive counts, lower cardinalities and rational margins match the original for all six q. The new width1024 bounds are:

| q | width512 | width1024 | primitive>1 | cap |
|---:|---:|---:|---:|---:|
| 5 | 1740 | **3297** |189|204|
| 7 | 2828 | **5431** |167|183|
| 11 | 5145 | **9941** |141|152|
| 13 | 6428 | **12096** |130|145|
| 17 | 8658 | **16559** |142|156|
| 19 | 9789 | **18752** |137|149|

The full exact strict deficits are in `wide-bounds.log`, and `capacity-1024.tsv` records all verified integer rows. The capacity output is not a claim of actual prime counts. The necessary-only model is identical to the width512 proof above; no global consequence.

```sh
g++ -O3 -std=c++17 -Wall -Wextra primitive_capacity_gmp.cpp -lgmpxx -lgmp -o /tmp/primitive_capacity_gmp
/tmp/primitive_capacity_gmp 1024 > capacity-1024.tsv
python -B -O verify_wide_capacity.py capacity-1024.tsv original.log
```
