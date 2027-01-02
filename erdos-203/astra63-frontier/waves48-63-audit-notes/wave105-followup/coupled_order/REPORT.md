# Exact coupled finite fan under a global external-order cap

**Result:** all four W105 hybrid exclusions improve materially over the coarse cardinality budget argument. The exact all-prime order-capped external set is used directly, rather than pessimistically granting every possible choice of K outside primes.

For fixed period L, define the complete base support P_L as the primes dividing gcd(2^L−1,3^L−1), and the complete bounded external family
E(L,q_min,M) = {p : p is prime, p>q_min, e_p≤M, e_p ∤ L}, where e_p=lcm(ord_p(2),ord_p(3)). Every candidate pool in this explicitly restricted family is a subset of P_L ∪ E. Base and external supports are disjoint. The 262-prime all-prime order-ledger up to 1100 comes from sibling `k_order`, not a finite-p sieve. Its independent verifier was replayed here, certifying all 1100 GCD products, primality and direct minimal joint orders. All three base supports are also independently GMP replayed, with 76, 41, 40 distinct primes, factored complete (remainder 1). The base list is inherited but math freshly checked.

On S={(a,b):0≤a<40,0≤b<50}, p-fibres consist of equal residues 2^a3^b mod p. For each of the 5005 center residue choices r∈[0,4]×[0,6]×[0,10]×[0,12] for p=5,7,11,13, let U_r be their union and R_r=S\U_r. Compute w_p(R_r)=max over all residue fibres of their intersection cardinality with R_r. The maximum over phases of
|U_r|+Σ_{p∈(P_L∪E)\{5,7,11,13}} w_p(R_r)
is an upper bound for every actual covered point count (leaf overlaps may be counted repeatedly). Thus strict B<2000 certifies exclusion, even granting every eligible external prime simultaneously without an independent K bound. Actual cover choices for p have at most one residue, including arbitrary common multiplier choices; allowing every per-prime residue is a relaxation and therefore safe. Inadmissible/empty center residues are included and confer no covered points. For nonempty residual every prime has at least one singleton-sized available intersection; our sparse native scan can skip original singleton fibres by starting best at 1 (0 if residual empty). Group sizes sorted descending justify stopping once size≤current best. All M increments are accumulated exactly, 5005 states × four cases × 1101 M values; monotonicity checked. A crossing B≥2000 is **only failure of this bound**, not a cover or SAT.

| L | q_min (strict) | Previous K-only strict cap | New last strict cap (≤1100) | B at new cap | External count | First nonstrict cap / B |
|---:|---:|---:|---:|---:|---:|---:|
|10004400|1000|802|934|1998|61|935 / 2001|
|10208880|1000|1030|≥1100|1990|94|not tested beyond 1100|
|10462320|500|647|695|1998|72|696 / 2002|
|10462320|1000|1030|≥1100|1987|94|not tested beyond 1100|

M=935 adds p=1871 in the first case; M=696 adds p=4177 in the third. At cap1100 the nonstrict cases have B=2093 and 2329. Full `scan.log` records all extrema and maximizing phase vectors. Independent Python full-fibre bitmask replay across all 5005 center assignments reproduces all six boundary/cap extrema exactly; see `independent.json`.

## Replay

From this directory (with sibling `k_order/exact_joint_order.json` and `verify_ledger.py` present):

```bash
python3 -BO ../k_order/verify_ledger.py
g++ -O3 exact_base.cpp -lgmpxx -lgmp -o /tmp/coupled_base_check
/tmp/coupled_base_check
g++ -O3 -std=c++17 -Wall -Wextra -Werror scan.cpp -o /tmp/coupled_scan
set -o pipefail
python3 -BO build.py | /tmp/coupled_scan > scan.log
python3 -BO summarize.py > result.json
python3 -BO independent.py > independent.json
```

This does not claim any unrestricted external-order bound, any exclusion for primes q≤q_min outside period, or a new canonical pure-period ID. The original 557/557 and 32/32 counts remain unchanged. Erdős #203 remains OPEN.
