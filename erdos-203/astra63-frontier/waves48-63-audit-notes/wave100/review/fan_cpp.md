# Independent native-GMP / C++ fan certificate replay

**Verdict: RELEASE both fixed-period exclusions within the complete eligible prime-pool model.** Not an unrestricted Erdős #203 result.

Reproduction does not import the incoming DP, prime list, factorization table, or receipt code. The C++17 executable uses native GMP for the entire two large powers and Euclidean gcd. It independently sieves primes through 1,000,000, divides out every discovered prime with its full valuation, requires remaining quotient 1, checks the exact product, and confirms both orders divide the period by modular powering. This establishes 55 and 56 eligible primes respectively. No probabilistic primality testing.

For each indexed point $i=0,\ldots,n-1$, set $s=\lfloor\sqrt n\rfloor+1$, $a_i=\lfloor i/s\rfloor\pmod L$, $b_i=i\bmod s\pmod L$. For every prime $p$, points are partitioned by product $2^{a_i}3^{b_i}\bmod p$; its nonzero labels are in bijection with the candidate residues $m_p$ via $m_p=- (2^{a_i}3^{b_i})^{-1}\bmod p$. An empty class accounts for all residue choices covering no indexed point, including $m_p=0$. The implementation uses explicit disjoint lists of indices and direct histograms of uncovered indices, not a junction-tree solver or an inclusion-exclusion calculation.

Fix chosen bins for the center primes $C$ and let their union be $V$. For each outside prime $p$, the maximum possible number of additionally covered points is exactly $\max_r|A_{p,r}\setminus V|$. Consequently any full residue tuple has union size at most
$$
U_C=\max_{r_C}\left[|V|+\sum_{p\notin C}\max_r|A_{p,r}\setminus V|\right].
$$
Every center tuple is enumerated; the recorded upper bound is the maximum over those histograms. It is an exact bound for this relaxation, not necessarily the true maximum cover size. Direct modular replay checks the maximizing center tuple and its independently maximizing outside-bin witnesses against all point memberships, and checks that their actual union does not exceed the relaxation. All six strict inequalities were reproduced:

| Period | n | C | Complete center assignments | H | Upper bound | H minus upper | Gap | Witness actual union |
|---:|---:|:---|---:|---:|---:|---:|---:|---:|
| 55440 | 1600 | 5,7 | 35 | 1961 | 1580 | 381 | -20 | 1210 |
| 55440 | 1000 | 5,7,11 | 385 | 1248 | 995 | 253 | -5 | 763 |
| 55440 | 800 | 5,7,11,13 | 5005 | 1009 | 784 | 225 | -16 | 645 |
| 65520 | 1200 | 5,7 | 35 | 1425 | 1173 | 252 | -27 | 881 |
| 65520 | 800 | 5,7,11 | 385 | 974 | 790 | 184 | -10 | 609 |
| 65520 | 600 | 5,7,11,13 | 5005 | 736 | 591 | 145 | -9 | 463 |

A strict upper bound below $n$ proves these indexed windows cannot all be covered by one bin per prime. Thus no covering from the complete prime pool with $p\mid\gcd(2^L-1,3^L-1)$ can cover the whole fixed torus. This does not prove that every conceivable covering system has such a common period or falls into this particular prime model; nor does it settle the original Erdős problem, historical provenance, or the GE100 ledger unless the two identifiers are independently shown to belong to that cohort.

Build and replay from this folder (native GMP development headers required):
```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror fan_cpp.cpp -lgmpxx -lgmp -o /tmp/fan_cpp
/tmp/fan_cpp > fan_cpp.fresh.json
cmp fan_cpp.json fan_cpp.fresh.json
```
