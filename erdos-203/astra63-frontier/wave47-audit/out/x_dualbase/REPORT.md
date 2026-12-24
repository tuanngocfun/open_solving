# Dual-base capacity coupling (pilot)

**Result: useful but limited, candidate RELEASE for explicitly certified fixed pure periods; no global closure.** A naive two-base bound is nearly useless, but the cumulative coupling below gives 94 additional exclusions on a 1M pilot on top of exact eight-subblock AP bounds. No assumption about independent orders.

## Sound construction

For a fixed base a=2 or 3, let c_a(d) bound the number of unknown primes p>P with multiplicative order of a modulo p equal to d. As for the base-2 proof, use the product of distinct known primes of that exact order as a factor of the cyclotomic value Phi_d(a). Base 3 satisfies $\Phi_d(3)<2\cdot 3^{\varphi(d)}$, because the denominator product is bounded below by (1-1/3)(1-sum_{j>=2}3^{-j})=5/9>1/2. Use the certified strict integer inequality 3^256<2^406, so the log upper budget in units of 1/256 is $406\varphi(d)+256$. AP charges and 8 subdivisions are identical to the base-2 proof. Subtract known log lower charges from the appropriate **individual** base order (include p=2 for base 3; p=3 for base 2). Every actual cover prime p>=5 up to P is charged exactly once using its joint order e=lcm(ord2,ord3). Unknown rows alone use the residual capacities.

For fixed L, either base individually gives a bound on the unknown density, sum over d dividing L of c_a(d)/d, since each unknown prime's joint order is at least d. Their minimum as whole-period bounds is safe. Taking min(c_2(d),c_3(d)) per d is NOT safe because these count different sets.

A stronger coupling follows by sorting divisors d_1<...<d_m of L. Let C(d_j) be the actual count of unknown active primes whose max(ord2,ord3) is <=d_j. Then
C(d_j) <= K_j = min(sum_{i<=j} c_2(d_i), sum_{i<=j} c_3(d_i)).
Indeed, both individual orders must be <=d_j; each sum bounds that same set independently. Thus K_j is nondecreasing. Put C_0=K_0=0. For each unknown prime with max order d_j, its joint-order density <=1/d_j. Summation by parts gives
sum_j (C_j-C_{j-1})/d_j = C_m/d_m + sum_{j<m} C_j*(1/d_j-1/d_{j+1})
<= K_m/d_m + sum_{j<m} K_j*(1/d_j-1/d_{j+1})
= sum_j (K_j-K_{j-1})/d_j.
Every coefficient on the cumulative counts is nonnegative, so the inequality is valid without assumptions about attainability. Round the final increments upward at S=10^12 and add the known joint-order contribution. Use the minimum with the two whole-base bounds to avoid harmless possible differences from rounding. The three bounds all apply simultaneously to any cover.

## Pilot

N=1,000,000 and P=2,000,000; 148,933 sieve primes, 99,775 eligible known joint orders; no floating point; eight AP subblocks.

* Base-2 unresolved: 67,572.
* Base-3 strictly better than base-2 on 12/1,000,000 periods, equal on 39. No additional exclusions from the naive bound minimum.
* Sorted-divisor coupling improves 5,686 unresolved upper bounds; **94 extra exclusions**, leaving 67,478 unresolved.
* Worst newly certified upper: 999856184097/10^12. All 94 distinct new periods and the three exact upward-rounded scores are in layer_exclusions.tsv; their classifications verified.
* Wall time 2.55s, zero compiler warnings. Code can run at larger N, but no larger-N result is asserted.

Reproduce:
```sh
g++ -O3 -std=c++17 -Wall -Wextra dual.cpp -o /tmp/dualbase
/tmp/dualbase 1000000 8
```

## Ranking

The basic min-of-whole-period approach is **NO-GO** for meaningful immediate gain. Layer-cake cap coupling is **medium priority**: proofs are assumption-free, fast, and complementary to AP subdivision, but prune only ~0.14% of previously unresolved periods. Prefer exact residual GCD and transport dual development over large cutoff expansion. A deeper extension would constrain cost-weighted transport x_{a,b} by two marginal capacities and give each pair weight 1/lcm(a,b), rather than 1/max(a,b). Its dual feasible rational coefficients may yield rigorous stronger bounds. Do not assert exploratory floating-point LP outputs as certificates.

Same-cutoff comparison using one AP subblock: 68,082 unresolved before coupling, 67,963 after coupling (119 extra exclusions). Therefore the eight-subblock AP alone gives 510 additional exclusions at this P/N versus the original one-block rule; coupling on top adds 94 more. Overall 604 beyond the original AP-only baseline. This is a controlled same-cutoff comparison, unlike comparison against the P=14M root sweep.
