# Independent finite fan review

## Scope

For a positive period $L$, suppose $P_L$ is exactly the set of prime divisors of
$G(L)=\gcd(2^L-1,3^L-1)$. Each prime is at least 5. Completeness of this pool is a separate arithmetic prerequisite. The 32 candidate rows carry explicit positive witness counts $n$ and center subsets.

## Finite cover inequality

Let $S_n=\{(\lfloor i/s\rfloor,i\bmod s):0\le i<n\}$, where $s=\lfloor\sqrt n\rfloor+1$. For each prime $p$, the fibres $A_{p,r}=\{(a,b)\in S_n:2^a3^b\equiv r\pmod p\}$ partition $S_n$; unoccupied residues correspond to the empty set. For a choice of one fibre per center $p\in C$, let $U=\bigcup_{p\in C} A_{p,r_p}$.

For any assignment of one fibre to every remaining prime, the number of covered points is bounded by

$$
\left|\bigcup_{p\in P_L}A_{p,r_p}\right|
\le |U|+\sum_{p\in P_L\setminus C}|A_{p,r_p}\setminus U|
\le |U|+\sum_{p\in P_L\setminus C}\max_r|A_{p,r}\setminus U|.
$$

Taking the maximum over center assignments proves the fan bound. Hence a computed bound $B<n$ rules out every pure coverage assignment on this finite witness set. Empty center fibres are explicitly included; if a residue never occurs, the empty set is exactly its contribution. Empty leaf fibres cannot improve a nonnegative maximum. Distinct primes are an essential data contract.

For the original divisibility predicate $p\mid 2^a3^b m+1$, if $m\equiv0\pmod p$, the prime covers nothing. Otherwise, its points form precisely the fibre $r=-m^{-1}\pmod p$. The bound permits even independently chosen fibres, a relaxation of a common integer $m$, so it is sound.

The grid includes exponent zero for convenience. Translation by $(1,1)$ makes both exponents positive and multiplies every residue by the unit $6\pmod p$, hence permutes fibres without affecting bound. For $d\mid L$, both $2^d-1\mid 2^L-1$ and $3^d-1\mid 3^L-1$, so $G(d)\mid G(L)$ and $P_d\subseteq P_L$. Any pure cover by $P_d$ extends to a choice by $P_L$ via empty fibres. Thus the same finite exclusion applies to divisors, not to arbitrary periods or hybrid out-of-pool coverage.

## Independent implementation

The Python evaluator uses direct modular powers per point and arbitrary-precision integer masks. It recomputes every fibre from the supplied prime list, checks residue membership for each period, enumerates every center state, and recomputes the exact leaf maxima. It also compares the procedure with an independent set-based exhaustive oracle of actual all-prime coverage on small cases, including shifted positive-exponent grids. The reported min_cost_dp comparison is algebraic $H-B$, not a second DP implementation. A separate full-integer GCD verification remains necessary for pool completeness.
