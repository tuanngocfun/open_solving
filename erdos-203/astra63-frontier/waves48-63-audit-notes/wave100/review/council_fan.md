# Fan bound independent council vote

**Scoped RELEASE; general PR #2 HOLD.** Both full-pool exclusions reproduce as additional independent finite certificates, not new previously unknown excluded periods.

I read the Python and native-GMP/C++17 independent implementations, their arithmetic/coverage receipts, the incoming grid definition, and the prior mathematical scope notes. Independent algorithms agree on all six rows including factors, H, upper bound, deficit, strict gap and assignment counts, not merely attaining witnesses. I wrote and executed a third independent stdlib replay using direct trial division (including deterministic primality of the final residual), positive-power bins, explicit empty bin and **unpruned** maximal leaf residual calculation over every center assignment for the two width-two cases. The script imports neither incoming nor other reviewers' code. Both -B/-BO receipts are byte-identical. The two replayed instances give:

| L | n | H | upper | H−upper | uncovered at least | center assignments |
|---:|---:|---:|---:|---:|---:|---:|
| 55,440 | 1,600 | 1,961 | 1,580 | 381 | 20 | 35 |
| 65,520 | 1,200 | 1,425 | 1,173 | 252 | 27 | 35 |

## Independence and exactness

Incoming grid is lexicographic and has side $\lfloor\sqrt n\rfloor+1$; all coordinates in these windows are already below $L$, so all indexed points are distinct and modulo operation has no effect. Python's inverse-power bins and C++'s positive product labels are isomorphic by modular multiplicative inverse and negation on nonzero elements. Empty bin represents every omitted residue (including zero). Full integer GCD via native GMP versus Python direct powers and deterministic sieve/quotient-one checks leaves no absent eligible prime. My trial-divided factorizations and multiplicities equal the other two complete pools.

For a fixed center assignment, call the covered center union $V$, of size $|V|$. Every possible joint assignment has union cardinality at most
$$
 |V|+\sum_{p\notin C}\max_r |A_{p,r}\setminus V|.
$$
Summing individual outside-prime gains may double count points, hence is an upper bound, not necessarily the exact maximum cover. The center assignment maximizing this expression is explicitly enumerated across all possible compressed bins (including empty). Python prunes only later bins with cardinality already at or below the current local gain, a safe upper bound on residual cardinality. C++ reconstructs independent direct counts. The strict margins are 20,5,16 and 27,10,9. The fact that a recorded attaining witness evaluates correctly is useful but is not the reason maximality is established; complete enumeration is decisive.

## Scope and novelty correction

If a pure covering system has common period dividing $L$, every covering prime $p>3$ belongs to $G(L)=\gcd(2^L-1,3^L-1)$'s full factor pool. Any actual integer multiplier defines just one residue per prime; relaxed independent residue choices can only enlarge possible cover cardinality. Strict upper bound below $n$ leaves a positive-exponent pair after shifting both coordinates by $L$, which preserves all eligible congruences and avoids 2 and 3 as factors. It does **not** show that the corresponding integer is prime: unmodeled primes may divide it. The argument also excludes each divisor of either period, a union of 180 positive divisors, without implying 180 new discoveries.

The original preprint at the pinned parent (erdos-203/preprint/main.tex, Relation to earlier work) explicitly cites prior exclusions for common period ≤65,520 and for divisors of 720,720; both W100 periods divide the latter. The existing erdos-203/period-12252240/period.tex theorem also claims exclusion for divisors of 12,252,240, including both. Those earlier results were not rerun by this council, but the repository's own statements preclude calling the W100 conclusions novel exclusions. **The new achievement is the direct strict fan-bound proof and independently replayable methodology.** Both periods are outside the actual 557-member GE100 cohort; keep 160/557 and 397 unresolved, historical 748 unsubtracted. Issues #3 and #4 and global Erdős #203 remain open.
