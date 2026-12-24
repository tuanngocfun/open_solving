# Integer-only Stage A: partial exclusion through 7,000,000

Scope: finite pure periodic covers, not every period or original Erdős #203.

Let $d=\operatorname{ord}_p(2)$ and $e_p=|\langle2,3\rangle|$. If $e_p\mid L$, then $d\mid L$ and $e_p\ge d$. Every prime of exact order $d$ divides $\Phi_d(2)$, because it divides $2^d-1$ but no proper-divisor factor. Let $K_d$ be the product of all primes $p\le P$ of order $d$ (including 3 where relevant). Multiplying $K_d$ by the distinct unknown primes of order $d$ still gives a divisor of $\Phi_d(2)$.

The cyclotomic formula gives $\Phi_d(2)<4\cdot 2^{\varphi(d)}$. Indeed the denominator factors $1-2^{-j}$ are a subset of the positive infinite product; its lower bound is $(1/2)(3/4)(7/8)(1-\sum_{j\ge4}2^{-j})=147/512>1/4$. All numerator factors are at most 1.

For an unknown prime $p>P$ of exact order $d$, oddness and $d\mid p-1$ imply $p=1+s j$ with $s=\operatorname{lcm}(2,d)$. Sorted distinct unknown primes are bounded below by $p_j=p_0+s j$, where $p_0=1+s(\lfloor(P-1)/s\rfloor+1)$ and $j=0,1,\ldots$. Replacing them by all progression integers is conservative.

Choose $Q=256$. For an integer $x>0$, write $b=\lfloor\log_2 x\rfloor$ and $n=\lfloor256x/2^b\rfloor\in[256,511]$. Store $t_n=\lfloor\log_2(n^{256})\rfloor-2048$ using exact integer bit length. Then $Qb+t_n\le Q\log_2 x$. For a progression prefix use successive blocks of sizes $1,1,2,4,8,\ldots$, charging every member the log lower bound for the first member. This gives a monotone lower bound on log of the prefix product. Add the log lower bounds of the known primes. If the sum reaches $Q(\varphi(d)+2)$, that many unknown primes are impossible; the remaining integer budget is $Q(\varphi(d)+2)-K_{\mathrm{log,lb}}-1$. Greedy prefix consumption produces a conservative integer count $c_d$.

Let $n_e$ count the known primes $5\le p\le P$ of joint order $e$, computed by a linear sieve and modular order reduction. At scale $S=10^{12}$ a safe integer bound is

$$
B(L)=\sum_{d\mid L}\left(\left\lceil \frac{S n_d}{d}\right\rceil+\left\lceil \frac{S c_d}{d}\right\rceil\right).
$$

Known classes contribute at most $1/e_p$ each, unknown rows at most $1/d$. Every $L$ with $B(L)<S$ is excluded, independently of offsets and indices. For $N=7,000,000$, $P=14,000,000$, modular products are below $P^2<2^{64}$, and the tested sieve caps fit uint64. Unresolved rows are not certified by this specific bound.

Reproduce: `g++ -std=c++17 -O3 exact_stageA.cpp -o exact_stageA && ./exact_stageA 7000000`. See `stageA.log` and `unclosed.tsv`; all results use integer arithmetic.
