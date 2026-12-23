# Independent sparse-prime extension council
**PASS within the stated pure fixed-period scope.** Let L0 be a previously excluded period and q≥1000 an odd prime not dividing L0. Every active prime p has q|e_p|p−1 and p>3. Thus p=1+2qh>5. Exactly 8 classes of h modulo 15 satisfy gcd(1+2qh,15)=1. For the j-th ordered admissible h, h_j≥j and j≤8(h_j/15+1), hence h_j≥15(j−8)/8. With q such primes,

```math
\prod_{j=1}^q h_j\ge 8!(15/8)^{q-8}(q-8)!=\frac{q!(15/8)^{q-8}}{\binom{q}{8}}.
```

Using `log(q!) > integral_1^q log x dx` gives $q!>(q/e)^q>(4q/11)^q$. Since each p_j>2q h_j, their product strictly exceeds $((15/11)q^2)^q$ divided by $(15/8)^8\binom q8$. That denominator is at most (2q)^8, itself less than (9/8)^q for q≥1000; exact base and strict induction were independently checked. Therefore the product exceeds $((40/33)q^2)^q$, which is at least $2^{qL_0}$ when $q^2\ge(33/40)2^{L_0}$. All the distinct p_j divide $2^{qL_0}-1$, contradiction. This excludes q or more q-active primes, not necessarily every active prime. Their lines on any last-q fibre cannot cover all q² points because fewer than q lines have at most q(q−1) points. Deleting them preserves a hypothetical cover, which would contradict the exclusion at L0.

The corrected wheel-GCD criterion uses support removal from the full joint gcd; the gcd of the two cyclotomic quotients would be unsafe if only one individual order involves q. Producer's explicit correction is essential. Independently verified by saturated gcd power rather than repeated division. Every actual q-active prime is in the wheel progression; a trial-wheel prime itself is allowed, and the product of the first q admissible candidates is a lower bound even if some candidates are composite.

The four corrected power-wheel examples (L0,q)=(6,7),(12,43),(18,349),(24,2791) and four gcd-wheel examples (6,5),(12,5),(18,5),(24,7) all pass. Base prime supports freshly obtained by trial factorization of full exact gcd, minimal orders by direct testing of divisors; density 1/6,1/2,2/9,1/2. These concrete examples do not themselves strengthen the existing 35k theorem. The uniform threshold improves the previous sufficient sparse-extension threshold by scale $\sqrt{11/20}$, but q≥1000 and q∤L0 remain required; no claim about all squarefree or smooth periods, unrestricted hybrid covers, or a solution of Erdős #203.

Replay: python3 -B -O check.py.
