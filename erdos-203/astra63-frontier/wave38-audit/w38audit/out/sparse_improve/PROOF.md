# Stronger sparse-prime extension theorem (all indices)

## Scope
Let e_p be the joint order of 2,3 modulo prime p>3 and let L0 be an already excluded finite pure period universe. We study period q L0 for odd prime q not dividing L0. Neither a bound on p nor an index bound appears. This does not solve arbitrary pure periodic covering, hybrid covering or Erdős #203.

## Exact wheel upper certificate
All q-active candidates have e_p divisible by q and dividing q L0. They divide $G=\gcd(2^{qL_0}-1,3^{qL_0}-1)$, but do not divide $G_0=\gcd(2^{L_0}-1,3^{L_0}-1)$. The safe integer is G stripped of the full support of G0. A product of q distinct candidates would divide that stripped G. Wheel lower product first q positive h with p=1+2qh satisfying trial divisibility exclusions (allow p equal wheel prime) therefore tests the stripped G. The same product comparison against $2^{qL_0}-1$ is a simple universally valid upper bound. **Do not** compare against the gcd of the separate power quotients: an individual order may divide L0 while the joint order does not.

## Uniform theorem
If $q\ge1000$ and $q^2\ge(33/40)\cdot2^{L_0}$, then qL0 is excluded.
Suppose q distinct q-active primes are sorted $p_j=1+2qh_j$. They are greater than 3 and 5, hence h occupies precisely eight permissible residue classes modulo 15 under the wheel. In particular h_j >= j and h_j >= 15(j-8)/8 for j>8. Consequently

```math
\prod_{j=1}^q h_j\ge\frac{q!(15/8)^{q-8}}{\binom{q}{8}}.
```

The elementary integral estimate on factorial yields $q!>(4q/11)^q$ using $\exp(1)<11/4$. Thus

```math
\prod_{j=1}^q p_j>\frac{((15/11)q^2)^q}{(15/8)^8\binom{q}{8}}.
```

The denominator is <= (2q)^8, which is <= (9/8)^q for q>=1000: verify at q=1000 by exact integer powers and induct since $((q+1)/q)^8\le(1001/1000)^8<9/8$. Therefore $\prod_{j=1}^q p_j>((40/33)q^2)^q\ge2^{qL_0}$, contradiction as $\prod_{j=1}^q p_j$ divides $2^{qL_0}-1$. Fewer than q q-active primes can furnish fewer than q affine lines on every maximal q-fibre, so they may be deleted (remaining rows constant along the fibre). An assumed full cover would descend to L0.

The old sufficient threshold $q^2\ge(3/2)\cdot2^{L_0}$ is replaced by $q^2\ge(33/40)\cdot2^{L_0}$ for q>=1000, a threshold factor $\sqrt{11/20}$ (25.84% lower), with no assertion for arbitrary squarefree or smooth periods. As before this iteration applies along extremely sparse prime-extension chains. This is a method improvement; novelty in mathematics literature not investigated.

## Exact finite demonstrations
The script checks the safe wheel product against $2^{qL_0}-1$ and stripped G, never the unsafe quotient gcd. The first scanned primes for which the wheel-product alone exceeds $2^{qL_0}-1$ are q=7,43,349,2791 (versus old sufficient threshold first primes 11,79,631,5021). For the exact stripped G comparison, the first scan successes are q=5,5,5,7. These are individual finite cases, not a uniform threshold inferred from a scan. Base exclusions established by direct GCD factor support and sum(1/e): L0=6 has [6], L0=12 has [4,6,12], L0=18 has [6,18], L0=24 has [4,6,12]. All sums <1.

Replay: python3 -B -O proof_examples.py. No bare asserts. 
