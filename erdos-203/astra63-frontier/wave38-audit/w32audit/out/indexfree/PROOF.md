# Factorization-free, index-free q-layer direction capacities
**Scope:** pure finite periodic covering systems. No claim of global nonexistence or of resolving Erdős #203. Unlike a finite prime census, each bound includes **all primes of the indicated orders**, without a bound on p or $i_p=(p-1)/e_p$.

Let q be a prime appearing in an inclusion-minimal finite cover. Let $M=\max_p v_q(e_p)\ge1$. Fix all non-q CRT coordinates and the q-primary coordinates modulo $q^{M-1}$ in a fibre not covered by lower-depth rows; such a fibre exists by inclusion-minimality. Each maximal-depth hitting row is either empty or an affine line on the last-digit $\mathbb F_q^2$. Hence its direction multiset must be capable of covering $\mathbb F_q^2$. We give arithmetical capacity bounds on the number of possible rows in each direction when the maximal-layer orders have form $e=q^M s$ with $1\le s\le B$ and $\gcd(q,s)=1$.

## Primitive common-divisor support
Put $G_e=\gcd(2^e-1,3^e-1)$. Every prime p dividing G_e exceeds 3, and its joint order e_p divides e. For each prime divisor r of e, repeatedly divide out the gcd with $G_{e/r}$ until coprime. Explicitly start P=G_e, and repeat $P\leftarrow P/\gcd(P,G_{e/r})$ while $\gcd>1$. The resulting positive integer $P_e$ has **exactly** the prime support $`\{p\gt 3:e_p=e\}`$, because e_p<e iff e_p divides e/r for at least one prime $r\mid e$. No factorization of P_e or G_e is necessary, and e itself can be trial-divided. Every prime divisor of P_e satisfies p≡1 (mod e), in particular p≥e+1.

The number of distinct primes of order e is bounded above by $\lfloor\log_{e+1}(P_e)\rfloor$. This is conservative when a prime factor appears with a higher exponent. Distinctness of rows follows from the pure model assigning only one congruence target for each p. There is no prime/index cutoff in the support construction.

## Exact projective direction support
A primitive normal $\sigma=(u,v)$ in $\mathbb F_q^2$ is defined projectively by the q-th roots of unity $2^{e/q},3^{e/q}\pmod p$; at least one is nontrivial. Pick a nonzero integer vector (a,b) satisfying $ua+vb=0\pmod q$, primitive over the integers and nonzero mod q. Define

$$
R_{e,\sigma}=\left|2^{(e/q)a_+}3^{(e/q)b_+}-2^{(e/q)a_-}3^{(e/q)b_-}\right|>0.
$$

Nonzero follows from unique prime factorization. Then $p\mid R$ iff the q-primary normal is σ: the annihilator of a nonzero vector mod q is a single projective normal. Thus $P_{e,\sigma}=\gcd(P_e,R_{e,\sigma})$ has exactly the prime support of order-e primes of that normal, pairwise disjoint over σ. Taking one relation vector per σ is enough; factors may occur at lower powers than in P_e, which cannot invalidate a distinct-prime-count bound. The exact implementation checks pairwise gcd=1 and proves the union of prime supports covers P_e via repeated gcd stripping.

Define capacity

```math
C_\sigma(q,M,B)=\sum_{\substack{1\le s\le B\\q\nmid s}}
  \left\lfloor\log_{q^M s+1}\gcd(P_{q^Ms},R_{q^Ms,\sigma})\right\rfloor.
```

Each logarithm is computed by repeated integer division. The upper-enlarged histogram includes all genuine maximal-depth rows, even primes too large to enumerate.

Optional elementary analytic bound: among the $(\lfloor\sqrt q\rfloor+1)^2$ vectors in $[0,\lfloor\sqrt q\rfloor]^2$ two have equal σ dot product mod q. Their difference is a short annihilator, and dividing by its common gcd preserves its nonzero mod-q annihilator. For fixed s, each prime in σ divides R_{e,σ} and is >q^M. Thus

$$
 C_\sigma < \frac{q^{M-1}T_B H_\sigma}{M\log q},
 \quad T_B=B(B+1)/2,\quad
 H_\sigma=\max(a_+\log2+b_+\log3,a_-\log2+b_-\log3)
 \le\lfloor\sqrt q\rfloor\log6,
$$

This inequality also holds for the integer capacity sum since $\gcd(P_e,R)\le R<\exp((e/q)H_\sigma)$ for each allowable s, and Hσ>0. For M=1 and $q>6^{BL}$, every direction with a relation $|a|,|b|\le L$ has no primes, by R<q. The effect may be modest for large M; no summability follows.

## Geometry coupling
If there is a no-cover certificate for the upper-enlarged histogram of capacities (area count, direction-count, Jamison, or central homogeneous polynomial coefficient in the previous peeling proof), every actual subfamily also fails, since a cover could be enlarged arbitrarily by extra lines. This contradicts the required full fibre in an inclusion-minimal cover. Hence for such q,M,B some actual maximal-layer order must have cofactor s>B, with no prime/index assumption.

The polynomial test checks a nonzero coefficient $[X^jY^{N-j}]H$ modulo q with both degrees<q, where $H=\prod_{m<q}(X+mY)^{C_m} Y^{C_q}$, $N=\sum C_m$. If a cover existed, the affine product would vanish on the grid; reducing each variable by $X^q-X$ and $Y^q-Y$ cannot cancel a surviving degree-N coefficient. No offsets or independence needed.

## Exact diagnostic examples
All arithmetic and witness coefficients reproduced in pilot_structural.jsonl (not finite prime enumerations).
- q=5,M=1,B=12: raw gcd count cap=11, primitive count cap=5, direction cap N=5 and maxdir=2. Direction criterion rules out entire layer.
- q=11,M=1,B=60: raw cap 62, primitive cap 12, maxdir=2, D=6, N=12. Direction/Jamison rules out layer.
- q=13,M=2,B=60: raw cap 109, primitive cap 16, maxdir=3,D=12. Jamison and polynomial both rule out layer.
- **q=11,M=1,B=88**: capacity histogram (2,3,0,0,0,1,3,0,2,3,2,2), N=18; count, maxdir, and Jamison criteria all fail; polynomial coefficient $[X^8Y^{10}]=8\pmod{11}$ rules out layer.
- **q=13,M=1,B=116**: capacity histogram (3,1,4,2,3,1,2,1,0,3,1,2,1,0), N=24; count, maxdir, and Jamison all fail; polynomial coefficient $[X^{12}Y^{12}]=4\pmod{13}$ rules out layer.

Consequently any inclusion-minimal pure cover whose largest 11-adic valuation equals 1 must have a maximal 11-layer row e=11s with s>88; analogous 13-layer M=1 has s>116. This local necessary condition is independent of prime cutoff, but allows arbitrarily large cofactors/depths. No numerical global-ledger debit.

Replay:
```sh
python3 -B -O directional_capacity.py --q 11 --M 1 --B 88
python3 -B -O directional_capacity.py --q 13 --M 1 --B 116
```
