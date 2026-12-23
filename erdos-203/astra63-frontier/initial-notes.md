# Erdős #203: two research notes (12 December 2026)

These are restricted results, not a solution of #203. The two directions were tested separately with GPT‑6.3 Astra, then replayed in Python.

## 1. Constructive YES for any finite collection of whole rays and both axes

**Proposition.** Given a finite list of integer pairs `(a,b)` with both entries positive, there is an arithmetic progression of positive integers `m` coprime to 6 such that `m 2^k 3^l + 1` is composite on both nonnegative coordinate axes and on every ray `(k,l)=(an,bn), n >= 0` on the list.

Use the reserved primes 257, 241, 673, requiring respectively `m = 256, 16, 417` modulo them. Require `m = 1 mod lcm(6,5,17,97)`. These conditions cover the 3-axis by parity, and the 2-axis as follows:

- Multiples of 16: modulo 257.
- Odd k, k = 2 mod 4, and k = 4 mod 8: modulo 3, 5, and 17, respectively.
- The remaining k are 8, 24, or 40 mod 48: modulo 241, 97, and 673, respectively.

For a mixed ray write `B=2^a 3^b`. Multiples of 256 in n are covered by 257. Otherwise write `n=2^j u` with u odd and `0 <= j <= 7`. Let `D` be the cofactor of `B^(2^j)+1` left after removing every power of the three reserved primes. The lemma below gives `D>1`. Requiring `m=1 mod D` makes `D` divide the term for every such n. All these congruences of residue 1 can be combined by lcm, regardless of shared factors; this lcm is coprime to the three reserved primes. Apply CRT and choose m above every divisor used so all divisors are proper. Every larger representative of the progression also works.

**Cofactor lemma (exact finite residue certificate).** No integer `2^A 3^B+1`, with `A,B>=1`, is supported on `{257,241,673}`. If it were, its factorization would be `257^(2x)241^y673^z`, because reduction modulo 3 forces an even exponent on 257. Modulo `W=5*7*13*19*37*181=57895565`, all five bases 2, 3, 257, 241, 673 have orders dividing 180. Thus on the left exhaust A,B modulo 180; on the right exhaust x modulo 90 and y,z modulo 180. The two computed residue sets have sizes 6,480 and 116,640, with empty intersection. See `verify_ray_progression.py`.

**Replay.** The sample with all 43 primitive mixed directions with coordinates <=8 uses 344 cofactor rows, proves both full axes plus all 43 infinite rays, and has a 119,808-bit representative. This is not another sampled MaxSAT coverage score.

**Barrier.** The quantifiers are “for every finite set of rays, there exists an m.” One fixed m for every ray does not follow. In fact this recipe's full-cofactor congruences cannot be imposed on a single positive m simultaneously: set j=0 and take `B=6^t` for positive multiples t of `lcm(256,240,672)`. Then `B=1` modulo each reserved prime, so the untouched cofactors `B+1` are unbounded. Their simultaneous residue-1 requirements force `m=1`, inconsistent with `m=-1 mod 257`. This does not rule out choosing smaller factors or different phases. There is also an explicit hole for **any finite prime list with these same phases**. Take k a positive common multiple of the multiplicative orders of 2 at all odd primes on that list (including the three reserved primes), and take l=1. Every nonreserved odd prime with m=1 has residue 4; the three reserved residues of the expression are -2, 49, 1252, none zero modulo its respective prime. The expression is odd. Thus adding more residue-1 divisors cannot complete this design. For a fixed progression m=m0+Hn constructed above, the integers 3*2^k*(m0+Hn)+1 form a reduced residue class modulo 3*2^k*H; Dirichlet gives infinitely many n for which this particular expression is prime. This does not show that every m in the progression fails.

**Phase obstruction for any finite pure cover.** At any translated origin (u,v), at least **six** covering primes p>=5 must have `m*2^u*3^v != 1 mod p`. For a usable prime write `h_p = -1/(m*2^u*3^v)` in the field, and take `h_p=-1` if absent or unusable (this relaxation only adds possible hits). A multiplier x is hit if x equals h_p. Realize any of the tested rational 2,3-monomials by shifting their exponents into the nonnegative quadrant by common periods. A nonunity phase is needed at p whenever x+1 is nonzero modulo p.

- When h5 is 1, 2, or 3, respectively use `{1/2,1/4,3/2,2/3,9/16}`, `{1,1/2,1/4,3/2,2/3}`, or `{1,2,3/2,4,2/3}`. Each list avoids h5, and all numerators of x+1 and x-y for distinct tests are supported on 2,3,5. This forces five distinct nonunity primes above 5, in addition to 5.
- When h5=-1 but h7!=-1, use `{1,1/2,2,3,1/3,3/4}`. The six elements avoid h5, and are distinct modulo 7. The analogous numerators are supported on 2,3,5,7. At least five require distinct nonunity primes above 7, in addition to 7.
- When h5=h7=-1, use `{1,2,3,1/2,1/3,8,1/8}`. All x+1 have 2,3-smooth numerators. Above 7, the only collisions are at 23, for the pairs (3,1/8) and (8,1/3); their residues are distinct, so at most one pair can share a covering prime. This forces six distinct nonunity primes.

This is a condition on phases, not on whether p has full joint order. The table is checked in `check_phase_obstruction.py`. No priority in the literature is claimed.

**Next experiment:** allow new phases and search directly against that whole missed residue class (plus other exact holes), using finite quotient certificates rather than random holdout.

**Hybrid variant.** The same ray result can use m=t^8: take t=1 modulo the combined residue-1 modulus, and t=2,22,16 at 257,241,673 respectively. Their eighth powers have the required residues. More generally m=t^(8r) when gcd(r,6)=1: raise those root residues to an integer u with ur=1 mod 6 (the required residues have orders dividing 6). This adds the standard Sophie Germain cell and the cells qZ² for prime q dividing r, but does not cover the entire quadrant.

## 2. Joint top-fibre peeling for finite pure covers

Work modulo an exponent period $N$. For distinct primes $q,r$ dividing $N$, let $T_q$ and $T_r$ be the hits whose joint orders use the top $q$-adic and $r$-adic exponents of $N$, respectively. Fix a point modulo $N/(qr)$ escaping all hits outside their union. On its lift, use the $r$ top digit first. Among the $r^2$ possible $r$-points, at most $br$ are forbidden by the $b=|T_r\setminus T_q|$ $r$-only rows; here $b<r$. Each of the $c=|T_q\cap T_r|$ mixed rows can activate on at most $r$ of the remaining points. Some remaining point therefore activates at most $\lfloor c/(r-b)\rfloor$ mixed rows. On that point the $q$-stage faces at most $a+\lfloor c/(r-b)\rfloor$ lines for $a=|T_q\setminus T_r|$. Once the original base point has been fixed, a nonempty active top-digit condition is an affine line because its prime-primary character at the last digit is nontrivial.

Thus both levels can be peeled together if this number is less than q. The threshold rises to q+1 if no q-direction has q available lines: any q lines covering q² points would have to be pairwise disjoint and hence parallel. No independence of the two hit assignments is used; the r-digit is explicitly selected before the q-digit.

**Concrete mechanism/conditional corollary.** Put `G={11,31,61,71,487,4861,9721,19441}`. For arbitrary additional primes whose orders are not divisible by 5 or 243, augment the period if necessary to accommodate the full G. The top q=5 and r=3 digit sets have a=4, b=1, c=3 in the full G. There are at most two 5-lines in any direction, so `4+floor(3/2)=5<6`. Both blocks are removable even though neither passes the basic individual count test (there are seven 5-top rows and four 3-top rows). Consequently a pool consisting of any subset of G plus such additional primes, at most one of the additional primes being non-full-order, cannot cover: after peeling, apply the pinned [at-least-two non-full-order result](https://github.com/tuanngocfun/open_solving/commit/d4597fdf43f03af44c96cf48bbca7fa2e7794646). One may pad missing G rows with arbitrary offsets, prove noncoverage of that larger pool, and pass to subsets. This is an unrestricted-order but specially shaped obstruction, not an exclusion of arbitrary pools with two or more exceptional primes.

The dense regression in the script starts from primes through 500,000 that obey this template, retaining also p=23. It prunes candidate rows at sparse top digits other than 3 and 5 solely to generate a harder test pool. The resulting 1,804 rows have total reciprocal joint order ≥1.332699210, maximum order 499,902, and four non-full-order primes. Every simple top-digit line count passes, yet the double peel plus the pinned theorem excludes it.

`check_top_fiber.py` verifies the prime orders and directions in G and separately checks small top-digit GCD filters and affine-plane examples.

## Reproduce

Run both Python 3 scripts (without `-O`, so that assertions are enabled). For the 43-ray example:

```sh
python3 verify_ray_progression.py $(python3 -c 'from math import gcd; print(" ".join(f"{i},{j}" for i in range(1,9) for j in range(1,9) if gcd(i,j)==1))')
python3 check_top_fiber.py
```
