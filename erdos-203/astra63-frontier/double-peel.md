# Direction-sensitive simultaneous two-coordinate peeling

Take a finite family of prime-hit cosets, with exponent period $N$ divisible by distinct odd primes $q,r$; use any common multiple of their joint orders $e_p$. A **top** $q$-row has $v_q(e_p)=v_q(N)>0$. Likewise for $r$; these are last CRT digits of the orders, not separate exponent axes. Count $a$ top $q$-only rows, $b$ top $r$-only rows, and $c$ top at both. Assume $b<r$.

Fix an arbitrary point modulo $N/(qr)$ escaping all rows outside these two top sets. One can then vary the last $q$-digit over $\mathbb F_q^2$ and the last $r$-digit over $\mathbb F_r^2$. If a row has a top coordinate, its primitive cyclic character induces one affine line in that digit, or an empty hit if it cannot activate given the other fixed digits. A mixed row's condition is a conjunction of the two affine conditions by CRT. These facts are independent of the choice of affine offsets.

Avoid the $b$ $r$-only rows first. There are at least $r(r-b)$ remaining $r$-points. The sum over these points of the number of activated mixed rows is at most $rc$. Hence if $a+\lfloor c/(r-b)\rfloor<q$, one of these points leaves fewer than $q$ candidate lines on the $q$-plane and admits an escape. The threshold increases to $q+1$ when fewer than $q$ available rows have any one $q$-direction: $q$ lines can cover $q^2$ points only if pairwise disjoint, hence parallel.

## A rare-direction inequality

Suppose no $q$-parallel pencil is possible as above, and a particular $q$-direction $D$ is represented by no $q$-only row and at most $t$ mixed rows. Put $B=(3q+1)/2$. On at most $rt$ remaining $r$-points, direction $D$ might be active, and even then a full $q$-fibre cover would need at least $q+1$ active rows. Otherwise it would need at least $B$ rows: adding the line at infinity and dualizing gives a blocking set; a projective line in that set would correspond either to a parallel pencil or, because $D$ is absent, an impossible all-direction finite pencil. Apply [Blokhuis's bound](https://research.tue.nl/en/publications/on-the-size-of-a-blocking-set-in-pg2p/) for a nontrivial blocking set. One may count rows rather than distinct lines, since rows can only overcount. In the degenerate case $a\ge B$, the strict inequality below cannot hold, so assume $a<B$.

Summing necessary mixed-row activations on all surviving $r$-points gives the condition for a cover:

```math
c+(B-q-1)t \ge (B-a)(r-b).
```

Indeed the required total is at least $(B-a)|S|-(B-q-1)rt$, and the actual total is at most $rc$. A strict reverse inequality therefore lifts **every** escape of the lower family to an escape of the original one. This is a proof for all offsets, not an enumeration over a fixed choice of $m$.

## Actual block: 23, 47 and 328 other non-full-order primes

Use $q=23$, $r=11$. The primes 47 and 23 have orders 23 and 11 respectively; they give $a=b=1$. The reproduced list of 328 primes in `check_mixed_block.py` has $v_{11}(e_p)=v_{23}(e_p)=1$, $3,5\nmid e_p$, with both bases squares and hence $e_p<p-1$. Each is determined by a deterministic scan, not a presumed existence theorem. Their sum is 2,260,093,856; the largest is 13,916,519. Every direction is present and the $q$-direction with label infinity has exactly one mixed row and no $q$-only row. No direction has 23 rows. Then

```math
328+(35-24)\cdot1=339<340=(35-1)(11-1).
```

The raw line counts are both 329. The crude joint count also fails; the conditional reference mass sum is $(11+23+328)/(11\cdot23)>1$ when all rows are active in the lower digits.

Combine this block with the disjoint $(5,3^5)$ block $`G=\{11,31,61,71,487,4861,9721,19441\}`$ verified in [the initial notes](initial-notes.md). Its orders are coprime to 11 and 23; the new block has orders coprime to 3 and 5. A pool may contain any subset of both blocks, plus any finite additional background with orders not divisible by $(5,11,23,3^5)$, at most one of those background primes non-full-order. Add unused dummy rows for missing block primes (proving noncoverage of the larger family suffices). The two block peels remove all block rows. The remaining background is excluded by the previously proved [two-exception necessity at d4597fd](https://github.com/tuanngocfun/open_solving/commit/d4597fdf43f03af44c96cf48bbca7fa2e7794646). In particular the combined fixed pool permits 333 non-full-order rows, including all of 23, 47 and 71.

**Scope and analytic tail.** The background has no upper bound on $p$ or $e_p$. Its unbounded contribution after projection is controlled by d4597fd, not by extrapolating the 1,804-row test. This does not permit arbitrary additional rows at the protected levels or two further non-full-order background primes. The remaining 64 pairs from `242f74a`, including 50 touching the cluster, are not thereby resolved for arbitrary full-order backgrounds.

**Testable next question.** Can one combine the rare-direction inequality with an offset-uniform weighted estimate for extra top-level rows admitted by the full-order tail, rather than imposing their absence? Until that estimate closes strictly, do not claim the unrestricted two-exception upgrade.
