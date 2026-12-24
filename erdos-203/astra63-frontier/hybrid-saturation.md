# Transport of a full-order distortion certificate to standard hybrid covers

**Results.** A finite hybrid of fixed-prime hit cosets and standard polynomial-factorization cells must use at least two primes with $e_p<p-1$. If $m$ is a cube it must use at least four. These are necessary conditions in the specified model, not a compositeness classification for Erdős #203.

A standard odd cell is $q\mathbb Z^2$ with $q$ an odd prime and $m$ a $q$-th power; the standard fourth-power cell is $(2,0)+4\mathbb Z^2$. It suffices to treat the full cells rather than subsets. The [finite-period reduction](hybrid.md) lets us ignore odd cell moduli absent from the finite fixed-prime period when proving noncoverage; any positive residual mod that period remains positive after all those additional cells, even for $m=1$.

## Transport of the moment bounds

At an active odd primary coordinate $q$, use the uniform reference conditioned away from the origin mod $q$ before applying the usual BBMST kernel (at 3 this is a change of the base). For a full-order prime, or more generally if $q\nmid(p-1)/e_p$ when $q\mid e_p$, a nonempty hit has primitive linear form with right-hand side divisible by $q$. Indeed its target is $-m^{-1}$, a $q$-th power, and saturation identifies the $q$-primary subgroup of the generated group with that of the field. The projected mod-$q$ line therefore contains the origin, even if its full higher-order offset is nonzero.

A saturated hit of primary index $q^j$ has new reference mass $(q/(q+1))q^{-j}$. All points on its projected line have equal lifts; one of the $q$ points is erased and the entire plane is renormalized by $q^2/(q^2-1)$. A transverse pair has no intersection in the new reference, since its projected lines meet only at the deleted origin. A nontransverse pair can be bounded by the smaller individual mass. Thus **each old pair majorant** is valid under the modified reference. This does not assert that arbitrary actual intersection masses decrease. Earlier kernels still cost at most one density factor relative to the new reference when a pair constrains their coordinate. The current-stage square bound uses its individual masses, also no larger. The old wheel, signed analytic complements of the majorants, and infinite suffix are therefore valid unchanged.

If the fourth-power cell is active, it is contained in the $p=5$ hit with target $-1$. When $5\mid m$ or 5 is absent, add this hit as a dummy base row. Otherwise $m\equiv1\bmod5$ so it is the genuine hit. Its overlap is included in the base count, not charged again.

## Base and one-exception transfer

For noncubes leave the uniform base and its old worst-offset count unchanged. For cubes, count on the mod-144 base restricted to 18,432 points off the 3-origin. Among genuine base rows of order at most $10^6$, use $3/(4e)$ when $3\mid e$ and $1/e$ otherwise; retain the old geometric order tail without reduction. Insert the 5-anchor first and the anchors 7, 13, 17 and 37 after it. Their guaranteed respective pair overlaps with 5 are $1/32,1/64,1/64,1/192$, verified over all allowed targets; where absent use dummy cosets with cube target. Each overlap is deducted only once, from its corresponding new row. The resulting base bound is $15870684463/30958682112$, smaller than the old bound $0.569444984779096$ by $s=0.05680415576756\ldots$.

An arbitrary exceptional row costs at most $(3/2)w(e)$ before special deletions, since $`\prod_{q\mid e,\,q\ \text{odd}}q^2/(q^2-1)\le\prod_{n\ge3}n^2/(n^2-1)=3/2`$. Using the old full-order bound $B=0.9705983506762959$, the exact enlarged GCD test under threshold $2(1-B)/3$ leaves six rows. They are 23, 47, 71, 73, 97 and 431. All are saturated at every odd divisor of their joint order, so all actually cost at most $w(e)$. Only 23, 47 and 71 survive the direct comparison to $1-B$.

Delete the projected line of 23 at 11, or of 47 at 23. If the algebraic cell there is active, its origin is already in the deleted line by saturation. The resulting references are precisely those already bounded by the old projection caps. For 71, the old conditional deletion at 7 is triggered by its line at 5. If 7 is active, the deletion on triggered fibres already removes the origin, and on untriggered fibres the algebraic conditioning does not raise the pure full-order majorants. The trigger retains the cap $20/71$ since at an active 5 its homogeneous projected line has no higher reference mass. Reverse CRT integration therefore gives the original conditional factors, including for pairs constraining both 5 and 7. This yields the old bounds $D=0.9971685603074600$, $E=0.9794970318103465$, and $G=0.9933157370969393$, for deleting 23, 47, and 71 respectively, even if we conservatively charge the bigger old base. This proves the general two-exception necessity.

## Cube case with three exceptional primes

Let $O=100/3569$. Even after *all* three special deletions, an arbitrary outsider costs at most $w(e)$ times $(3/2)(7/6)(11/10)(23/22)$. Apply the exact GCD test with threshold $O$ divided by this product. Among the nine candidates, the six outsiders 73, 431, 97, 601, 167, and 191 are saturated at their odd divisors and constrain none of 7, 11 or 23. Their cost is at most $O$ under every recipe. This uses the actual unchanged reference at 5, not a blanket conditional marginal inflation.

Combine special deletions using the existing nonnegative stage-increment bounds $D-B$ and $E-B$, with an increment multiplied by earlier caps. The numbers $D,E$ were constructed by adding directed upper increments to the same $B$ in the old replay, so these differences are valid upper increments, not differences between unrelated upper estimates. The five upper bounds for at most three exception rows, before subtracting the cube base gain $s$, are

```math
B+3O,\quad D+2O,\quad D+\tfrac{11}{10}(E-B)+O,\quad
G+\tfrac76(D-B)+O,\quad G+\tfrac76(D-B)+\tfrac{77}{60}(E-B).
```

These handle zero specials, one special, two without 71, two with 71, and all three specials. All are below 1 after subtracting $s$; the largest is exactly $16823445012698022905798327/16859670480000000000000000 <1$. Replay with python3 verify_hybrid_saturation.py in this directory. The script checks the new local counts and numerical gates against the old exact full-order and conditional certificates; this is a mathematical transport, not a newly fit distortion schedule.
