# Perfect-power hybrid covers: exact residual density and essential cells

We consider only the standard polynomial-factorization model in the prior work, not arbitrary integer factorization. The allowed cells are $A_q=q\mathbb Z^2$ for each odd prime $q$ such that $m$ is a $q$-th power, and $A_4=(2,0)+4\mathbb Z^2$ if $m$ is a fourth power. These are the odd-power and Sophie Germain cases of the [binomial criterion (Capelli)](https://bibliotekanauki.pl/articles/1359644.pdf). After removal of finitely many trivial-factor points, the indicated identities certify compositeness on these cells; conclusions about set density do not depend on those points. This argument does not assume that these are all ways a value can be composite.

## Exact density and finite-period reduction

For $m>1$ let $J$ be the maximal exponent such that $m$ is a $J$-th integer power. In growing square boxes the union of the allowed cells has density

```math
1-(1-\mathbf 1_{4\mid J}/16)
  \prod_{\substack{q\mid J\\q\ \text{odd prime}}}(1-q^{-2}).
```

This is just independence of coprime moduli in each exponent coordinate. Its sharp supremum over $m>1$ is $1-15/(2\pi^2)\approx0.240091$ by the Euler product for $\zeta(2)$. It is strict for each fixed $m>1$, and approached by $m=5^{4\prod_{3\le q\le X}q}$ with the product over primes. For $m=1$ all cells are permitted, and the same limiting density holds. In the positive square of side $H$, the upper density error from primes $q>X$ is bounded by $\sum_{q>X}\lfloor H/q\rfloor^2/H^2\le\sum_{n>X}n^{-2}$; axes have density zero.

If a finite fixed-prime family has orders $e_p$, take $L=\operatorname{lcm}(4,\{e_p\})$. Count the $R$ residues in $(\mathbb Z/L)^2$ avoiding the prime hits and active cells of moduli dividing $L$. The exact density avoiding all hits and **all standard algebraic cells** is

```math
\frac{R}{L^2}\prod_{\substack{q\nmid L\\q\ \text{active odd prime}}}(1-q^{-2})
\ \ge\ \frac{8R}{\pi^2 L^2}.
```

Again this follows by CRT followed by the same tail bound even if $m=1$. Thus for questions of full coverage by the standard cells and finitely many fixed primes, the active odd moduli outside $L$ cannot close a hole. For a hybrid using only subsets of the allowed cells, the formula is a **lower bound** on escaped density. Escaped density is not a primality claim: escaping these certificates does not force a value prime.

## Necessary arithmetic for an essential odd cell

**Proposition.** If a hybrid with whole standard algebraic cells covers the exponent lattice and an allowed odd cell $A_q$ is essential (removing it breaks coverage), then at least $2(q-1)$ **distinct** fixed primes $p$ have $q\mid e_p$ and $q^2\mid p-1$. There is no upper bound assumed on $v_q(e_p)$ or $e_p$. Necessity does not establish sufficiency.

**Freeze the other coordinates.** Choose a point escaping every class except $A_q$. Freeze all non-$q$ CRT digits at this point and translate its $q$-primary coordinate to zero. Use modulus $q^A$ with $A\ge1$, large enough for all fixed prime orders. All other algebraic cells are constant on this fibre and absent, since their moduli are coprime to $q$. Any fixed-prime row not imposing a $q$-primary condition is also absent. Every remaining active row is a primitive affine congruence of depth $j=v_q(e_p)\ge1$ and misses zero. If $v_q(e_p)=v_q(p-1)=1$, its hit can only be a line through the origin: the value $-m^{-1}$ is a $q$-th power when the hit is nonempty, and the local map onto the order-$q$ quotient kills $q$-th powers. Thus such a row could not be active while missing the selected origin. All remaining rows satisfy $q^2\mid p-1$.

**Count uncovered base points before lifting.** Let $s$ be the number of active depth-one rows and let $U$ be the nonzero points of $\mathbb F_q^2$ missed by their lines. On a base point in its projected line a depth-$j$ row covers proportion $q^{1-j}$ of the lifts. The projection contains at most $q$ points of $U$, or at most $q-1$ if it goes through the origin. Since all lifts above $U$ must be covered, summing the union bound yields

```math
|U|\le \sum_{j_p\ge2} q^{1-j_p}\bigl(q-\mathbf 1_{\text{projected line passes through zero}}\bigr).
```

**Polynomial bound.** Add one dummy affine line avoiding zero for each point of $U$, through that point. The product of their affine equations and the original $s$ affine equations is nonzero at the origin and zero at all other points of $\mathbb F_q^2$. Reduce it modulo $X^q-X$ and $Y^q-Y$: this does not increase degree and preserves values. The unique polynomial of degree at most $q-1$ in each variable representing this function is $c(1-X^{q-1})(1-Y^{q-1})$ with $c\ne0$. (Uniqueness follows by the univariate root bound in each variable.) Its degree is $2(q-1)$, so $s+|U|\ge2(q-1)$. Combining the bounds gives

```math
s+\sum_{j_p\ge2} q^{1-j_p}\bigl(q-\mathbf 1_{\text{projected line passes through zero}}\bigr)
\ \ge\ 2(q-1).
```

Every summand is at most one. This proves the claim, and gives a stronger weighted necessary test when depth exceeds two or the projected slope goes through zero. A row with $v_q(e_p)=v_q(p-1)$ has projection through zero because $-m^{-1}$ is a $q$-th power. The simple bound is locally sharp without arithmetic restrictions: take the $q-1$ nonzero vertical and $q-1$ nonzero horizontal lines. This is not a claim that those directions and offsets are realizable by Erdős prime rows.

**Two additional filters.** If every active row projects through zero, no depth-one row survives. At every nonzero base point only rows in its direction are available, each contributing at most $1/q$ of its lifts. So at least $q$ deep rows are needed in each of the $q+1$ directions, for at least $q(q+1)$ rows in total.

For a different test, go back to the unshifted fibre, with the selected escape $x=q^r u$, $u$ primitive modulo $q$ (if $x=0$, choose any primitive $u$). An active *homogeneous* congruence containing any of the $q-1$ points $\lambda u$, $1\le\lambda<q$, would also contain $x$, because multiplication by $\lambda$ is invertible. Each inhomogeneous congruence can hit at most one of these points: subtraction of two hits forces its linear part at $u$ to vanish and hence its offset to be zero. Therefore at least $q-1$ distinct usable rows have nonzero full $q$-primary offset. If $m$ is a $q^a$-th power, such rows must have $q^{a+1}\mid p-1$: otherwise the $q$-primary component of $-m^{-1}$ is trivial in the whole multiplicative group. In particular an odd cell is redundant if $a\ge\max_p v_q(p-1)$, regardless of the orders' depths.

**Use in a search.** Drop an odd cell if fewer than $2(q-1)$ eligible primes appear, or if the offset-uniform weight bound fails. Iterate for the remaining cells if helpful. This is a pruning rule independent of the pure two-coordinate tail estimate. The code exhausts the small $q=3$ planes at depths one and two as a control, not as the proof.
