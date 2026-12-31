# Independent conditional stripe mass theorem — scope and finite oracle

**PASS for W92's arithmetic formula under its explicit hypotheses.** This is a mathematical derivation and small exhaustive oracle, not an extra finite exclusion and not global Erdős #203 clearance.

## Derivation

Let $L>0$ be an integer, $q\mid L$ prime, and $n=(u,v)\ne(0,0)\pmod q$. Work on the finite exponent group $A=(\mathbb Z/L\mathbb Z)^2$, with the uniform measure. Define

$$\ell(a,b)=ua+vb\pmod q.$$

Since $q\mid L$, this is a well-defined surjection; each stripe has size $L^2/q$.

For a prime $p\ge5$ dividing the **true** joint GCD, $2^L=3^L=1\pmod p$. Let $e=\mathrm{lcm}(\operatorname{ord}_p(2),\operatorname{ord}_p(3))$, so $e\mid L$, and $T=\langle 2,3\rangle\subseteq\mathbb F_p^\times$ has order $e$. The map $\phi_p(a,b)=2^a3^b\pmod p$ surjects onto $T$. For any integer multiplier $m$, its event $E_p=\{(a,b):m\phi_p(a,b)+1=0\pmod p\}$ is empty if $m=0\pmod p$ or $-m^{-1}\notin T$; otherwise it is one fiber of size $L^2/e$. In every case its unconditioned density is at most $1/e$.

If $q\mid e$, the map $\phi_p^{e/q}$ is a surjection onto the order-$q$ subgroup and is represented by a nonzero linear functional $\ell_p$ on $A\bmod q$. Its canonical normal is exactly that computed by W92 direction(p,e,q): set $g_2=2^{e/q},g_3=3^{e/q}\pmod p$; when $g_2\ne1$ find the unique $j\in\mathbb F_q$ with $g_2^j=g_3$, giving normal $(1,j)$; otherwise use $(0,1)$. Alignment with $n$ is equivalent to $g_2^{-v} g_3^u=1$. For aligned $p$, every nonempty fiber $E_p$ lies wholly in one stripe. If $q\nmid e$, no size-$q$ quotient of $T$ exists. If $q\mid e$ but the normals are not proportional, then the stripe map does not factor through $\phi_p$. In either nonaligned case the restriction of $\ell$ to $\ker\phi_p$ is surjective onto $\mathbb F_q$: if trivial it would factor through $T$, and otherwise its image is the entire prime order group. Hence each nonempty fiber distributes equally among all $q$ stripes.

Choose $k<q$, $k\ge1$, and at most $k$ **distinct aligned primes**, with exact joint orders. There is a set of $k$ stripes containing the support stripes of all their nonempty events (overlap only helps; fill spare stripes arbitrarily). Retain the $q-k$ remaining stripes. On this nonempty conditional domain:

- Selected events contribute zero.
- Unaligned events, including $q\nmid e$, have density at most $1/e$ (exact if nonempty).
- Other aligned events contribute at most $q/((q-k)e)$, attaining equality if their support stripe is retained.

Writing $M$ for the sum of $1/e$ over known distinct primes, $W$ for that sum over aligned primes, and $s$ for that sum over selected primes, the resulting union bound is

$$ B_{\rm known}=M-W+\frac{q}{q-k}(W-s). $$

For residual bins with at most $c_d$ distinct primes of exact joint order $d\mid L$, the conditional contribution is bounded by $c_d/d$ if $q\nmid d$, and $q c_d/((q-k)d)$ if $q\mid d$. This is exactly the W92 formula. Its strict total below one excludes full cover in that specified finite-period model for every multiplier, because the retained domain contains some uncovered point. It does **not** claim that the residual prime assignment has been factored, that the original arithmetic transfer is proven, or that the underlying infinite problem is solved.

The proof allows fewer than $k$ selected primes, unlike an artificial exact-count requirement. It necessarily requires $q\mid L$, nonzero normal mod $q$, $0\le k<q$, distinct aligned selected primes, and validated full GCD/factor support. W95 real-row verifier checks normal and alignment but omits a direct $q\mid L$ check. If $q\nmid L$, all exact orders divide $L$, hence none are divisible by $q$ and no aligned selections can exist; the numeric expression degenerates to a global bound, not a valid stripe certificate. Require $q\mid L$ explicitly.

## Executed independent enumeration

Enumerated $2\le L\le24$, primes 5,7,11,13,17,19,23,29,31,37,41,43 whose two base powers equal one, and every $q\in\{2,3,5,7\}$ dividing $L$. For every projective normal, construct $\phi_p(a,b)$ by direct powers over all $L^2$ points; determine $e$ by first simultaneous exponent and compute the stripe count for every image element. Test every $k=1,\dots,q-1$ and every $k$-subset of omitted stripes. All 105 group-normal tests, 851 nonempty cosets (212 aligned), and 6,918 stripe-omission tests matched the formulas above exactly using rational arithmetic.

Fresh-helper scope control: on $L=12$ with true GCD $455=5\cdot7\cdot13$, multiplier $m=-1$ and retained stripe $b\equiv0\pmod2$, independent enumeration gives conditional event sizes 18,24,6 over 72 points for primes 5,7,13. Thus the sum is $1/4+1/3+1/12=2/3$, versus unconditional $1/2$. W95 fresh helper's known mass is unconditional, so it cannot describe a conditional stripe bound. Because its residual scaling only inflates the global residual upper bound for valid $q,k$, its resulting expression remains a safe *global* mass upper bound **if** true GCD and all factor assumptions are independently established. Do not advertise conditioned proof semantics for that helper.

No evidence in this review adds an ID to 160/557, clears Batch 1B, or resolves original Issue #4.
