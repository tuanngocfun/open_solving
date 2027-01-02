# Independent council — prime-modulus directional certificate

**PASS within fixed pure finite-period one-coset-per-distinct-prime model.** No new distinct exclusion is claimed.

Let $L$ be a common period for all orders $e_p$ of $H_p=\langle2,3\rangle\subseteq\mathbb F_p^\times$, and $q\mid L$ prime. The normalized conditional mass of one prime's allowed coset is $1/e_p$ on every modulo-$q$ cell if $q\nmid e_p$, or $q/e_p$ on exactly one affine line in $\mathbb F_q^2$ if $q\mid e_p$. If a target is outside $H_p$, it covers nothing, and granting it any coset only relaxes the problem. Surjectivity of $(x,y)\mapsto ax+by\pmod{e_p}$ follows from $\gcd(a,b,e_p)=1$; the projected law follows from its restriction to $q(x,y)$ over each cell and exact equal fiber sizes.

Write $M=\sum_p1/e_p$. Choose a parallel direction class $D$, with $W=\sum_{p\in D}1/e_p$. Select $k$ distinct primes in it with total $S_k$, $1\le k<q$. Whatever offsets are assigned, these primes occupy at most $k$ of the $q$ parallel lines, so one may choose exactly $q-k$ other lines. Denote their union by $A$; it has exactly $q(q-k)$ cells.

* Every prime outside $D$ contributes average at most $1/e_p$ on $A$. For the transverse affine-line case, nonparallel lines in a two-dimensional vector space over a field meet once: there are exactly $q-k$ intersections. For the uniform case this is immediate.
* The selected primes contribute zero on $A$.
* Each remaining prime in $D$ intersects $A$ in zero or $q$ cells. Its average is at most $q/[e_p(q-k)]$.

Consequently some cell has additive conditional mass at most

$$
B=M-W+\frac{q}{q-k}(W-S_k).
$$

Coverage of the entire torus would require conditional union mass one in every cell. The union bound would then require additive conditional mass at least one in every cell. Thus $B<1$ proves impossibility; equality does not. Maximizing $S_k$ over $k$ selected primes is simply selecting $k$ largest $1/e_p$. The proof does not depend on how the prime offsets are chosen. If $k$ selected primes occupy fewer than $k$ lines, choosing exactly $q-k$ avoiding lines remains possible, so the inequality still holds.

This is a bound for the **minimum over cells**, not for globally integrated covered fraction. It applies to complete prime supports (or a separately rigorous treatment of the missing mass). It is not justified for composite $q$ via the same transverse-line argument, since nonparallel modular forms over a ring need not be invertible. It cannot be used for general multiple-coset or arbitrary nonperiodic assignments.

## Independently recomputed evidence

The peer verifier makes no source T03 imports. It factors $p-1$ and directly strips prime divisors to compute the exact joint order. It checks distinct support and factor products against independently established full GCD values (does not itself recompute GMP GCDs), then recomputes the rational bound for every prime divisor of $L$ and every direction and $k$. It cross-checks all 35 period IDs and exact fractions with the independent T03 scan. A synthetic exact exhaustive finite-field test covers 14,440 offset assignments, including repeated line choices and empty transverse classes.

For the pilot $L=10057320$, $M=47893/47892>1$, but $q=2$ and $D$ the diagonal direction containing $p=5$ with $e_5=4$ give $W=4070681/10057320$ and $B=9099551/10057320<1$. This confirms the source infeasibility without DFS. The source's horizontal/vertical naming swap is harmless for the symmetric feasibility test but should be corrected before interpreting a feasible witness. All 35 complete period IDs were already excluded by independent overlap bounds, so the count of exclusions does not increase.

Replay:

```sh
python3 -B -O direction_peer.py --repo CHECKOUT --review W85_REVIEW --out direction_peer.json
```
