# Mixed-depth refinement: factor-component obstruction after conditioning

**PROVED, finite periodic model only.** This adds a structural necessary condition, not a resolution of Erdős #203.

Let a finite proposed covering use primitive congruences $a_i x+b_i y=c_i\pmod{e_i}$, with $\gcd(a_i,b_i,e_i)=1$. For fixed $q$ put $e_i=q^{v_i}h_i$, $q\nmid h_i$, and $A=\max_i v_i$. Condition on a point $z\in(\mathbb Z/q^A\mathbb Z)^2$. A prime is active iff $a_i z_x+b_i z_y=c_i\pmod{q^{v_i}}$ (automatic for $v_i=0$). Its remaining condition on lifts is the primitive congruence modulo $h_i$ and has exact probability $1/h_i$. (This is the same density $q^{v_i}/e_i$ in the fully conditioned fiber.)

Form the graph on active primes with an edge whenever $\gcd(h_i,h_j)>1$. For each connected component $C$, let $H_C=\operatorname{lcm}_{i\in C}h_i$. Distinct $H_C$ are pairwise coprime, including isolated $h_i=1$. CRT makes the lifts' $H_C$-coordinates independent. Hence, writing $u_C$ for the fraction covered by the component,

$$
\Pr(\text{uncovered}mid z)=\prod_C(1-u_C).
$$

Since $u_C\le \min(1,\sum_{i\in C}1/h_i)$, a necessary condition for coverage at **every** $z$ is that **some** active component has $\sum_{i\in C}1/h_i\ge1$. If all component sums are less than one at one $z$, the product above gives an explicit positive uncovered density. This is strictly more informative than the total charge sum $\ge1$; for instance, primitive residual conditions modulo 2, 3, 5 have combined charge $1/2+1/3+1/5=31/30>1$, yet their uncovered fraction is exactly $(1/2)(2/3)(4/5)=4/15$, irrespective of each single intercept and primitive normal. This obstruction also permits tighter component-specific coverage calculations, including exact inclusion-exclusion for small components; the product identity remains exact.

For $A\le2$, use directly the Wave-72 depth classes: $v_i=0$ contributes $1/e_i$, $v_i=1$ contributes $q/e_i$ when active, and $v_i=2$ contributes $q^2/e_i$ when active. For $A>2$, one must either refine the base to $q^A$ or retain the leftover q-power in residual moduli. At fixed $Q=q^2$, one can instead use $r_i=e_i/\gcd(Q,e_i)$ and connected components of the $r_i$; the residual congruence on uniform Q-lifts is primitive after removing $d_i=\gcd(Q,e_i)$, since $Q/d_i$ is coprime with $r_i$ (when $v_q(e_i)\le2$, $r_i$ is q-free; otherwise $Q/d_i=1$). The same proof then applies without raising the conditioning level, with charges $1/r_i=d_i/e_i$.

As a second check, if a proposed covering must cover **all** origin points (not merely the residual escape subset after anchors), uniform averaging on $O_q$ improves the depth-two coefficient to $1/q$, since a primitive normal intersects the full origin fiber in at most $q$ points among $q^2$. The $1/(q-1)$ coefficient is appropriate on the escape subset $E$ after anchors are removed and must not be silently replaced by $1/q$ when the obligation concerns only $E$.

**Next experiment:** build a graph from public hit orders, then for fixed intercept assignments or a constrained admissible-intercept family compute component budgets on origin-fiber points. Record connected component sizes and maximal per-component charge. Common small residual factors may connect most of the census; in that case this does not automatically improve bounds. Higher-depth classes, anchor coverage, and global support completeness remain independent blockers. No unrestricted analytic tail convergence is asserted.

## Public G1/G2 finite census feasibility

Executed `python -B -O check_depth_components.py <fresh public 50M hits TSV>`, component charges bounded above termwise at integer scale $10^{18}$. All-eligible graph upper bounds apply to every active subgraph (deleting vertices cannot merge previously different components).

| q | All-hit components | Max component charge upper (rounded up 1e-9) | Odd-only components | Max odd component charge upper (rounded up 1e-9) |
|---:|---:|---:|---:|---:|
| 5 | 1152 | 0.682735192 | 1287 | 0.083377136 |
| 7 | 465 | 0.505895228 | 513 | 0.042196450 |
| 11 | 122 | 0.214395935 | 132 | 0.041674702 |
| 13 | 89 | 0.688984303 | 95 | 0.041288552 |
| 17 | 42 | 0.242471000 | 52 | 0.102157750 |
| 19 | 21 | 0.126021419 | 26 | 0.010253861 |

The new obstruction is mathematically stronger, but the largest components contain most all-hit vertices and most total mass; therefore this path has only modest numerical return at this cutoff for this restricted family. It may be useful when eligibility constraints disconnect residual supports. See exact output `depth_components.log`.
