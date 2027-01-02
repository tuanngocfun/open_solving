# Independent Wave 72 weighted fiber and dual review

**Disposition: scoped geometric lemma PASS; all-hit arithmetic requires a separate reproduced census; global proof and Issue #4 HOLD.** The supplied "exact rational" verifier reconstructs K=1 gaps from summary numerators/denominators, but does not derive prime orders, hit counts or the K=∞ / odd sums. The K=∞ ceiling is a claimed integer and comparison to scale is not itself independent evidence. A separate arithmetic reviewer may close that gap.

## Exact geometry

Write $Q=q^2$, for a prime $p>3$ write $e=|\langle 2,3\rangle|$, and choose a generator and logs $(a,b)$ with $\gcd(a,b,e)=1$. A selected intercept yields the congruence $a x+b y=c\pmod e$ in exponent coordinates. For a finite candidate prime list take $L=\operatorname{lcm}(Q,e_1,\ldots,e_n)$. Every base point $z=(x_0,y_0)\bmod Q$ admits $(L/Q)^2$ lifts; if $d=\gcd(Q,e)$, the map on lift increments

$$
(i,j)\longmapsto (aQi+bQj)\bmod e
$$

has image the subgroup $d\mathbb Z/e\mathbb Z$. It is surjective onto that subgroup by $\gcd(a,b,e)=1$, and all image elements have equal multiplicity. Therefore the conditional covered fraction is $d/e$ when $a x_0+b y_0\equiv c\pmod d$, and zero otherwise. Any actual covering satisfies the pointwise sum of these fractions at least one, by the union bound. This is necessary, not sufficient. It also requires the actual whole exponent lattice (if only finitely many exponent pairs are required to be covered, this need not apply).

Use the **origin escape set** $E=\{(q u,q v):u\ne0,\ u+v\ne0\pmod q\}$ in $(\mathbb Z/q^2\mathbb Z)^2$. The two coordinates of its abstract square $(\mathbb F_q^\times)^2$ are $U=u,\ W=u+v$, **not** the raw $u,v$. Set size $(q-1)^2$. For $G_1$ with normal $(1,q\beta)$ modulo $q^2$, compatibility on this origin fiber requires $c=q r$ and $u=r$ modulo $q$ (all intercept comparisons here are modulo the projected modulus). For $G_2$ with $(1,1+q\beta)$, compatibility requires $c=q r$ and $u+v=r$. Both lines contain zero E-points when $r=0$ and exactly $q-1$ when $r\ne0$; if $q\nmid c$ there are no E-points. Thus a hit prime, at **any single intercept**, contributes at most $(q-1)q^2/e$ to the sum of covered fractions over E. In fact every primitive depth-two normal has this same upper bound: its restriction becomes an affine nonzero normal in coordinates $U,W$; it either fixes one nonzero coordinate or has at most one allowed value of the other for each of the $q-1$ choices. This applies beyond just G1/G2.

Uniform weight $1/|E|$ is a dual averaging witness: a necessary covering condition is

$$
\frac1{q-1}\sum_{i\in A}\frac{q^2}{e_i}\ge1
$$

when the eligible family consists only of depth-two primes A. This directly yields a Farkas-style separating linear functional for the fractional relaxation. The use of selections at most one per tilt is an **additional arithmetic restriction** used only for the K=1 budget, not part of the geometry theorem. If the supplied all-hit ceiling is valid, it gives a separate, weaker yet positive bound on the same restricted family's deficit.

## Numeric cross-check (units 1e-9)

| q | K=1 gap floor (exact supplied fraction reproduced) | All-hit gap floor (conditional on supplied outward ceiling) |
|---:|---:|---:|
| 5 | 951407543 | 828287445 |
| 7 | 963452519 | 915141383 |
| 11 | 991082443 | 978304701 |
| 13 | 953531010 | 942343792 |
| 17 | 988568506 | 984741244 |
| 19 | 996038883 | 992922164 |

The advertised "0.9514 to 0.9960" range is explicitly the K=1 deficit, not the all-hit deficit. The latter remains strictly positive on the supplied numbers. The odd-order floors alone are lower bounds, not suitable as upper-bound certificates; use a certified ceiling for that purpose.

A conservative finite tail of at most $K$ additional primes whose order satisfies $e\ge X$ has budget at most $Kq^2/X$. The reported thresholds 311, 879, 2923, 9933, 12026, 14772 match $X>2q^3/(1-B_1)$ for K=1 base budget $B_1$ (K=2q additional primes). For the all-hit base ceiling, sufficient thresholds are instead 799, 1398, 3400, 14261, 13000, 15721, in the same q order. These are only conditional bounds for capped tails; a prime cutoff alone does not imply the needed order cutoff.

## Mixed depth extension and limitation

For $q\nmid e$, compatibility holds everywhere and charge is $1/e$. For $q\parallel e$, a prime covering any origin-fiber point covers the same fraction $q/e$ in every origin-fiber base point (must have $c\equiv0\pmod q$); it cannot isolate a G1/G2 line. Averaging over the same E, any actual cover by an arbitrary finite mix of primes satisfies the stronger condition

$$
\sum_{q\nmid e_i}\frac1{e_i}
+\sum_{q\parallel e_i,\ c_i\equiv0\ (q)}\frac q{e_i}
+\frac1{q-1}\sum_{q^2\mid e_i}\frac{q^2}{e_i}\ \ge 1.
$$

This is a clean follow-up direction: bound these three budgets jointly under the actual support restrictions. In particular the original restricted exclusion does not address depth-zero/depth-one contributions, other depth-two slopes, arbitrarily high prime cutoffs or globally admissible intercepts. One cannot use a depth-one example to claim isolation on E, but it can invalidate the restricted family's exclusion when mixed in, including charge one if $e=q$. Do not infer any global Erdős resolution.

## Independent finite test

Run `python3 -B -O check_dual_geometry.py ../source/01_weighted_fiber_and_dual/w72_exact_fiber_summary.json` from the review directory. The test enumerated all **1,086 affine lines**, covering all six primes' projective directions and intercepts in the E-set coordinates, and **648 representative CRT lift cases** covering all three valuation-depth categories and several primitive normals. Every line size bound and CRT density equality passed; delivered log `dual_geometry.log`. These finite checks support but are not substitutes for the general proof above.
