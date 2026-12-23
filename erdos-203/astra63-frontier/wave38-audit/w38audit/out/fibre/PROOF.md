# Corrected two-prime fibre obstruction

**Scope.** An exact finite pure periodic cover with lcm dividing a fixed L. Computed six certified exclusions below. No assertion about arbitrary periods or Erdos #203 itself.

## Defect in Waves 35–36

The universal lower bound of $2q-1$ affine lines covering $\mathbb{F}_q^2$ is false. $q$ distinct parallel lines suffice; $q+1$ concurrent lines also suffice. Even requiring $D\le q$, the valid Jamison/Brouwer–Schrijver dual blocking bound is $N\ge q-1+D$, with $D$ the number of represented directions, not $q$. The supplied scripts use only $\operatorname{len}(c_{01})+\operatorname{len}(c_{11})$ and compare to $2q-1$; they do not check that every candidate subset has q directions. Similarly $\operatorname{len}(c_{10})+u_{\max}<2q-1$ alone does not exclude the first fibre. The c00 peeling argument uses the same false universal bound; it is unnecessary because exact c00 density is already below one. A proof gap is not an actual cover counterexample at the claimed period.

## Exact repair

Let $L=q_1q_2B$, with distinct primes $q_1,q_2$, $\gcd(B,q_1q_2)=1$. By exact CRT fix a base $h$ in $(\mathbb{Z}/B\mathbb{Z})^2$ not covered by $c_{00}$ (possible since $\sum_{c_{00}}1/e<1$). Every remaining prime row in $c_{10}$ is a line (or empty) in $\mathbb{F}_{q_1}^2$ times the whole second fibre; $c_{01}$ is the analogous second-coordinate line; $c_{11}$ is a product of two lines or empty. We may augment empty lines by arbitrary lines of the same direction: this only enlarges the cover. At maximal $q$-depth one the primitive direction is the normal $(1,m)$ when $b=a^m$ for $a=2^{e/q}\bmod p$, $b=3^{e/q}\bmod p$; $(0,1)$ otherwise. The CRT coordinate scale relating the actual fibre to these powers is a common unit, so normals agree.

For every first-fibre point P not covered by c10, let S be its active c11 subset. The union of all $c_{01}$ candidate lines and $c_{11}(S)$ projected lines must cover $\mathbb{F}_{q_2}^2$. Define a catalogue of eligible subsets S by screening the combined direction histogram under four valid obstructions:

* $N<q$: area.
* max multiplicity $m<q$ and $N-m<q$: some unoccupied parallel line, and too few remaining lines to cover it.
* $D\le q$ and $N<q-1+D$: valid dual blocking argument. Choose a missing direction as dual infinity; dual points block all but one direction of the affine plane. Add $q-D$ points on missing parallel lines; affine blocking requires $\ge2q-1$ points total.
* leading homogeneous polynomial product has a nonzero $X^iY^{N-i}$ coefficient with $i,N-i<q$. If coverage held the affine product would vanish everywhere. Reducing modulo $(X^q-X,Y^q-Y)$ lowers any reduced monomial's total degree, so the surviving degree-N coefficient cannot vanish. This is valid for all offsets including coincident lines.

The catalogue is an outer approximation, not a claim each eligible subset can cover. Use weighted incidence capacity: for each mixed pair $\{i,j\}$ of distinct first normals, choose rational nonnegative weight $w_{ij}$. Require $\sum_{i,j\in S}w_{ij}\ge1$ for every eligible $S$. At any such P, this charge is at least one. Each distinct-direction pair intersects in exactly one point at most; coincident parallel lines generate no pair weights. Therefore $|U|\le\lfloor\sum w_{ij}\rfloor$. Any U points can be covered by U arbitrary parallel lines of a chosen direction. Choose a direction $k$ for which $c_{10}$ plus $U$ copies of $k$ fails one of the four obstructions above; contradiction. This tests the actual enlarged histogram, not a false universal lower bound.

Floating-point LP only proposes weights; rounding upward repairs any numerical constraint defect. The deterministic verify_exact.py reconstructs all primes by complete GCD factorization (sieve through 1.5M and cofactor exactly 1), verifies minimal joint orders, computes actual normals, enumerates EVERY mixed subset, checks weights nonnegative integer numerators and all eligible inequalities, and checks the final augmented obstruction. It uses only stdlib, integers/Fraction, no bare asserts. repair.py is discovery and may optionally import SciPy.

## Six repaired exclusions

| L | eligible subsets | minimum active r | old unweighted pair max | exact weighted upper U | first-fibre obstruction adding U normal (1,0) |
|---:|---:|---:|---:|---:|---|
| 120120 | 1 | 11 | 1 | 1 | Jamison N16,D9 |
| 180180 | 6690 | 6 | 6 | 4 | Jamison N18,D9 |
| 240240 | 1195 | 7 | 3 | 2 | Jamison N19,D10 |
| 288288 | 549 | 9 | 2 | 1 | Jamison N15,D11 |
| 432432 | 15966 | 8 | 4 | 3 | polynomial N20, central coefficient 2 mod11 |
| 576576 | 10499 | 7 | 5 | 4 | Jamison N20,D11 |

Earlier Wave36 reports additional exclusions beyond these five; they are not recovered by this certificate. Do not carry the reported 19/24 total without independently recovering each other period. The finite-period cover model permits freely chosen offsets (relaxation of CRT m), making these obstructions valid for actual m as well.

Replay from this directory: python3 -B -O verify_exact.py

