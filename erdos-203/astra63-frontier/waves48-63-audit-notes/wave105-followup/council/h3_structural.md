# Council H3 structural audit

**Vote: RELEASE the all-prime lower bound, necessary slope constraint, balanced residue-class obstruction, explicit sharp families and checked finite graph evidence. HOLD universal classification, transfer to global H3, and closing #4.**

## Independently checked analytic proof

Let $q\ge5$ be prime, $m\notin\{0,1\}$, $A\subset\mathbb F_q$ have 3 distinct elements, $B\subset\mathbb F_q$ have size $q-2$, and suppose every $a,b$ is covered by $a+b\in C$ or $a+mb\in D$. Write $c=|C|,d=|D|$.

Each row $a$ yields a root multiset $(C-a)\sqcup m^{-1}(D-a)$ containing $B$. Thus $c+d\ge q-2$. If equality held, first and second power sums of those roots would be constant in $a$. Since the three distinct inputs determine any degree-two polynomial, the leading coefficients must vanish: $c+d/m=0$ and $c+d/m^2=0$ in $\mathbb F_q$. They imply $c=d=0$ in the field because $m\ne0,1$, impossible as the integer sum is $q-2$. Thus $c+d\ge q-1$.

At equality the multiset has one excess root $t_a$, allowed to duplicate a member of $B$. Its first moment implies $t_a=T-(c+d/m)a$, and its second moment yields $c+d/m^2=(c+d/m)^2$. In the balanced case $c=d=(q-1)/2$, multiplying by $4m^2$ and reducing gives $3m^2+2m+3=0$, discriminant $-32$. The Legendre-symbol formula $(-2/q)=-1$ exactly for $q\equiv5,7\pmod8$ rules out those residue classes at every slope. For the other classes there are exactly two algebraically possible roots (neither 0 nor 1 for q≥5); this is only a necessary condition, not existence.

## New independent result: classify the singleton extreme at every prime

Normalize $B=\mathbb F_q\setminus\{0,1\}$ using translation and a common nonzero scaling; translate $A$ freely. Suppose $c=1,d=q-2$, with $C=\{z_0\}$, and let the distinct holes of $D$ be $w,w'$. For each hole $w$, the three candidate $y=(w-a)/m$, $a\in A$, are distinct. At most one $a$ has $a+y=z_0$, since $m\ne1$. Consequently the other two $y$'s must be precisely the two missing elements 0 and 1, which forces $w,w-m\in A$. The same applies to $w'$. These two pairs must intersect since $A$ has size three. As $q\ge5$, the intersection implies $w'=w+m$ or $w'=w-m$. Reorder holes and translate $x$ to normalize $A=\{0,m,2m\}$, holes $m,2m$. The uncovered-by-D pairs then have $y=-1,2$, giving $z=2m-1,2$. Their equality forces $m=3/2$ and $C=\{2\}$. Conversely these sets cover every pair (only the two indicated pairs are not D-covered). This uniquely classifies the singleton-left family up to the specified normalization. Swapping forms via $x'=x/m, y'=y$, $z'=w/m,w'=z/m$ gives singleton-right slope $m'=2/3$ and the reciprocal explicit family. Both $c=0$ or $d=0$ are impossible at size $q-1$: a missing residue produces three distinct candidates, only two of which can be outside $B$.

The remaining unbounded question is precisely whether an interior case $2\le c,d\le q-3$ can exist. The graph census does not settle it. This new extreme classification is stronger than simply exhibiting examples, while not claiming general interior nonexistence.

## Independent executable oracle

h3_structural_check.py enumerates every normalized graph at q=5,7,11 without importing specialist code or using matching. For each C subset it computes the forced right cover by bitmask union, verifies no size below q−1, and checks the analytic necessary condition for every size-q−1 cover. Result: **498/498 graphs**; deficits 3,6,6; all minimum-cover dimension pairs singleton extremes. Independent direct pair coverage and quadratic root counts for all 60 primes 5≤q≤293 passed. Both Python -B and -BO receipts byte-identical (see JSON outputs).

The specialist's counts through q=67 refer to normalized graphs, not distinct affine orbits, and the wider enumeration is not independently repeated here. Its matching implication model is exact: a size-q−1 matching forces one endpoint per matched edge, and every remaining edge imposes the stated implication or forced choice. This matches the direct oracle at q≤11. No inference from that census to unbounded uniqueness.
