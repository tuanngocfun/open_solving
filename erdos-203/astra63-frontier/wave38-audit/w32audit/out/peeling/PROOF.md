# A homogeneous-polynomial peeling criterion for finite pure-cover pools

## Scope and prior lemmas

Use the same pure finite periodic covering model as the earlier pilot. For prime q and each maximal q-adic depth M, fix the other coordinates and the q-adic coordinates down to modulus $q^{M-1}$. Rows of maximal depth give (possibly empty) affine lines in the final fibre $\mathbb F_q^2$. Lower-depth rows are constant on that fibre. Each maximal-depth row has at most one line, with normal determined by its order-e_p projection.

The earlier count and directional tests are valid: if N<q the lines cannot fill the fibre; if largest direction multiplicity m<q and N−m<q, there is a parallel fibre line avoiding the m rows, and each other row meets it at most once. The Jamison direction-count rule N≥q−1+D for a cover with D≤q is also sound. In the projective dual, choose a missing primal direction as the dual line at infinity; the selected points block every direction except the one dual to the primal line at infinity. Add one point to each of the q−D unoccupied parallel lines in that direction. The affine blocking theorem gives N+q−D≥2q−1. This applies to multisets by passing to distinct lines. Source: Brouwer and Schrijver (1978), [The blocking number of an affine space](https://doi.org/10.1016/0097-3165(78)90013-4); Jamison (1977), [Covering finite fields with cosets of subspaces](https://doi.org/10.1016/0097-3165(77)90001-2).

For D=q+1, all points at infinity are covered in the projective completion, so duality and Blokhuis (1994), [On the size of a blocking set in PG(2,p)](https://research.tue.nl/en/publications/on-the-size-of-a-blocking-set-in-pg2p/), give N≥3(q+1)/2 for prime q **only if the chosen line family contains no complete pencil as a subset**. Merely being a non-pencil family is insufficient: add one nonconcurrent line to a complete pencil, giving q+2 lines covering the plane, smaller than 3(q+1)/2 for q≥5. The slope histogram alone cannot exclude pencils when all directions are present, since the offsets could all be chosen concurrent. Consequently this bound is not used in the portable peeling code.

## New test

Let N projected rows have primitive normals $(u_j,v_j)$ in $\mathbb F_q^2$, and let their offsets $c_j$ be arbitrary. If they cover the fibre, the polynomial

$$
P(X,Y)=\prod_j(u_jX+v_jY-c_j)
$$

vanishes on $\mathbb F_q^2$. Its reduced representative modulo $(X^q-X,Y^q-Y)$ is zero. Indeed a representative with both variable degrees <q which vanishes on the full grid must be the zero polynomial, by the univariate root bound in each variable.

Now set $H(X,Y)=\prod_j(u_jX+v_jY)$, the leading homogeneous part of P. If some coefficient $[X^iY^{N-i}]H$ is nonzero with $0\le i,N-i<q$, this coefficient survives reduction unchanged: every lower-degree monomial stays of lower total degree and every nontrivial reduction of a degree-N monomial lowers total degree. Hence P cannot vanish on the grid. This criterion is offset-independent, applies to multiplicities, and only requires checking the range $N-q+1\le i\le q-1$ (empty when N>2q−2). The proof works over any finite field, but the code implements prime fields.

For a genuine prime p, $a=2^{e_p/q}\pmod p$ and $b=3^{e_p/q}\pmod p$ satisfy $a^q=b^q=1$ and at least one is nonidentity. If a=1 use normal (0,1); otherwise $\log_a(b)=m$ in $\mathbb F_q$ yields normal (1,m). This gives the line in the last q-adic digit variable, since the other coordinate factors are fixed and the q-adic lift step is a q-primary generator up to a common unit. Thus H is obtained from $(X+mY)^{c[m]}$ and $Y^{c[q]}$. The polynomial coefficient is calculated by exact modular convolution.

For a particular fibre only a subset of rows may be active; the full multiset no-cover certificate entails every subset is also no-cover (extend arbitrary offsets). Consequently any full finite periodic cover would already be covered by lower-depth rows and all maximal-depth rows of a certified layer can be deleted. This justifies peeling repeatedly and simultaneous deletions per round: a cover implies lower-depth coverage after EACH such deletion, and subsequent subgroup deletion tests were computed on a superset; the no-cover certificate is monotone under removing rows.

## Stronger three-direction consequence

If three direction classes have a,b,c<q members in prime q, choose the first two as coordinate axes. Their uncovered points form A×B with $|A|\ge q-a$, $|B|\ge q-b$. The remaining third class must cover B−mA for nonzero m; Cauchy–Davenport gives c≥min(q,2q−a−b−1), hence N≥2q−1. In particular (3,3,2) cannot cover F_5². Also (2,2,2,2) cannot cover F_5²: after choosing two classes as x,y axes, the remaining linear factors of degree 4 have $X^2Y^2$ coefficient $m^2+4mn+n^2=m^2-mn+n^2$, nonzero mod 5 since its discriminant −3=2 is nonsquare. The resulting $X^4Y^4$ coefficient is nonzero. These examples match the earlier claimed infeasible histograms.

## Exact pilot

Run: python3 -B -O polynomial_peel.py --pmax 1000000 --index 2 > pilot_1m.json

Fresh genuine-prime census 70,959; remaining count 15,885, directional 15,649, Jamison 12,790, polynomial 12,140 (650 more rows excluded from the Jamison core). Three newly certified layers: q31 depth2 N60 coefficient $X^{30}Y^{30}=10\pmod{31}$; q163 depth1 N293 coefficient $X^{131}Y^{162}=91\pmod{163}$; q167 depth1 N300 coefficient $X^{134}Y^{166}=122\pmod{167}$. The three layers share 3 prime rows. This is a finite-pool reduction; no bound for unrestricted indices or the original Erdős question, no claim of novel finite-geometric theorem, and no subtraction into another global budget.
