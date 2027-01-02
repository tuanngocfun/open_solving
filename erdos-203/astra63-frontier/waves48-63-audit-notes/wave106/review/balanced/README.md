# W106 track 2 independent audit

**Verdict:** RELEASE the explicit fixed-hole discriminants and the two stated integer resultants as algebraic facts; HOLD the stock generic r=2 explanation (nonintegral cardinalities). A direct recurrence repairs the intended consecutive-coefficient exclusion and extends it.

## Geometry and hypotheses
Let q be an odd prime, A,B subsets of F_q of sizes a,b, 2<=b<q, C,D sets of equal size c, and slope m not in {0,1}. Suppose A x B is covered by x+y in C or x+m y in D. The product of all these linear factors vanishes on A x B. Its degree is 2c. Reduction by the monic coordinate vanishing polynomials of A,B gives the unique remainder of bidegree <(a,b), which is zero (interpolate independently in both coordinates). Reducing a term strictly reduces total degree; therefore every top-degree coefficient of x^i y^(2c-i) with i<a and 2c-i<b must vanish. Writing e=m^-1, this coefficient is m^c times U_i, where U_i=[z^i](1+z)^c(1+ez)^c. If 2c=b+r and a>=r+3, we obtain U_(r+1)=U_(r+2)=0. This is a necessary condition, not sufficient for a cover. Equivalent reciprocal conventions for m give the same symmetric quadratic.

## Fixed-hole r=1
Set b=q-h with even 2<=h<q. Then c=(q-h+1)/2 is an integer and c = (1-h)/2 in F_q; it is nonzero. Divide U_2 by (h-1)/8 to get (h+1)(1+e^2)+2(h-1)e. No division by zero, since 2<=h<q. Its discriminant is -16h. If -h is a quadratic nonresidue mod q it has no root; if h+1=q, the discriminant is a square and the nonresidue claim does not apply. For h=2,4,6 the primitive polynomial, discriminants and stated quadratic character classes are valid in the admissible q range. Substitution e=3/2 gives 51/4, and e=2/3 gives 17/3 in the h=2 quadratic, so q=17 is the unique prime >=5 permitting either singleton slope as such a balanced candidate. This is only a collision of necessary conditions, not actual coverage.

## Overdetermined families and repair
Stock resultant res(U2,U3) for rational c=-1/2 after primitive denominator clearing is 1024, and res(U3,U4)=44,236,800=2^16*3^3*5^2. The first applies to c=(q-1)/2,b=q-2,a>=4; the second applies to the SAME cardinality c=(q-1)/2,b=q-3,a>=5 (q>=7). Neither requires claiming a result for every c.

The stock 'r2_geometric_collapse' string is not an actual executed test, and c=d=(q-2)/2 is NOT an integer for any odd q. Modulo q this formal exponent corresponds to -1; the rational generating function for exponent -1 is geometric, but no such stated cardinality exists. Even replacing it by q-1 is not the same geometry. Do not present that sentence as proof.

A direct replacement: logarithmic differentiation gives exactly
(n+1)U_(n+1)=(c-n)(1+e)U_n + e(2c-n+1)U_(n-1).
If 2c=b+r<=q-1 and b>=2, then adjacent zeros at n=r+1,r+2 force U_r=0, then descend n=r,...,1 until U_0=0, because each coefficient e(2c-n+1) is nonzero mod q. Contradiction U_0=1. Thus for ANY r>=1 under these bounds and a>=r+3, no such balanced cover can exist. No factorial denominator or rational specialization is needed.

For r=1 and b<=q-1, even 2c=b+1 necessarily <=q-1. For r=2 and b<=q-1 the only extra admissible case is b=q-1,2c=q+1. Adjacent zeros U3=U4=0 still force U2=0 (n=3 coefficient e(q-1) nonzero), but c ≡ 1/2 so U2=-(e-1)^2/8≠0. Consequently r=1,2 both excluded throughout the stated geometry, q>=5 and distinct nonzero slopes, with the trivial a>q cases vacuous. This is a genuine local theorem; no H3 global transfer or canonical frontier changes.

## Replay
Run python3 -B independent.py and python3 -BO independent.py; compare output. Stock script run under both flags and checked for output parity. Independent script evaluates binomial coefficients directly, checks recurrence, slope collisions, fixed-hole quadratic equivalence, and adjacent-zero impossibility.
