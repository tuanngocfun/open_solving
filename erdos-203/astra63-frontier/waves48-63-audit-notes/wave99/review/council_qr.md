# Wave 99 independent QR council ruling

## Analytic cross-check

Let $q$ be an odd prime, $R$ the nonzero squares of $\mathbb F_q$, $k=(q-1)/2$, $M_{ij}=1_{j-i\in R}$, and $J$ the all-ones matrix. Computing the intersection at a nonzero difference $d$ by expanding the indicator $(1+\chi-\delta_0)/2$ gives

$$|R\cap (R+d)|=(q-3-\chi(d)-\chi(-d))/4.$$

Indeed the mixed character correlation is -1, since $x/(x+d)$ is a bijection away from $-d$ and its image excludes 1. The two possible intersection laws give:

* $q\equiv1\pmod4$: $\mu=(q-1)/4$, $M^2=\mu I-M+\mu J$. Multiplying by $2(M+I)-J$ gives $kI$. Therefore $M^{-1}=[2(M+I)-J]/k$, all entries $\pm1/k$.
* $q\equiv3\pmod4$: $a=(q+1)/4,\ \lambda=(q-3)/4$, $MM^T=aI+\lambda J$, $MJ=kJ$, hence $M(kM^T-\lambda J)=akI$. Thus the inverse entries are $1/k$ or $-\lambda/(ak)$.

The additive-character eigenvalues are $k$ and $(-1\pm\tau)/2$ each with multiplicity $k$, where $\tau^2=\chi(-1)q$. This yields $k[(1-\chi(-1)q)/4]^k$, including its sign (when $q\equiv1\pmod4$, $k$ is even). Over $\mathbb F_q$, $M^q=kI$ by Frobenius on the commuting cyclic shift powers. Taking determinants and using $x^q=x$ gives $\det(M)\equiv k\pmod q$.

Both inverse formulas have denominators prime to $q$; $\lambda\ne0\pmod q$ for $q\ge7$. The adjugate identity therefore proves all codimension-one square minors are nonzero over both fields for $q\ge5$. At $q=3$ the permutation matrix has only three nonzero such minors.

**Additional distinction:** when $q\equiv1\pmod4$, every principal order-two inverse minor is zero by symmetry and the common absolute entry $1/k$. By Jacobi complementary-minor identity, all principal codimension-two minors of $M$ vanish. When $q\equiv3\pmod4$ and $q\ge7$, every off-diagonal pair of inverse entries contains one $1/k$ and one $-\lambda/(ak)$, while diagonal entries are $-\lambda/(ak)$. Every principal order-two inverse minor is thus

$$\frac{\lambda^2}{a^2k^2}+\frac{\lambda}{ak^2}=\frac{\lambda}{a^2k}$$

because $a+\lambda=k$. This is nonzero over both fields, so every principal codimension-two minor of $M$ is nonzero in this class. For $q=3$, the corresponding principal minors vanish. These observations are restricted to principal minors; no assertion of total nonsingularity is justified.

## Scope and disposition

The peer's 17-prime, two-orientation numerical checks plus the exact identities support RELEASE of the local QR determinant/cofactor theorem. They do not identify the original H3 matrix with this circulant; rank of an unrelated matrix cannot discharge the H3 coefficient, support-union, reciprocal and exceptional branch obligations. The normalized three-column all-k determinant cited by the H3 reviewer has genuine finite-characteristic singular loci $q\mid r(2r+1)$ or $e=0,1$. Even outside them one must handle specialization roots of terminal expressions; a characteristic-zero nonzero polynomial is not a uniform obstruction.

Use the exact common-exponent lattice membership criterion only when the actual arithmetic model imposes one common exponent pair. Distinct independently realizable multiplier residues admit ordinary CRT and must not be excluded by a stronger unstated requirement.

**Council vote:** local scoped theorem RELEASE; original H3, Issue #4 and PR #2 HOLD/OPEN. No new GE100 exclusions, no Batch 1B authorization, no solution of Erdős #203. Prioritize authenticated full 48-row original model and explicit exceptional-locus handling before seeking further local rank variants.
