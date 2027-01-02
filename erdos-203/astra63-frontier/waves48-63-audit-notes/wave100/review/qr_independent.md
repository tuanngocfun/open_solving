# Wave 100 independent QR circulant review

**Verdict: RELEASE the local QR determinant, inverse, and cofactor identities only. Keep Issue #4 OPEN.** These results neither imply the original all-row H3 statement nor resolve arithmetic realization/transfer to actual eligible primes.

## Exact proof of Wave 100

Let $q$ be odd prime, $r=(q-1)/2$, $R$ the nonzero squares, $M_{ij}=1_{j-i\in R}$ and $J$ the all-ones matrix. Expand the indicator of $R$ as $(1+\chi-\delta_0)/2$. For $d\ne0$,

$$|R\cap(R+d)|=(q-3-\chi(d)-\chi(-d))/4,$$

using $\sum_x\chi(x)\chi(x+d)=-1$ (the substitution $x/(x+d)$ ranges bijectively over $\mathbb F_q\setminus\{1\}$ on its domain). Hence

- $q\equiv1\pmod4$: $k=(q-1)/4$, $M^2+M=k(I+J)$, $MJ=rJ$, $M^{-1}=[2(M+I)-J]/r$.
- $q\equiv3\pmod4$: $k=(q+1)/4$, $\lambda=k-1$, $MM^T=kI+\lambda J$, $M^{-1}=M^T/k-\lambda J/(kr)$.

Fourier diagonalization gives eigenvalues $r$ and $(-1\pm\tau)/2$, each nontrivial value repeated $r$ times, with $\tau^2=\chi(-1)q$. Thus $\det(M)=r[(1-\chi(-1)q)/4]^r=rk^r$ (for $q\equiv1\pmod4$ the even $r$ removes the sign). Over $\mathbb F_q$, Frobenius applied to commuting cyclic shifts gives $M^q=rI$. Consequently the determinant reduces to $r\ne0\pmod q$.

The adjugate is $rk^rM^{-1}$, as in W100. For $q\equiv1\pmod4$ its entries are $\pm k^r$. For $q\equiv3\pmod4$ its entries are $k^r$ at positions where $M^T_{ij}=1$ and $-\lambda k^{r-1}$ elsewhere. In the nonsymmetric case the transpose convention matters: the adjugate positive positions correspond to $i-j\in R$, whereas the cofactor matrix positive positions correspond to $j-i\in R$. Both coefficient values are nonzero modulo $q$ for $q\ge7$; $q=3$ has exactly three nonzero cofactors, and $q\ge5$ has all $q^2$ nonzero cofactors in both characteristic zero and characteristic $q$. This is the theorem W100 claims.

## New extension: classify all codimension-two minors

Jacobi's complementary-minor identity expresses each signed codimension-two minor as the determinant times an order-two minor of $M^{-1}$ (with transposed deleted sets). All denominators and the determinant are units mod $q$.

For $q\equiv1\pmod4$, every entry of the inverse is $\pm1/r$, so the order-two determinant is either zero or $\pm2/r^2$. Thus nonvanishing agrees over $\mathbb Q$ and $\mathbb F_q$. All principal order-two inverse minors vanish because the inverse is symmetric with each diagonal entry $1/r$.

To count every nonzero minor, put $B=2(M+I)-J$; $B^2=(q+3)I+4M-3J$. Two distinct rows therefore have sign Hamming distance $r$ for QR displacement and $r+2$ otherwise. Given two rows, a two-column minor is nonzero exactly when the ratios of the corresponding two entries differ, so its count is $d(q-d)$ for distance $d$. There are $qr/2$ unordered row pairs of each type. The total number is

$$\frac{qr}{2}\left[r(q-r)+(r+2)(q-r-2)\right].$$

For $q\equiv3\pmod4$, $q\ge7$, the inverse has positive entry $P=1/r$ and negative entry $-N=-\lambda/(kr)$, and the ratio of corresponding entries in a pair of rows belongs to $\{1,-k/\lambda,-\lambda/k\}$. Those values are distinct over both fields since $k+\lambda=r$, $k-\lambda=1$, and all three parameters are units mod $q$. The binary positive supports of two rows intersect in $\lambda$ positions, hence the ratio class counts are $r,k,k$. The total number of nonzero minors is

$$\binom q2(2rk+k^2).$$

All principal order-two inverse minors here equal $N^2+PN=\lambda/(k^2r)$, hence the principal codimension-two minors of $M$ are nonzero over both fields. For $q=3$, the matrix is a permutation, and exactly three codimension-two minors (entries) are nonzero, all off diagonal. These formulas do not imply total nonsingularity; the other codimension-two minors may vanish and smaller minors require separate analysis.

## Independent executable check

qr_independent.py uses Euler's criterion to build the matrices, rational Gaussian elimination for determinants/inverses, scaled integer minors of the independently calculated inverse, and direct fraction-free determinants with checked divisions on small original minors. It never imports W100. Seventeen odd primes through 61; 20,473 codimension-one entries; 11,777,697 codimension-two minor tests; 9,987 principal codimension-two checks; direct original matrix minor crosschecks 373 codimension-one and 550 codimension-two. All agree with the formulas over $\mathbb Q$ and $\mathbb F_q$.

Replay: python3 -B qr_independent.py or python3 -BO qr_independent.py. See qr_independent.json for exact counts and determinants.

The W100 module's finite tests are corroboration, not the universal proof. Its helper assumes odd primes (does not validate all caller inputs), and its default selftest checks all cofactor entries via the closed-form adjugate, with direct Bareiss cofactors for all rows only through 13 and one circulant row through 19. Both descriptions are compatible with the theorem. Scope should remain local; original H3 still requires the full all-row system, exact rank/support, projective and exceptional cases, reciprocal moments and actual-prime transfer.
