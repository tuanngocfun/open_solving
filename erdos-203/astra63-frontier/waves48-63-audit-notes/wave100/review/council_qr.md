# Wave 100 QR independent council verdict

**Vote: RELEASE QR local identities and the new codimension-two counts; HOLD PR #2 and keep Issue #4 OPEN.** This is a local QR circulant matrix theorem, not proof of H3 or Erdős #203.

For an odd prime $q$, write $r=(q-1)/2$, $R$ for its nonzero squares, $M_{ij}=1_{j-i\in R}$, and $J$ for the all-ones matrix. The quadratic-character correlation at nonzero displacement $d$ is $-1$, since the map $x\mapsto x/(x+d)$ bijects $\mathbb F_q\setminus\{-d\}$ with $\mathbb F_q\setminus\{1\}$. Expanding the nonzero-square indicators gives intersection count $(q-3-\chi(d)-\chi(-d))/4$.

For $q\equiv1\pmod4$, let $k=(q-1)/4$. Then $M^2+M=k(I+J)$ and $MJ=rJ$. The integer sign matrix $B=2(M+I)-J$ satisfies $MB=rI$, so $M^{-1}=B/r$. For $q\equiv3\pmod4$, let $k=(q+1)/4$ and $\lambda=k-1$. Now $MM^T=kI+\lambda J$ and $MJ=rJ$, so $B=rM^T-\lambda J$ satisfies $MB=krI$, giving $M^{-1}=B/(kr)$.

The nontrivial Fourier eigenvalues are $(-1\pm\tau)/2$ with multiplicity $r$, where $\tau^2=\chi(-1)q$; the constant eigenvalue is $r$. Their product gives the positive determinant $D=rk^r$. Alternatively, $M^q=rI$ in characteristic $q$ by Frobenius because cyclic shifts commute, hence $\det M\equiv r\ne0\pmod q$. For $q=3$, $M$ is a permutation; exactly three cofactors are nonzero. For all $q\ge5$ the inverse matrix entries are units over both $\mathbb Q$ and $\mathbb F_q$, hence all $q^2$ codimension-one minors are nonzero by the adjugate identity. The nonsymmetric transpose is essential: positive adjugate entries are where $i-j\in R$, not where $j-i\in R$.

## New count of nonzero codimension-two minors

Jacobi's identity reduces them to order-two minors of the inverse, since $D$ and the inverse's denominators are units modulo $q$. In the symmetric case $B^2=(q+3)I+4M-3J$, so dot products of distinct sign rows are 1 for QR displacement and -3 otherwise. Their Hamming distances are $r$ and $r+2$. Half of all unordered row pairs have each distance: indeed $qr/2$ each. For a row pair of distance $d$, column pairs with distinct sign ratios number $d(q-d)$. Their determinants are $\pm2$ or zero, with identical nonvanishing over the two fields. Thus the count is
$$
\frac{qr}{2}\big[r(q-r)+(r+2)(q-r-2)\big].
$$
Every principal order-two inverse minor vanishes because the matrix is symmetric with constant diagonal and equal entry magnitudes; hence every principal codimension-two minor of $M$ vanishes.

In the nonsymmetric case $q\ge7$, $B$ has entries $k,-\lambda$. Any two positive supports intersect in $\lambda$ positions, yielding ratio-class sizes $r,k,k$ for the ratios $1,-k/\lambda,-\lambda/k$. Those classes stay distinct mod $q$: $k-\lambda=1$ and $k+\lambda=r$, with all parameters units. The count is
$$
\binom q2(2rk+k^2).
$$
Principal order-two inverse minors are positive $\lambda/(k^2r)$, nonzero modulo $q$, since opposite off-diagonal entries have different signs. At $q=3$, exactly three codimension-two minors, the original entries, are nonzero (off-diagonal), all principal ones zero. This count does not establish total nonsingularity; lower-order minors need separate proofs.

The independent council script reconstructs the integer matrix, scaled inverse and determinant, checks every one-/two-order minor's exact and finite-field nonvanishing through the tested prime range, and samples original complementary minors via independent rational Gaussian elimination to check both transpose and signs. It cross-checks the specialist's numeric receipts, not the stock implementation.

## H3/global scope

The QR theorem establishes rank and cofactors only for this specific circulant and field. The original H3 all-48-row conditions require exact support union, rank of the appropriate specialized coefficient matrices, reciprocal moments, exceptional/projective/characteristic cases including mixed RHS5 and all-k with $r=1$, and legitimate transfer to actual covering primes. None follows from QR cofactors. In particular prior examples of vanishing principal codimension-two minors show why arbitrary rank minors cannot be claimed. Keep original Issue #4 open; no new canonical GE100 exclusion arises here.

Replay: nine odd primes $3\le q\le29$, 2,393 codimension-one comparisons and 286,241 codimension-two comparisons, 381 direct original cofactors and 527 direct original complementary minors, all exact. Full results agree with the specialist's JSON. Replays `python3 -B council_qr.py` and `python3 -BO council_qr.py` are byte-identical. Script expects `qr_independent.json` adjacent.
