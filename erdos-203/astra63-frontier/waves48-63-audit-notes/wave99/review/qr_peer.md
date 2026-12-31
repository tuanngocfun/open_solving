# Independent QR circulant cofactor theorem

Let $q$ be an odd prime, $k=(q-1)/2$, $M_{ij}=1$ if $j-i$ is a nonzero square in $\mathbb F_q$, and $J$ be the all-ones matrix of size $q$. Reversing the circulant merely transposes $M$. The nonzero difference intersection size is

$$c_d=(q-3-\chi(d)-\chi(-d))/4.$$

This follows from expanding the indicators $(1+\chi(x)-1_{x=0})/2$ and using the standard character sum $\sum_x\chi(x)\chi(x+d)=-1$ for $d\ne0$. This identity follows by the bijection $x\mapsto x/(x+d)$ from $\mathbb F_q\setminus\{-d\}$ to $\mathbb F_q\setminus\{1\}$.

For $q\equiv1\pmod 4$, $\mu=(q-1)/4$, so

$$M^2=\mu I-M+\mu J,\qquad M^{-1}=[2(M+I)-J]/k.$$

For $q\equiv3\pmod 4$, write $a=(q+1)/4$, $\lambda=(q-3)/4$, giving

$$MM^T=aI+\lambda J,\qquad M^{-1}=(k M^T-\lambda J)/(ak).$$

Denominators are invertible over $\mathbb F_q$. Thus for $q\ge5$ all inverse entries are nonzero over both $\mathbb Q$ and $\mathbb F_q$; adjugate identities prove **every codimension-one square minor is nonzero over both fields**. For $q=3$, $M$ is a permutation matrix and exactly three of its nine codimension-one minors are nonzero. Moreover, when $q\equiv1\pmod4$, the inverse has diagonal $+1/k$ and symmetric off-diagonal entries $\pm1/k$. Each order-two principal minor of the inverse vanishes, hence by Jacobi's complementary minor theorem **all codimension-two principal minors of $M$ vanish over both fields**. Do not generalize arbitrary simultaneous row/column deletions.

The determinant formula independently follows by diagonalizing the circulant via additive characters: eigenvalues $k,(-1\pm\tau)/2$ with multiplicities $1,k,k$ and $\tau^2=\chi(-1)q$. In particular $\det M=k[(1-\chi(-1)q)/4]^k\ne0$. In characteristic $q$, express $M$ as a polynomial in the cyclic shift $T$, where $T^q=I$. Frobenius gives $M^q=kI$; taking determinants in $\mathbb F_q$ gives $\det M=k$. These results are exclusively local matrix identities; they do not decide support-union, actual-prime transfer, all-48-row H3 or Erdős #203.

Run both modes: `python3 -B qr_peer.py` and `python3 -BO qr_peer.py`. The independent stdlib exact Bareiss and modular Gaussian determinant routines check both orientations, with multiplication of the integer numerator of the explicit inverse against the original matrix. All cofactor and principal complementary minors are calculated via the proven identities, with direct determinant recomputation for the small primes as a second check.

Observed: 17 odd primes 3–61, 34 oriented matrices, 40,946 cofactor tests (746 direct exact and modular determinants), 10,648 zero principal codimension-two tests (448 direct exact and modular determinants); PASS, byte-identical outputs in both modes. See JSON for per-matrix counts. PR #2 and Issue #4 remain HOLD/OPEN.
