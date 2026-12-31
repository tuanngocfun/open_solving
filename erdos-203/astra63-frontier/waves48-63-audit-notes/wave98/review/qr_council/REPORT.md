# Independent QR determinant council

**PASS for the local QR circulant; HOLD for Issue #4.** Let $q$ be an odd prime, $k=(q-1)/2$, $R\subset F_q^*$ the nonzero squares, and $\chi$ the quadratic character extended by zero. Precisely the incoming matrix has entries $M_{ij}=1_R(i-j)$.

Take a primitive complex root $\zeta$ of order $q$. The vectors with entries $\zeta^{ti}$, $t\in F_q$, form the Fourier basis. Their eigenvalues are $\sum_{r\in R}\zeta^{-tr}$. At $t=0$ this is $k$; otherwise it is $(-1+\chi(-t)\tau)/2$, where $\tau=\sum_{x\in F_q}\chi(x)\zeta^x$. The transpose/sign convention exchanges the two nontrivial frequency classes or leaves them in place; both have size $k$.

For completeness, conjugating the sum gives $\overline{\tau}=\chi(-1)\tau$. Expanding $|\tau|^2$ and setting $x=uy$ in the terms with $x,y\ne0$ gives
$$
|\tau|^2=\sum_{u\ne0}\chi(u)\sum_{y\ne0}\zeta^{(u-1)y}
=(q-1)-\sum_{u\ne0,1}\chi(u)=q.
$$
Hence $\tau^2=\chi(-1)q$. Multiplying all eigenvalues yields the exact signed determinant
$$
\det(M)=k\left(\frac{1-\chi(-1)q}{4}\right)^k.
$$
For $q\equiv 1\pmod4$, $k$ is even, so the sign is positive despite the negative inner factor; for $q\equiv3\pmod4$ the inner factor is positive. It is an integer and nonzero for every odd prime. In the boundary example $q=3$, the matrix is the permutation of a 3-cycle, determinant 1. Reversing the difference takes the transpose and preserves the determinant. Because all rows are independent, any row subset is independent over Q, in particular each single-row deletion has rank $q-1$.

**Additional characteristic-q statement.** Reducing the determinant modulo $q$ gives $k4^{-k}=k\pmod q$, by Fermat's little theorem since $4^k=2^{q-1}\equiv1$. Thus M is invertible over F_q as well, and every single-row deletion has full row rank over that field. Equivalently the circulant is $P(T)$, $P(X)=\sum_{r\in R}X^r$, with cyclic shift $T^q=I$. Over F_q, $P(T)^q=kI$ by the Frobenius identity. This proves invertibility directly without the complex formula. Neither argument supports automatic rank in other characteristics where the determinant vanishes.

The verifier passed 17 primes and 499 individual row deletions. The -B and -BO result JSON files matched byte for byte. The verifier independently uses rational elimination on each orientation and modular row elimination for all individual deletions through q=61. It imports no incoming implementation. Execute with Python -B and -BO and compare JSON. These are finite oracle confirmations of the all-prime proof above, not a numerical proof of the all-prime result.

Scope: QR circulant only. Actual H3 support and mixed-RHS identities, projective root transport, branch support-union and rank equivalence, all 48 rows and the all-k Step 2 including r=1 are separate obligations. Applying the determinant to another matrix without proving the equivalence is invalid. No new finite exclusion or global theorem follows.
