# W95 QR literal-miss formula: independent exact check

**PASS for the stated finite-field geometry; no Erdős exclusion or H3 transfer.**

Let $q$ be odd, $S,N$ the nonzero squares and nonsquares in the finite field of order $q$, and $\chi$ its quadratic character with $\chi(0)=0$. The vertical and horizontal lines with coordinates in $S\cup\{0\}$ leave precisely $N\times N$. When the square diagonals use the erroneous intercept $+1$, a point in $N\times N$ is missed exactly when $x-1\in S$: its unique candidate slope $(x-1)/y$ is then a nonsquare. (Here $x\ne 1$, since 1 is a square.) Therefore the miss count is $A(q-1)/2$, where $A=|\{x\in N:x-1\in S\}|$.

The identity

$$4A=\sum_{x\in\mathbb F_q}(1-\chi(x))(1+\chi(x-1))-(1+\chi(-1))=q-\chi(-1)$$

holds because the product sum before excluding the $x=0,1$ endpoints is $q+1$. At $x=1$ the product vanishes; at $x=0$ it is $1+\chi(-1)$. To see $\sum_x\chi(x(x-1))=-1$, count solutions of $y^2=x(x-1)$. For odd $q$, the bijection $u=2x-1-2y$, $v=2x-1+2y$ identifies these solutions with $uv=1$, giving $q-1$, whereas the character sum counts $q+\sum_x\chi(x(x-1))$.

For each omitted nonsquare $t$, adding all nonsquare diagonals $x=sy+1$ except $s=t$ leaves precisely the pairs with $y=(x-1)/t\in N$ for each of those $A$ possible $x$. Thus the literal extension misses $A$, independently of $t$. The special equation $x+y=1$ requires $t=-1\in N$ (only when $q\equiv 3\pmod4$). The formula extends to odd prime powers when actual field operations are used, but the computation below used prime fields only. Distinct lines, nonzero slopes and a common intercept $+1$ are essential. With the *corrected* square diagonals $x=sy$, their ratio $x/y\in S$ covers every remaining point, so no misses occur before adding nonsquare diagonals.

## Independently executed controls

Using Euler's criterion to construct $S,N$, I directly tested every candidate pair against each actual literal square diagonal and then, for **every** omitted nonsquare $t$, each remaining nonsquare diagonal. This is independent of the geometry council's line-generation implementation. Results: **30/30 odd primes through 127, 844 omitted-nonsquare cases**, all matching the two formulas and the character identity. At $q=43$ the core has 231 misses and the one-omitted extension 11 misses with $t=-1$. Exact points: (2,42), (5,39), (7,37), (12,32), (18,26), (22,22), (26,18), (32,12), (37,7), (39,5), (42,2). At $q=127$, counts 2016 and 32.

No original all-48 polynomial replay, rank/branch proof, or actual-prime realization follows from this finite geometric lemma. Issue #4 remains HOLD.
