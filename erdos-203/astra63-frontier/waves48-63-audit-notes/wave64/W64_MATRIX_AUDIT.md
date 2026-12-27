# Wave 64: independent all-k matrix audit

**PASS for the generic rational-function obstruction, with a proof-exposition caveat.** Exact replay of Steps 1–7 passed, including full matrix elimination at k=2,3,4,5 and Laurent recurrence at k=10,11. The result does not assert that all specializations over finite fields are excluded. In particular, the determinant of the normalized matrix is exactly $2r^2(2r+1)\varepsilon(1-\varepsilon)$, not just its leading coefficient.

## Explicit regularity and cancellation supplement

Set $\varepsilon=m^{-1}$ and define the polynomial

$$
P_s(c',d')=\sum_{\ell=0}^s {c'\choose s-\ell}{d'\choose\ell}\varepsilon^\ell.
$$

Under the inherited centered-even homogeneous coefficient setup, normalize $A_{2x}=1$, $u_y=\varepsilon^y h^B_{2y}$, $v_z=\varepsilon^z h^C_{2z}$ and $w_j=\varepsilon^{3j}h^D_{2j}$, with zero-index values 1. Scaling the original row by $\varepsilon^{d+r}$ yields the convolution term

$$
\varepsilon^x u_y v_z w_j P_{s+2x}(c-2z,d-2j),\qquad x+y+z+j=r .
$$

For $1\le r\le k$, the active terms form the normalized matrix equation $u_r B+v_r C+w_r\widehat D=-R$, with $R$ containing only older coefficients. At $r=1$, $R=\varepsilon P_{s+2}(c,d)$. Its determinant has valuation one and nonzero leading coefficient $2r^2(2r+1)$. Cramer's numerators vanish at order zero. Put $V(c)=(1,c,c(c-1)/2)$ and $W(c)=(0,1,c)$. The constant equation gives $b_1+d_1=0$ and $v_1(0)=0$. Projection onto $V(c)\times V(c-2)$ yields $d_1=L$, $b_1=-L$.

Inductively, assume older normalized coefficients are regular, and $v_z(0)=0$ for $z\ge1$. Then $R$ is regular and its constant vector is parallel to $V(c)$: only $x=z=0$ can contribute at order zero. All Cramer's numerators vanish at order zero because the leading columns are $V(c), V(c-2r), V(c)$, and $R(0)$ is parallel to $V(c)$. Dividing by the determinant therefore proves regularity of all three new normalized coefficients; this is the valuation premise needed for the recurrence. The constant equation gives $v_r(0)=0$ and

$$
S_r=\sum_{y+j=r} b_y d_j=0.
$$

At order one, the block $x=1,z=0$ has factor $S_{r-1}=0$. Each block with $x=0,z\ge1$ and fixed $z<r$ has factor $S_{r-z}=0$. All remaining mixed terms with $x\ge2$ or both $x,z\ge1$ have valuation at least two. Projection onto $V(c)\times V(c-2r)$ kills the pair derivatives along $V(c)$ and the new $v'_r$ term along $V(c-2r)$. The surviving weighted equation is

$$
\sum_{y+j=r} j b_y d_j=0
$$

because the dot product with $W(c)$ is $-r(2r+1)\ne0$. This gives $b_r=(-L)^r/r!$ and $d_r=L^r/r!$.

At $r=k+1$, only B is active, and the terminal two rows have the same lower-block cancellations; the surviving pair sum runs over $y,j=1,\ldots,k$. With $T_1=\sum -2j b_y d_j$, the normalized minor has first-order term $-T_1\varepsilon$. Restoring the original scaling gives valuation $-5k$. The alternating binomial sum yields

$$
T_1=\frac{2L^{k+1}}{k!}>0,\qquad LC_{\mathrm{norm}}=-T_1.
$$

The manual valuation argument completes the general induction under the stated setup; it should be included in the proof rather than called a fully mechanized SymPy verification. Leading determinant singularities are $r=0,-1/2$, outside the allowed positive integer r. The normalization also requires the generic rational-function setting; special slopes m=0,1 and finite-field degeneracies are not ruled out by this generic result.
