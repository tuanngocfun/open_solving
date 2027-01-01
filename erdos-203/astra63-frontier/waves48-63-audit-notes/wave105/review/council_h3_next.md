# H3 council: next tractable route

**Vote:** RELEASE exact finite cover identities and balanced F11 result with their stated hypotheses. HOLD transfer from the reduced algebraic systems, Issue #4, and PR #2. These are local necessary/sufficient equations, not a global exclusion.

## 1. Replace the proxy by a finite exact certificate

Let q be prime and let A,B be nonempty subsets of F_q of cardinalities a,b. Put
$$
P_A(X)=\prod_{u\in A}(X-u),\qquad P_B(Y)=\prod_{v\in B}(Y-v),
$$
and let Q(X,Y) be the product of the two families of affine linear factors associated with C,D and the fixed slope m. For 0 <= i < a, 0 <= j < b define
$$
M_{ij}=\sum_{x\in A,y\in B}
\frac{x^iy^j Q(x,y)}{P_A'(x)P_B'(y)}.
$$
**Exact equivalence:** Q vanishes on A×B iff all ab entries of M are zero. The forward implication is immediate. For the reverse, arrange the matrix of Q evaluations as T; M is V_A diag(1/P_A'(x)) T diag(1/P_B'(y)) V_B^T, where V_A and V_B are square Vandermonde matrices. Distinct roots imply every factor surrounding T is invertible. Thus M=0 forces T=0.

Combining this result with the Lagrange complete-homogeneous identity yields an exact finite stopping rule for the full moment hierarchy: monomial weights i+j≤a+b−2 suffice (including the rectangular basis above); one need not assert all higher coefficients vanish or use an arbitrary degree cutoff. If c+d=a+b−2, every necessary moment row is computable using true reciprocal series A,B only through degree a+b−2, together with finite signed elementary coefficients C,D. Indeed a term of Q has exponent α≤c+d, so α+i−(a−1)≤c+d; likewise for B. The finite equivalent system can be implemented directly by polynomial remaindering modulo P_A(X), P_B(Y). No proxy truncation at |A| or |B| is permitted.

## 2. Make normalization explicit; transfer cannot assume A1 is nonzero

Translation has a closed covariance law. Write h_j(A) for the coefficient of t^j in the reciprocal product. Under A→A+u,
$$
H_{A+u}(t)=(1-ut)^{-a}H_A(t/(1-ut)),
$$
hence
$$
h_n(A+u)=\sum_{j=0}^{n}\binom{a+n-1}{n-j}u^{n-j}h_j(A).
$$
The compatible translations are A→A+u, B→B+v, C→C+u+v, D→D+u+mv. Cover validity and sizes are invariant. Because 0<a,b<q in the nontrivial local family, u and v can uniquely center A and B separately. Once centered, h1(A)=h1(B)=0, so one may not use the A1≠0 reduced theorem without an explicit argument that a different invariant or normalization is represented by that A1. For centered A,B, h2(A)=p2(A)/2 in odd characteristic, but the entire four-component v2 still needs its own normalization argument. If dilation is used to set a nonzero v2 component to one, a nonsquare cannot be mapped to a square: replay both quadratic classes or make the parameter explicit. Do not conflate h2(A)=0 with v2=0.

## 3. Acceptance criteria for a genuine reduced-system bridge

1. For every retained H3 row, bind q,a,b,c,d,m and the candidate condition to the source ledger. Distinguish a root of an algebraic obstruction from a realized local cover.
2. Write the exact full moment rows with the true h-series; test against polynomial-remainder evaluation on the F13 positive control and the independent centered F5/F7 examples. This is the ground truth.
3. State the coordinate/normalization map from actual coefficients to reduced unknowns (A1, b, S, etc.). For each reduced equation, exhibit its derivation from exact rows plus explicitly stated lower-order constraints, without assuming omitted h terms zero.
4. For each inversion or cancellation, prove the denominator nonzero in its branch; separately handle q dividing a, b or a pivot determinant, A1=0, v2=0 and both nonzero square classes. Audit translation/dilation covariance using the formula above.
5. Check actual-cover controls survive all the reduced equations claimed necessary (unless a separately verified premise excludes them), including each translate and slope. F11 balanced (3,9,5,5) is already independently excluded at all nine slopes, so there is no value in regenerating only m=2 or claiming the broader total-size obstruction contradicted at m=7,8.
6. Only after exact transfer: apply the r=1 prime-power theorem and the fixed-row higher-weight criterion with their actual hypotheses. Any eliminated row must carry the explicit derivation and checked finite certificate. Keep remaining rows open.

## 4. Priority and tractable fallback

Highest mathematical ROI: implement the finite equivalent full-moment/remainder certificate and derive the first two genuine reduced weight blocks symbolically; the existing fixed-row full-row rank is excellent conditional mathematics but cannot currently prune arbitrary actual covers. Secondary: for small q rows, bypass reduction with the independent bipartite graph on x+y and x+my. A fixed A,B admits a balanced c,d cover iff there exists C of size c whose forced D_min has size at most d (and d≤q). A maximum matching of size >c+d certifies impossibility, but its converse only addresses total-size covers, not balanced feasibility. Enumerate normalized A,B only with a proved affine completeness map, and retain m explicitly. This supplies local closure evidence without any unproved algebraic transfer.

No general Erdős #203 theorem follows. Prior 48/48 census remains a finite root ledger, not a realized-cover census.
