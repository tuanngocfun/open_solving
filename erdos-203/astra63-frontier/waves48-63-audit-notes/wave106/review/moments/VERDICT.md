# Track 4: independent replay and extended local certificate

Scope: sharp finite covers with |A|=3, |B|=2c−1, |C|=|D|=c, slope m=1/e distinct from 0,1, and the exact W106 arithmetic root scan (4≤c≤41, 2c≤p≤10000, p prime, e=−8·3^(2c−1) mod p, e≠0,±1, U(c,c,2)=0). This does not settle global H3 or all slopes.

## Mathematical derivation

If a putative cover exists, translate A,B independently so their sums vanish (sizes nonzero mod p). Translate the corresponding C,D offsets and scale D by e to write the vanishing polynomial on A×B as the product of factors (x+y−C_i)(e*x+y−D'_i). The signed elementary coefficients of the latter offset sets are C_l,D_h. Complete homogeneous coefficients of A,B are A_i,B_j, from the reciprocal of their reversed monic root polynomials. For a finite set S of size n, the Lagrange weighted moment of x^(n−1+k) equals h_k(S), and is 0 for k<0 at nonnegative exponent. Multiplying the vanishing cover polynomial by x^u y^(w−u), 0≤u≤w, then taking the two Lagrange weighted sums yields necessary rows s=2−u (2−w≤s≤2):
sum_{i+j+l+h=w} A_i B_j C_l D_h U(c−l,c−h,s+i)=0,
where U(a,b,k)=[z^k](1+z)^a(1+e z)^b for a,b≥0, and invalid indices contribute zero.
The weight-0 row gives U(c,c,2)=0. Weight 1 uses rows 1,2: A1=B1=0 by translation, and the C1,D1 submatrix determinant equals −(c−1)(e−1)^3/2 on U(c,c,2)=0, nonzero in the search domain. Thus all four first moments vanish, not an extra assumption. Let h2=A2,h3=A3. Then the reciprocal series for A is 1/(1−h2 z²−h3 z³); h2=h3=0 cannot produce three distinct roots. For w=2..c the rows 0,1,2 determine B_w,C_w,D_w uniquely by the determinant w²(w+1)e(1−e)/2; for w>c offset coefficients vanish, row0 fixes B_w, rows1,2 impose necessary residuals. No need to wrongly truncate B's complete homogeneous sequence. The determinant's stated general hypothesis p>c is insufficient if w=c=p−1; the actual p≥2c domain makes it valid.

## Stock replay
- All four track4 scripts run: actual SymPy identity, 19/19 small mixed and 15/15 large mixed exclusions; 14/15 large pure both inconsistent.
- Standard master only executes symbolic identity script and that script hardcodes three aggregate counts. It does not execute any actual moment scan. Small pure scan not shipped as separate runner; independent code fills this evidence gap.
- Independent representation uses bivariate monomial dictionaries instead of stock r-polynomial machinery, exact Gaussian elimination, generating polynomial recurrence for U, deterministic primality and SymPy polynomial gcd on residuals. Mixed condition is checked via r=h3²/h2³ after removing the common nonzero factor. Exact numerical pure evaluations (1,0),(0,1) are valid by weighted homogeneity. All normalizations must be justified for split checks, as below.

## New finite extension: nine pure-branch survivors
Pure h2 branch has A roots 0,±sqrt(h2), so splitting with distinct roots implies h2 is nonzero square, and scale to h2=1. Pure h3 branch has cubic X³−h3, so splitting requires cube h3 and p≡1 mod3, scale to h3=1. Recover the B monic polynomial using the reciprocal of the moment series through b=2c−1; C,D monic polynomials from elementary coefficients. Distinct roots are necessary; enumerate all p possible roots exactly.

| c | p | surviving branch | distinct B,C,D roots vs required |
|---:|---:|---|---|
|5|131,601|pure h2|7,5,5 vs 9,5,5|
|9|19|pure h3|16,9,9 vs 17,9,9|
|13|31,47,89,281,1459|pure h2|19,13,13 vs 25,13,13|
|20|61|pure h2|31,20,19 vs 39,20,20|

All nine thus fail necessary distinct splitting. This upgrades the **local scanned** 25/34 to 34/34, pending independent council. It is not a global theorem nor closure of Issue #4.

Evidence: recheck.py, independent.log; split_check.py, split.log; full_split.py, full_split.log; stock logs. All integer/Fp operations; no floating point decisions.
