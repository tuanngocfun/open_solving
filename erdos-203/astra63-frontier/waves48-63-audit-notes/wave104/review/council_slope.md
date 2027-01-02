# Council review: H3 full-row r=1 theorem

**RELEASE (conditional algebra only); HOLD Issue #4.** For p an odd prime ≥5, N≥4, ε=1 and A1 nonzero, rescale unknown coefficients by A1. At r=1 no higher A coefficients enter. Write b C(N,s)+S C(N−2,s)+C(N,s+2)=0, for s=0,…,N−2, with S=c1+d1. The rows s=0,1 have coefficient determinant −2, so give a unique (b,S). The determinant for rows 0,1,2 is ±6 C(N+1,4); its zero condition is exactly N mod p∈{−1,0,1,2}. Direct substitution verifies b,S are (−1,0),(0,0),(0,0),(0,−1) in those respective cases.

* N≡0 or 1: last row would force C(N,N)=0, contradiction.
* N≡2: full rows imply the polynomial identity (1+2x)((1+x)^(N−2)−1)=0, contradiction over the integral domain F_p[x] since N≥4.
* N≡−1: all binomial coefficients alternate +1,−1 starting at degree 0, hence multiplying (1+x)^N by 1+x gives 1+x^(N+1), since the top coefficient equals 1. Write N+1=p^e u with p∤u; if u>1 then the x^(p^e) coefficient of (1+x)^(N+1) is u≠0 by Frobenius, contradiction. Conversely if N+1=p^e, Frobenius yields alternating coefficients and solution (b,S)=(-1,0).

Independent brute force in `council_slope_check.py`: 873 complete modular systems, enumerated **all** b,S in F_p² in reverse-row order. Every result agreed with the prime-power criterion, and each survivor had unique b,S=(-1,0). This differs from the first review's closed-form substitution.

Caution: A1≠0 is essential (A1=0 trivially gives b=S=0 for all N); ε=1, p≥5, normalized unit constant coefficients and the entire s row range matter. This is a conditional coefficient-system theorem, not an arithmetic realization theorem for actual reciprocal finite-field covers. No conclusion for the surviving q13 cover, no unconditional H3 result, no new frontier IDs. The single fixed-A survivor N=10,p=11 lies on p^1, consistent with the theorem.
