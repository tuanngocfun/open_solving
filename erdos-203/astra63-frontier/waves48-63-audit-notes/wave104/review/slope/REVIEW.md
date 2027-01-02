# Wave104 Track5 independent review

**PASS within the fixed (A(t)=1+t^2), balanced families, finite scope. Issue #4 remains OPEN.**

- `python3 -BO independent_slope.py` independently constructed Pascal rows by multiplying ((1+x)^N) coefficient-wise, used aggregate (H=CD) rather than producer convolution, and enumerated all aggregate histories through the stated cap (including every rank-one choice).
- 1,227 primes, 38 families, 46,626 family-prime pairs, 83 slope hits across 39 primes; 25 minor-consistent and 58 minor-inconsistent, all 25 minor systems have an aggregate history to min(k,5). All 24 claimed full-row r1 failures have the same mismatch counts and earliest mismatch rows as the producer; the sole full-row survivor is odd-balanced k=2, (a,b,c,d)=(3,9,5,5), N=10, p=11 through r2. No elimination occurs at later steps within the full-row scope. 173 first-order split choices were independently checked.
- `python3 -BO w104_h3_slope_singular_25.py --out stock_BO.json` reproduced the complete supplied JSON except optimization flag.
- The producer's `full_row_eliminated_at_r1` is calculated as total eliminated, not literally first-step count. It is correct at the default cap, but for other custom parameters the label should be computed explicitly. Likewise the rank-drop branch chooses one representative rather than all paths; at default p=5, r=5 this is terminal and the classification is sound as an existence test.
- This is a local coefficient system with fixed A, not a proof that an actual reciprocal finite-field cover induces those A coefficients, nor a proof for all k, exponents, or actual primes.

## New conditional all-N full-row r1 theorem

For prime p>=5, integer N>=4, eps=1 and a nonzero first coefficient A1, the entire system (s=0,...,N-2) is consistent **iff N+1 is a power of p**. Normalize A1=1 by scaling. The first three rows imply N mod p belongs to {0,1,2,-1}, as proven by the determinant 6*C(N+1,4). The first two rows (nonzero determinant -2) uniquely fix b,S.

* N≡0 or 1: b=S=0, impossible since last row contains C(N,N)=1.
* N≡2: b=0,S=-1. The full rows imply C(N,s+2)=C(N-2,s), i.e. (1+x)^N=1+2x+x²(1+x)^(N-2). Rearranging gives (1+2x)((1+x)^(N-2)-1)=0 in F_p[x], impossible for N>=4.
* N≡-1: b=-1,S=0; full rows are C(N,s+2)=C(N,s). Since C(N,0)=1 and C(N,1)=-1, all coefficients alternate, equivalently (1+x)^(N+1)=1+x^(N+1) (N is necessarily even if N+1 is an odd prime power; odd N is ruled out by C(N,N)=1). Characteristic p binomial expansion or Lucas theorem implies N+1 is a power of p: write N+1=p^e u with p not dividing u; if u>1, coefficient x^(p^e) is u≠0, impossible. Conversely the Frobenius identity gives alternating coefficients.

Independent stdlib check `python3 -BO r1_full_theorem.py` verifies every pair for primes 5..250 and N=4..500 (see JSON). This theorem removes dependence on the A higher coefficients at r1 but **still assumes A1≠0**; do not promote to actual covering systems until the reciprocal bridge proves it applies.
