# Wave 105 Track 3 independent reciprocal-cover audit

**Verdict:** PASS for the numerical finite census with scope qualifications; retain Issue #4 OPEN. The evidence rules out the polynomial-tail proxy but does not yet transfer the conditional reduced (r=1) theorem to every admissible cover.

## Independent replay

Run `python3 -B independent_bridge.py > result.json` and `python3 -B moment_identity.py > moment_identity.json` in this directory. The implementation uses an independent linear geometric-series coefficient update and bitmask subset DP for the minimal-D condition.

| Census, m=2 | Covers | A1=0 | A1=0 not antipodal | Either tail violation through degree 6 |
|---|---:|---:|---:|---:|
| q=5, 2≤a,b≤4 | 6400 | 1280 | 0 | 6400 |
| q=7, 2≤a,b≤3 | 125440 | 17920 | 5068 | 125440 |
| q=7, 2≤a≤4, 2≤b≤3 | 206927 | 29561 | 9590 | 206927 |
| **q=7 full, 2≤a,b≤6 (new)** | **356573** | **50939** | **12726** | **356573** |

All published marginal h2/p2, A/B first moments, and proxy A/B counts match. In the expanded q=7 census, individual A and B truncation violations occur in 353829 and 353241 cases respectively; their union covers every case. These count precisely the minimal-D family with C a nonempty proper subset of A+B, not redundant arbitrary supersets of C or general D. The previous q=7 totals are restricted, not exhaustively all q=7 covers. The structured q=11 and q=13 searches each return exactly one published cover; they only test centered interval D, antipodal A of size 4, and B of size q-2.

q=13 control: the independent recurrence gives A6=7, A8=3, A12=1, A14=5, B12=1, B14=3, all 44/44 pairs covered, and A1=B1=0.

## A1 and normalization: proof, not just sample statistics

For a proper nonempty A over F_q and a fixed admissible local cover, translate A,C,D by u while leaving B unchanged. Cover validity, sizes, and inclusion-minimality of D are preserved. A1 changes to A1+|A|u; since 0<|A|<q and q is prime, the orbit has size q and precisely one u makes A1=0. Consequently 1/q is exact for any translation-invariant family under this action. It is *not* the frequency on the structured antipodal q=11/13 sample (there it is 1/1 by construction). The independent 13 translates of the q=13 positive control all preserve 44/44 coverage and enumerate every A1. The property A1=0 is coordinate-dependent; a reduced (r=1) theorem can only be transferred if its hypothesis and normalization are linked correctly. One must not simply translate an A1=0 actual cover to A1≠0 while assuming the reduced model is unchanged.

The Track 3 marginal h2_A and p2_A are not themselves the four-coordinate vector v2. In particular, h2_A=0 does not imply v2=0. Independent centered degree-balanced examples:
- q=5, m=2, A={1,2,3,4}, B={1,4}, C={0,2,3}, D={0}; all four first moments vanish, v2=(0,1,1,0), although h2_A=0.
- q=7, m=2, A={1,2,4}, B={0,3,5,6}, C={0}, D={0,1,2,4}; all four first moments vanish and v2=(0,0,0,0).
Both are actual covers and satisfy c+d=a+b−2. These establish existence of the zero-vector branch in a local example, but the marginal counts do not establish its frequency for all H3-admissible covers.

## Why nontruncation is universal

If |A|≥2, the denominator P_A(t)=∏_{x∈A}(1−xt) has positive degree (at least one nonzero x). If its reciprocal were a polynomial, the equality P_A(t)H_A(t)=1 in F_q[t] would contradict additivity of degrees. Thus h_k(A) cannot vanish for all k>|A|, even when some particular finite coordinates vanish. A block of deg(P_A) successive zeros after k≥deg(P_A) is also impossible by the fixed-order recurrence, since that would force a polynomial reciprocal. Identical reasoning applies to B. This is independent of the finite census.

## Exact four-factor moment bridge (new), no reduced r=1 premise required

Suppose a finite-field cover satisfies c+d=a+b−2. Define Q(x,y)=∏_{u∈C}(x+y−u)∏_{v∈D}(x+my−v), identically zero on A×B. Define the weights $\lambda_A(x)=1/\prod_{z\in A,\ z\ne x}(x-z)$, and similarly for B. The Lagrange moment identity gives
$$
\sum_{x\in A}\lambda_A(x)x^j=\begin{cases}0&0\le j<a-1,\\h_{j-a+1}(A)&j\ge a-1.\end{cases}
$$
Analogously for B. For every w≥0 and 0≤t≤w, multiply Q by x^(w−t)y^t, and sum over A×B with the product weights. The result is zero. Expanding the two linear forms gives precisely the full four-factor moment equation in degree w with exponents i=a−1−w+t and j=b−1−t, **using reciprocal-series h_k on A,B and finite signed elementary coefficients on C,D**. Terms with negative exponents in the coefficient extraction are zero; do not truncate h_k(A),h_k(B) by cardinality. The control verifies all 231 residual rows through w=20, and both new centered examples verify w≤8. This supplies an elementary realization link to the four-factor moment oracle; it does not establish that the separately reduced full-row r=1/r≥2 systems follow.

## Acceptance recommendation

- RELEASE the exact reciprocal calculations and stated restricted census as local evidence.
- Correct wording “full q=7” and “1/q for q=11,13” if used without qualifications. Separate marginal diagnostics from v2 normalization; use the explicit centered local examples above.
- Do not close Issue #4 or merge PR #2 based on this Track. Next prove, from the exact moment functional under the correct degree/normalization hypotheses, the reduced systems and every singular case; independently characterize admissible shapes rather than extrapolating from local cover census.
