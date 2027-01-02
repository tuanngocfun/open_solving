# Independent peer: genuine integer local cover for (8,11,13,4), m=-1

**PASS, with a stronger all-proper-prime statement:** the reported characteristic-zero polynomial solution is simply a dilation of an explicit integer set cover, so no splitting hypothesis is needed if one changes normalization.

Let
- A = {-4,-3,-2,-1,1,2,3,4};
- B = {-5,-4,-3,-2,-1,0,1,2,3,4,5};
- C = {-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8};
- D = {-3,-1,1,3}.

For each of 88 integer pairs, a+b belongs to C or a-b belongs to D. The exact disjoint counts are 60 sum-only, 16 difference-only, 12 both, zero uncovered. A transparent proof without code: since a∈A and b∈B, sums lie in [-9,9]; missing sums are ±5, ±7, ±9. For positive missing sums, sum 5 arises from pairs (1,4),(2,3),(3,2),(4,1) (differences -3,-1,1,3); sum 7 from (2,5),(3,4),(4,3) (differences -3,-1,1); sum 9 only (4,5) (difference -1). Negative cases follow by negation. Correction for sum 5 also includes no additional pairs because b≤5 and a≠0. 

The original four monic polynomials are precisely products over sS with s²=12/5 and S one of A,B,C,D: for each positive i∈S use factor z²−12 i²/5, and include z iff 0∈S. All four are squarefree over Q; direct successive monic division in Q[y][x] and Q[x][y] gives zero remainder for P_C(x+y)P_D(x−y) modulo (P_A(x),P_B(y)), both in the original normalization and integer one. Executed standalone `python3 -B cover_peer.py ../m3m2/w17_extension.json` exit zero; evidence cover_peer.json.

## Reduction and scope

Since each displayed set has diameter ≤16, reduction keeps distinct elements within each set for every modulus N≥17, in particular each proper prime q>13 (and all q^r). The integer pair identity survives reduction automatically. Symmetry centers all sets; sum of A²=60 is nonzero modulo every proper prime. For m=-1 the integer M2 matrix is [[0,-156,-77,143],[286,-208,-11,-143],[286,0,99,-429]], whose four maximal minors are 327184, −4253392, −1799512, 981552. Their gcd is 163592=2³·11²·13², so rank is three at every proper prime. Consequently this shape is a genuine surviving local cover, with v2≠0, uniformly across all proper primes, not merely a consistent necessary moment system. A fixed original normalization over Fq itself splits only when 12/5 has a square root there (for q>13); the integer dilation construction avoids this condition. The argument for N≥17 requires only local additive ring cover; rank and v2 claims above are for proper prime fields.

This is not a counterexample to Erdős #203: it addresses only the local four-set model, without genuine-prime assignments, multiplicity constraints, CRT compatibility with other components or global covering conditions. It does decisively rule out eliminating this stratum solely by additional necessary moment identities of the same local model. Focus subsequent research on its extra arithmetic/global restrictions, or other unresolved finite exceptions. HOLD default merge and keep Issues #3/#4 open.
