# Independent W5–W8 council peer audit

Pinned review input d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e; W81 source and separately generated W4 exception ledger. **Scoped PASS; no global claim.**

## Finite exceptional roots
Independent direct-binomial coefficient construction and modular row-RREF quotient test (different coefficient and elimination implementations than the specialist's convolution/column algorithm), replay:
```
python3 -B w56_finite_peer.py ../w4/t01_ledger.json
```
Actual exit 0. 118 distinct (shape,q,m) roots: 110 inconsistent and 8 necessary-consistent. All 76 q>307 inconsistent. Per-case output in w56_finite_peer.json.

The exact feasibility reduction is sound. With h1=0, h2=t*u (nonzero t), W4 is homogeneous in t² and active h4, W6 in t³, h2*h4 and s² (h3=s*v). The joint system simultaneously allows all W4 solutions and W6 active coefficient variables; it does not choose a particular h4. A reciprocal tail above cap is uniquely determined by series inversion. W5 depends linearly on t*s and active h5, not on h4 (the latter would require h1); if the W5 quotient is nonzero, s=0. If W5 is consistent, W6 quotient condition reduces to t³*u+s²*v=0, where quotient vectors u,v depend only on the shape and field. If u=0, s=0 is permitted; otherwise a consistent nonzero ratio z=s²/t³ can always be realized over the odd prime field by t=z, s=z². Therefore no square-class assumptions or missing W4 freedom. Direct C/D slots beyond their degrees are zero; reciprocal A tail accounts for degree restrictions. B degree 11 requires no tail through W6.

## Characteristic-zero generic strata
Over QQ[m]/f embedded into an algebraic closure, homogeneous rescaling can normalize t to 1 because a square root of t^-1 exists. The gcd in s of the residual constraints is equivalent to simultaneous vanishing. All active matrices are full column rank in decisive weights, so solving linear coefficients and reducing modulo the common gcd is exact. Independent check of specialist code and extension replay (range through W11 instead of W9) confirm:
- (3,11,7,5) impossible W7; (3,11,6,6) impossible W8.
- Remaining (8,11,13,4), f=m+1, consistent necessary system through W11.
- Earlier four generic eliminations W6 match.
No all-prime inference follows from quotient-field rank or gcd. Enumerate specialization primes from exact denominator/resultant certificates, and separately handle all four generic rank-two strata. No claim of genuine cover from a consistent necessary system. Keep PR #2 HOLD and issues #3/#4 open.

## Stronger result: exact local cover family in the last generic stratum

Extended the recurrence to W20 including both A and B reciprocal tails (w56_char0_w20.py/json). The last stratum (8,11,13,4), m=-1 remains consistent through W20. Reconstructed all four polynomials (w56_char0_squarefree.py/json); each is squarefree over QQ. With common scale sqrt(12/5), their root sets are

- A={-4,-3,-2,-1,1,2,3,4}
- B={-5,-4,-3,-2,-1,0,1,2,3,4,5}
- C={-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8}
- D={-3,-1,1,3}.

Scale need not be present in Fq because the **unscaled integer sets themselves** satisfy the local coverage property: every (a,b) in A×B has a+b in C or a−b in D. An exact direct enumeration checks all 88 pairs. The missing sum values are ±5, ±7, ±9; each corresponding pair's difference belongs to ±1,±3. All sets retain their cardinalities modulo any prime q>=17 (largest diameter is 16), and direct reduction preserves coverage. This is an actual local configuration for every proper prime q>13, slope m=-1, not merely consistent moments. Same integer identity also works modulo q^r, with fixed m=-1, retaining cardinalities (not an arbitrary slope-digit lift theorem). This does not establish actual-prime realizability or a global cover. Do not try to eliminate this generic stratum by adding more local moment constraints alone. Focus on arithmetic support/multiplicity/CRT in this family and exact finite-prime specialization for the six eliminated strata. 
