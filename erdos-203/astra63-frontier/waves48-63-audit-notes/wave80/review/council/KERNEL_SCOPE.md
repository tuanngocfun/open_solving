# M2 kernel/cubic edge-scope peer review

**PASS for canonical domain; do not generalize the finite gcd classification without assumptions.** The symbolic polynomial minors are genuine identities in balanced parameters. The M2-to-N2 scaling rank argument requires a legal K0 root (m != 0,1), K0' != 0 and invertible row/column scalars. In particular use q > max(a+1,b+1,c,d), and c,d >=2. The natural M2 coefficient indexing and 790-shape gcd scan in T01 apply to a,b >=3, c,d >=2. Do not infer that its nullity is always one: rank-three is the condition.

Two exact scope witnesses:
- Shape (2,5,2,3): K0=m²(2m+3) and P2=-16m²-22m+3, gcd over Q[m] contains 2m+3, outside {m,m+1}. At proper q=11,m=4 this is a legal root. First M2 row vanishes because a=2, hence rank <=2. The gcd support conclusion is a restricted census, not universal for all balanced shapes in the centering domain.
- Shape (3,4,2,3), q=5,m=3: K0=0, P2=0 mod 5, but M2=[[0,3,2,3],[4,4,2,2],[4,0,4,0]] has rank 3 (A,B,C minor 4 mod5). Thus q>max(shape) alone is insufficient. The stronger q>max(a+1,b+1,c,d) excludes this witness.

Independent direct-binomial census (kernel_scope.py) across balanced shapes 2<=a,b<=11, c,d>=1, with at least one a/b=2 or c/d=1, eligible primes <=47 and strong q threshold: 2,777 legal roots, all kernel identities held, all rank<=2, all matched cubic rank criterion in this finite sample. The zero column when c=1 or d=1 makes scaled-matrix invertibility fail; rank equivalence cannot follow by that same scaling argument. The edge branches should be handled separately if expanding theorem scope.

No issue with the 61 canonical W80 shapes (a>=3,b=11,c,d>=2), nor with the explicitly stated stronger threshold. Keep PR HOLD for remaining global mathematics; no new unconditional claim.
