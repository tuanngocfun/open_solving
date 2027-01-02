# Wave 80 T01/T02 independent mathematical audit

**Disposition: PASS for the stated canonical local rank census; HOLD global closure.** At pinned HEAD `44bd926ac607c66503de672eedaa36e86324b3a2`:

- `ERDOS_REPO_DIR=/tmp/repo_w80 python3 -B -O w80_t01_ode_centering_and_m2_theory.py` exited 0, canonical 61 shapes / 526 legal roots and broad 729 shapes / 3,447 roots. No non-centered exceptions.
- `ERDOS_REPO_DIR=/tmp/repo_w80 python3 -B -O w80_t02_all61_m2_v2nonzero_exhaustive.py` exited 0, 75/75 known nongeneric loci, four generic m=-1 shapes; no missing or unexpected cases. Raw JSON accompanies this review.

## Independent symbolic and low-degree certificate check

Using SymPy with symbolic parameters a,b,c,m and d=a+b-c-2, expanded the four maximal-minor identities of the stated N2 matrix and P2(-1)=-3(a-b)(d-c); all are identically zero after subtraction. The scaled kernel of N2 is [m(m-1), -(m-1), m, -m], whose image is identically zero; the given M2 kernel follows by inverse column scales.

Independently replaced the degree-large raw-minor resultant with the cubic P2 resultant. Strip only slopes 0,1,-1, then factor Res(K_stripped,P2_stripped), intersect polynomial gcds over each proper prime, enumerate linear factors, and check each candidate in original K and P2. This is sufficient because for canonical a,b<=11 and proper q>max(shape), q>=13, all column/row scalars are invertible at legal slopes and K' != 0. The independent ledger reproduces all 75 keys exactly, four generic shapes, 56 resultant primes; maximum cubic resultant size **77 bits**, versus 368 bits in the raw-minor method. Largest prime **25,120,079,551,667 < 2^64**, so the factor primality tests fall in the deterministic range of SymPy's isprime. This is a useful simplification of future portable certificates.

A separate expanded scan of **4,096** balanced shapes a,b=3..18, c,d>=2 with exact integer polynomial gcd likewise found no common factor of K and P2 outside m,m+1. This is out-of-sample supporting evidence, NOT an all-shape theorem. See independent_symbolic.py and independent_cubic.py.

## Scope and writing corrections

1. The displayed kernel vector is a nonzero kernel vector under the proper-prime scaling assumptions; it spans the kernel **only when rank=3**. At rank drops the nullity is >=2.
2. The cubic criterion is stated only for a legal root of K and q>max(a+1,b+1,c,d), with a,b>=3,c,d>=2. T01's entry identities are checked per shape; the symbolic factorization of N2 alone does not prove the contiguous-shift identities for all shapes. The script is not an unrestricted all-shape proof.
3. The m=-1 criterion means rank drop iff a=b or c=d **conditional on K(-1)=0** with the proper scaling assumptions. Generic m=-1 families are distinct from the finite 75 nongeneric keys.
4. Rank-3 for M2 is not by itself a proof of no cover or v2!=0 closure; its one-dimensional kernel permits nonzero formal moments, requiring higher moment/cover constraints. The 22 cover-bearing keys and generic branches are not eliminated by this computation.
5. T02 says 61 irreducible stripped nontrivial factors across 61 shapes. The checker confirms squarefree factors and no generic non-minus-one rank drop; the number of factors equals the number of shapes in this census. Keep the scope restricted to these canonical shapes.

No mathematical blocker was found in the finite T01/T02 outputs. This does not resolve issue #4 or establish an unconditional theorem for Erdős #203.

## Cross-peer review of T03 reciprocal corrections

Independently checked the A reciprocal-series tail using q=101, formal denominator 1+sum p_j z^j, and the recurrence h_n=-sum_{j=1}^{min(n,a)} p_j h_{n-j}, for 324 parameter tuples across a=3..11. Because h1=h2=h5=0, h6=h3^2 when a<6, h8=h4^2 when a<8; after h4=h5=0, h9=2h3 h6-h3^3 for a<9. All passed. The correction applies only to reciprocal columns A/B; the B size is 11, and C/D are polynomial factors rather than reciprocals, so absence of these tail corrections is acceptable there. In particular, W8 elimination uses h3*h5=0 and only h4^2, and W9 uses h3*h6 and the triple-h3 term. Source T03's a==3 restriction and omitted h8 term are not justified; the peer's recheck is needed to validate the finite count. No implication of H3 closure outside the v2=0,v3!=0 branch.
