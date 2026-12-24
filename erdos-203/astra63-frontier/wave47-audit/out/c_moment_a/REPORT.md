# Council A: critical audit of full q=29 moment elimination

**PASS, local finite-field classification candidate only.** No false elimination mechanism found; all five LIVE offsets are genuine covers. This does not settle unrestricted Erdős #203.

## Mathematical derivation

Let A and B be complements of vertical/horizontal line-offset sets, of sizes alpha=29-a, beta=29-b; C,D are the offsets for x+y and x+my, respectively. Coverage requires P(x,y)=prod(x+y-c0) prod(x+my-d0)=0 on A×B. All 57 canonical rows have a+b+c+d=56, hence c+d=alpha+beta-2. For monic root polynomials p_A,p_B, the weighted grid sum of x^u y^(w-u) P(x,y)/(p_A'(x)p_B'(y)) vanishes. By Lagrange interpolation, the weighted monomial sum in one dimension is h_(i-(alpha-1)) if i>=alpha-1 and zero otherwise, where h is the complete homogeneous polynomial of the root set. This identity follows for all i from the generating function reciprocal of the elementary symmetric polynomial generating function.

In a term e_dc(C)e_dd(D) with sign (-1)^(dc+dd), x exponent must be i=alpha-1-u+da; y index then gives db=w-da-dc-dd. The coefficient of x^i in (x+y)^(c-dc)(x+my)^(d-dd) is exactly the binomial convolution in poly(). This independently proves terms[w][u] are necessary equations. The degree-w unknowns are linear because every remaining index is zero in a term containing that unknown; coefficient for h_w(A/B) is (-1)^(w+1) by generating-function recurrence; coefficient for e_w(C/D) is direct. Test script check_moments.py independently evaluates weighted sums directly from random distinct root sets, 16 configurations for four canonical shapes and every u<=w<=max(size); all equal expanded expression.

## Search completeness

- Since all sizes are between 2 and 28, centering A, B by simultaneous translations on x and y is valid (size inverse modulo 29 exists) and C,D transform accordingly. The M1 system has all four columns here; its unique solution e1(C)=e1(D)=0 is checked before any elimination, otherwise HOLD. No accidental centering restriction.
- Homothety by any nonzero t multiplies e_j by t^j, preserves all equations and distinct-root conditions. Degree-2 representative selection uses full scalar group; degree-3 uses stabilizer of selected e2 and keeps zero tuples. No orbit is discarded entirely. Later degrees not pruned by symmetry.
- RREF operates over F29: pivots normalized, eliminated across all other rows, inconsistent zero rows rejected; every free coordinate tuple is enumerated. For each branch all active e_w values are assigned and reset after a failed branch; lower-degree arrays preserved.
- For size 2..5 every centered distinct-root set is generated exactly once by taking the largest member z=-sum(E) mod 29 and requiring z>last member. Prefix feasibility is necessary. For bigger sets feasibility is deferred until w>=size; the monic polynomial must have exactly size distinct roots in F29. Both filters are sound. W=max(size) includes every elementary symmetric coefficient; a valid cover must therefore produce a terminal branch. The code does not claim necessity implies sufficiency: direct witness verification required.
- Cap counts feasible nodes at each degree and raises TIMEOUT, never converts cap exhaustion into ELIM. All supplied records are 52 ELIM / 5 LIVE, with no HOLD/TIMEOUT. Omitted degree-0 and degrees >W equations can only weaken elimination; not false kills.

## Independent witness verification

check.py reconstructs root sets directly from e_j without using moment solver, requires distinct cardinalities and zero sums, and enumerates all 841 field points. Five of five cover 841/841. Exact root sets in check.log.

## Remaining qualification

Input census/orbit representatives and earlier eliminated or witness rows depend on separate Wave39–46 provenance audits. This audit establishes soundness of the new local moment test and verifies all five survivors, not a proof for more directions, other q, or infinite-period/hybrid covering systems. A portable release should freeze exact input hash, publish direct witness vectors, maintain explicit timeout semantics, and add regression fixtures for scalar zero orbit and M1 singular handling. 
