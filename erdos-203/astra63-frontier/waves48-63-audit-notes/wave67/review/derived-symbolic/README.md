# Independent Wave 67 symbolic audit and half-slope structure

**Verdict: PASS for the stated finite generic Q(m) evidence; HOLD for Issue #4 and global Erdős #203.** The local-cover observations below are elementary constructions, not an Erdős #203 counterexample. Novelty relative to all earlier local-cover literature/Waves has not been established.

## 1. Step 4 and beta21

The sole Wave 67 artifact in `05_dir3_symbolic_step4_alignment/` is a log, byte-identical to the Wave 66 independent `check_step4_exact.log`. The checker itself is already in the pinned `ff87291` Wave 66 review artifacts; its absence from the incremental ZIP is not a new mathematical defect but means this section is not standalone. Reran that exact prior independent checker (`python3 -B -O check_step4_exact.py`) and got identical mathematical output for both balanced families, k=2..6 (10/10). The finite checks establish the original coefficient equations, reciprocal recurrence, leading valuations and pole numerator for those ten shapes. They do not constitute an unrestricted induction in k.

The independent beta21 guarded checker from Wave 66 is reciprocal-aware for both A/B, including inactive slots above cardinalities; therefore the finite-field truncation error of the older H3 solver does not transfer to the generic Q(m) witness. The modular witnesses prove existence of nonzero minors over Q(m); ranks can drop at exceptional finite-field values. A fresh guarded beta21 rerun at (p,m)=(1000000007,1234567) matches the Wave 66 log: 271 tuples, 0 survivors, 6,118 first-nonzero rank checks. The previous Wave 66 review retains the second witness, full derivation and precondition checks. Wave 67 adds no new symbolic range and no arbitrary finite-field theorem.

## 2. Complement duality: the four new local families are paired

Let F be a finite field, m nonzero and distinct from 1. A local cover in the H3 notation is the condition
$$
\forall (x,y)\in A\times B:\;x+y\in C\quad\text{or}\quad x+my\in D.
$$
Superscript c means complement in F. Define the map
$$
T(A,B,C,D)=\left(C^c,-D^c/m,((m-1)/m)A^c,-(m-1)B^c\right).
$$
Here multiplication of a set is pointwise. This maps covers to covers **at the same slope m**. To see this, choose x'=u in C^c and y'=-v/m with v in D^c. The unique solution to u=x+y and v=x+my is
$$
x=\frac{m}{m-1}(x'+y'),\qquad
y=-\frac{x'+my'}{m-1}.
$$
As u and v miss C and D, the original cover forces x outside A or y outside B, precisely the cover condition for T. Also T squared is simultaneous dilation by (m−1)/m, so T is a bijection onto the dual shape (q−c,q−d,q−a,q−b). Dilations commute with T; orbit sizes and counts are preserved. In odd prime fields all field elements sum to zero, so the zero-sum normalization is preserved. At q>3 squared field elements sum to zero as well; with normalized second moments (A2,B2,C2,D2), where A/B are homogeneous moments and C/D ordinary coefficients, the new v2 is
$$
(C_2,m^{-2}D_2,((m-1)/m)^2 A_2,(m-1)^2 B_2).
$$
In particular the v2=0 condition is preserved. Sharp cardinality c+d=a+b−2 is preserved exactly.

This pairs Wave 67 rows 13↔24 at q=17,m=9 and rows 26↔39 at q=19,m=10. Hence the matching counts (120,120 and 153,153) and orbit distributions in the two pairs are not unrelated empirical coincidences. The claimed 552 normalized covers can still be a legitimate total over distinct parameter rows, but not 552 inequivalent geometric constructions: the four new shapes give two complementary paired families. The existing O1 row contributes six normalized covers. No change to the reported 5/10 candidate classification is inferred from this duality alone.

`verify_complement_duality.py` independently checks the five supplied sample covers, their duals, zero sums, v2 transform, dilation orbits and T squared. Direct exhaustive equivalence checks over all nonempty proper sets at q=5, all sharp shapes, all allowed slopes: **300,000 PASS**. This code does not independently count all Wave 67 covers (the dedicated H3 reviewer does the exact classifier audit).

## 3. A simple infinite local half-slope construction

The surviving shapes at q=17,19 and m=1/2 admit a uniform construction for every odd modulus q=2s+1 and integer 1≤t<s. Use signed integer representatives mod q and choose
$$
\begin{aligned}
A &= \pm\{1,\ldots,s-t+1\},\quad B=\{-t,\ldots,t\},\\
C &= \{1-t,\ldots,t-1\}\cup\{\pm s\},\\
D &= \pm\{\lfloor t/2\rfloor+1,\ldots,s-\lceil t/2\rceil\}.
\end{aligned}
$$
All sets are symmetric and have zero sum. Sizes are
$$
(a,b,c,d)=(2(s-t+1),2t+1,2t+1,2(s-t)).
$$
These are positive proper sizes; c+d=a+b−2. Thus the associated four parallel classes (vertical and horizontal complements, two diagonal families) use 2q−2 lines.

**Proof of coverage.** Take x in A and y in B as signed representatives. Their integer sum z=x+y lies between −(s+1) and s+1. If its residue is outside C, the integers z=±s and ±(s+1) have already been removed (the latter wrap to ∓s modulo q), as have sums of absolute value below t. By simultaneous negation, assume t≤z≤s−1. Since y≤t, x=z−y≥0; as x is in A and A excludes 0, x≥1. Therefore
$$
t+1\le 2x+y=x+z\le 2s-t.
$$
Write w=2x+y. If w is even, w/2 is between floor(t/2)+1 and s−ceil(t/2). If w is odd, its half modulo q has negative centered representative of absolute value in the same interval: writing w=2r+1, that representative is r−s. Thus x+y/2 belongs to D. This is exactly the required cover. The proof needs oddness of the modulus but not primality; for the H3 field application restrict to odd primes.

Take t=5: q=17 gives row 24 exactly (including the supplied representative), q=19 gives row 39 via another explicit normalized witness. Complement duality gives rows 13 and 26, respectively. Moreover, for corresponding prime q>3, the homogeneous B second moment equals t(t+1)(2t+1)/6, nonzero as 1≤t<s and all numerator factors are strictly below q. Thus these constructions lie on the nonzero-v2 branch, consistent with the finite classifier.

`verify_half_slope_family.py` directly tests every parameter pair 1≤t<s over all odd q≤101 (including composites), **1,225 parameter pairs, 1,210,300 grid incidences**. The test additionally verifies that the D set is exactly the set of required residual values for each of these finite examples.

## 4. Implications for next wave

- Do not try to eliminate the half-slope residuals by a universally valid local obstruction; the infinite local constructions prove such an obstruction impossible at these shapes, even beyond the presently enumerated primes.
- Quotient local cases by complement duality (and separately check coordinate symmetries) before tallying independent families. The earlier Wave 47 local even-r family at slope −1 may be related by projective direction symmetries; no priority/novelty claim is made.
- The genuine remaining mathematical question is whether the local covers can arise from admissible global arithmetic congruence/lifting constraints of the pinned Erdős model, not whether local covers exist. Test a new arithmetic invariant that distinguishes local examples from realizable global systems. Until proved, maintain Issue #4 OPEN.
- Complete provenance and full replay Issue #3 in parallel. The preceding finite generic symbolic results do not close that independent gate.
