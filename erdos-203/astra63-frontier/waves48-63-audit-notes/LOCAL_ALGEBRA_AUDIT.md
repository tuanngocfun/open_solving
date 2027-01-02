# Direction 3: mathematical and checker blockers

**HOLD** beta11 H3 48/48 exhaustive certificate, and any unconditional all-k Step 2 theorem. No claim that an actual covering counterexample has been found.

Original source: `src/wave_63/w63_s6_beta11_h3_complete/complete_beta11_h3_47_48_and_cofactors.py`.

## P0-1: incompatible branch intersections (lines 827, 847–920)
W5 can hold trivially at v3=0 even if a nonzero-v3 resultant R5 does not vanish. The code initializes g_46 from cof_rem = gcd(cof4,R5*g_u3_0) then intersects with R6 terms derived under v3=0. Neither constraint is globally necessary across both branches. Correct candidate prime support is a union of branch supports (e.g. lcm), not an intersection. Retain nonzero branch and zero branch independently; the zero branch starts from cof4, and only applies valid R6 constraints with rank exceptions. Toy support example cof4=143, nonzero branch constraint 11, zero branch constraint 13: the intersection is 1, union 143.

## P0-2: wrong projective root (lines 647–650)
For homogeneous Q(t1,t2)=t2*(bq*t1+cq*t2) and bq nonzero, the finite root is (-cq/bq,1) not (1,-cq/bq). At q=13, bq=1, cq=2, correct roots [1:0] and [11:1]; the code's [1:11] has Q=6 mod 13. Correct the vector and test all projective roots over small fields.

## P0-3: repeated-factor term in RHS5 (lines 525–543, 801–814)
The two coefficient loops allow i2=i3 and then add both exponents to the same directional factor. In the product of four polynomials, one coefficient per factor is chosen. The source's separate symbolic beta18 implementation (convolution lines 296–332) confirms this. For (a,b,c,d)=(6,11,10,5), m=2, q=101, v2=v3=(1,0,0,0), all other lower coefficients zero, the degree-5 mixed RHS is zero; the two-loop implementation gives [96,45,55,58,95,31]. Exclude same-factor choices in both implementations, audit other mixed terms and rerun the complete H3 census, not just rows 47/48.

## All-k Step 2 (proof completeness)
The SymPy recurrence proof assumes a reduced system from M_{2r} and base conditions. Its induction and fresh k=10 check do not establish those premises. Derive the original matrix reduction symbolically, including singular loci and denominator conditions, and verify r=1 explicitly. A possible route is normalized leading terms: columns B,C,D reduce to V(c), V(c-2r), V(c), where V(x)=(1,x,x(x-1)/2); D-B begins at order epsilon with -2r W(c), W=(0,1,c). The cross product of V(c) and V(c-2r) dotted with W has magnitude r(2r+1), nonzero. Audit the sign and normalization convention and prove the induction valuation and cancellation directly from the original matrices. This is a proposed repair path, not a released proof.

## Next gate
1. Repair all three defects and use direct coefficient extraction as independent oracle on small cases.
2. Recompute all 48 beta11 H3 rows and their cofactor support, including all prior eliminated rows.
3. Reproduce 10 LIVE_W6_SURV cases at higher degree and derive the matrix recurrence separately.
4. Add mutation tests that reject dropping a branch, reciprocal projective roots and repeated-factor products.
