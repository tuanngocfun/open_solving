# W105 follow-up: original H3 moment rows versus the expanded proxy

**Decision:** RELEASE exact local algebra and two specific balanced-local exclusions; HOLD the original full-row transfer, Issue #4, PR #2. No claim about all periods, all H3 shapes, or solving Erdős #203. The check is independent, integer arithmetic only. Run `python3 -B check.py > result_B.json; python3 -BO check.py > result.json; cmp result_B.json result.json`; both ran byte-identically.

## 1. Exact row range and normalization theorem

Let prime p, sets A,B,C,D in F_p with sizes a,b,c,d, degree balance N=c+d=a+b−2, nonzero slope m, and Q(x,y)=prod_{z in C}(x+y−z) prod_{z in D}(x+my−z). Assume Q vanishes on A×B. Put e=1/m and U_s(c,d)=[z^s](1+z)^c(1+e z)^d. Write h_i(A),h_j(B) for complete homogeneous reciprocal moments, C_l,D_h for signed elementary coefficients (zero beyond set sizes), and Dhat_h=e^h D_h. Weighted Lagrange extraction of x^u y^v Q for nonnegative u,v with u+v=w yields exactly

$$
\sum_{i+j+l+h=w} h_i(A)h_j(B) C_l\widehat D_h U_{s+i}(c-l,d-h)=0,
\quad s=a-1-u\in [a-1-w,a-1].
$$

Here invalid polynomial indices are zero. Reason: the Lagrange sums of x^n and y^n vanish below a−1 and b−1 respectively, and give the indicated reciprocal h above them; divide all terms by m^d. This matches the original W104 `build_mk_fq` and `rhs_w_direct_oracle_fq` row convention.

For a=3, w=2 only gives s=0,1,2. The W105 expanded range s=0,...,N−2 is **not implied**; each extra row s>2 would require u<0. One cannot invoke weighted Lagrange sums for those negative monomial powers. Moreover for ANY w> a−1, at its first row s=a−1−w, the only possibly active convolution term is i=w and j=l=h=0, and its coefficient U_(a−1)(c,d) is exactly weight-zero coefficient, zero on a genuine cover. In particular the W102 generic ALLK_REVIEW.md assumption that the first active A3 row has a nonzero coefficient forcing A3=0 fails for every actual weight-zero root. This is a transfer issue, not a refutation of the conditional full-row algebra theorem.

For eps=1, m=1, Q is product in x+y and coverage implies A+B⊆C∪D. Cauchy-Davenport gives |A+B|≥min(p,a+b−1), so for N<p the degree-balanced cover is impossible without any expanded row reasoning. In the original W104 H3 root filter m=0,1,−1 are excluded; singular m=1 diagnostics are therefore not those live roots.

Actual counterexamples to universal extra-row inference, all centered:
- p=7,m=1,A={0,1,6},B=F7 minus {0},C=A,D={2,3,4,5}. Weight-two h2 vector=(1,0,6,1), h1 all zero. N=7, true rows (0,0,0) but expanded rows s=0..5 evaluate (0,0,0,0,0,1). All 36 moment rows through N vanish. This is a general degree-balanced local cover, not the odd b,c=d family or an allowed original H3 slope.
- p=11,m=2,A={1,2,8},B=F11 minus {0},C={5,7,10},D={0,3,4,5,6,7,9,10}. N=11, centered actual h2(A)=7, h3(A)=5, true rows vanish (78 through N) and the expanded weight-two rows are nonzero. Shape (3,10,3,8) is not c=d. Demonstrates that even A3≠0 and extra-row failure can occur at allowed m≠0,±1.

## 2. Genuine first-order centering in balanced cases

If 0<a,b<p, translate A and B to zero first moments, with compatible translations of C,D. For a=3 weight-zero gives U2=0. With T=c+d e, weight-one rows s=1,2 have remaining C1,Dhat1 determinant (1−e)[(T−1)(T−e)−U2]. At U2=0 the singular branches are T=1 or T=e: in the first, the C column is zero and Dhat1 forced zero; in the second, Dhat column is zero and C1 forced zero. For c=d and 0<c<p, e∉{0,1}, neither is possible. For T=1, U2=0 gives c(1+e²)=1 while T=1 gives c(1+e)=1; subtract, contradiction. For T=e, U2=0 gives c(1+e²)=e² and multiply T=e by e to obtain c(e+e²)=e²; subtract, contradiction. Thus all four first moments vanish in the balanced family used below.

Centered size-3 A has root polynomial X³−h2(A)X−h3(A), and reciprocal recurrence h_n=h2 h_(n−2)+h3 h_(n−3), with h0=1,h1=0,h_(negative)=0. The branch h2=h3=0 is impossible because it forces A all roots of X³, hence not distinct. No assumption h3=0 is valid for other branches.

## 3. New scoped exclusions via true weight hierarchy

Scope: a=3,b=2c−1,d=c, c=4..41 (balanced k=2..20), p prime 5..10,000 with p>b, prescribed e=−2^a·3^b mod p, e∉{0,1,−1}, and exact weight-zero U2=0. These yield 34 root cases, all explicitly listed in result.json. This is a finite diagnostic of those 34; it does not enumerate all number-theoretic support.

For weights 2 through c where C_w,D_w present, the last-three normalized columns B,C,Dhat have determinant w²(w+1)e(1−e)/2 (original exact binomial identity). Under these hypotheses it is nonzero at w≤6 and c≥w, so B_w,C_w,Dhat_w uniquely determined by the lower known convolution. Above c, only B_w is a new unknown (A recurrence fixed, C/D polynomial finite); B column has U0=1 at s=0, so either inconsistent or unique. The independent code solves **every real row** s=2−w,...,2, never extra rows.

All computed coefficients are weighted-homogeneous polynomials in h2,h3, weights 2,3, since all linear coefficients depend only on p,e,c, and all forcing is convolution of lower weights. In the pure h2≠0 branch h3=0, every check at weight w is proportional to h2^(w/2) or zero; in the pure h3≠0 branch h2=0 it is proportional to h3^(w/3) or zero. Hence setting the nonzero variable to one preserves consistency in these branches. In the mixed branch through w=5 each weight 2..5 has exactly one possible weighted monomial (h2, h3, h2², h2 h3); evaluating both at 1 preserves zero/nonzero. At w=6 the mixed branch has two monomials h2³,h3², so this unit test is NOT used there.

For c=4, exact arithmetic roots p=29 (m=16) and p=607 (m=295), all three possible nontrivial branches fail:
- h2≠0,h3=0: w=6 inconsistent.
- h2=0,h3≠0: w=6 inconsistent.
- h2≠0,h3≠0: w=5 inconsistent.
Since h2=h3=0 contradicts distinctness, neither p can admit a genuine centered local cover of shape (3,7,4,4) at the given slope. Branch outcomes include B_w forced by a row and nonzero residual rows in result.json. These are genuine local exclusions, not a full-period or global theorem. For the remaining 32 roots the tests provide only branch-specific diagnostics; no claimed complete classification.

## 4. Handoff

Replace the expanded full-row inference with genuine moment rows. Revisit any conclusions that assumed the first active A3 weight-3 row forces A3=0. Work with the true size-three recurrence and weighted-homogeneous polynomial constraints; for mixed weights≥6 use ratio h3²/h2³, not the unit substitution. For other shapes or singular denominators, retain explicit full linear-system ranks and cover realizability. No new canonical frontier count is implied.
