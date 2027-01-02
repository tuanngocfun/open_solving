# W102 — original binomial columns / All-k Step 2

**Verdict:** PASS for the two advertised formal determinant identities; HOLD for original-geometric Issue #4. The supplied proof is a reduced linear-algebra check, not an all-k proof from the original matrices. No new finite-period exclusions or global conclusion.

## Reproduction and novelty

- The unmodified stock script fails in a clean environment because its unconditional report destination `/tmp/w102_subagent6/track6_allk_step2_report.json` has no parent directory (`stock_clean.log`, exit 1). This is also a portability defect for the master regression, which invokes it without creating the directory.
- A review-only copy `replay_stock_portable.py` changes exactly that output path, not the mathematics. Its ordinary and optimized runs both PASS, all mathematical JSON fields exactly identical after removal of the optimization flag.
- The stock program *assumes* `B = V(c)`, `C = V(c-2r)`, `D = V(c)-2r*eps*W(c)+O(eps²)` from the suggested repair in `LOCAL_ALGEBRA_AUDIT.md`. It neither derives the original binomial columns nor constructs the original right-hand side, verifies reciprocal normalization, or proves induction. Evaluating the reduced determinant for r=1 is not the original M2 base-case derivation.
- The determinants themselves are not new: the repository's W65 `review/derived-matrix/README.md` already gave the full determinant and Cramer/induction argument, and W66 `review/derived-symbolic/check_step4_exact.py` independently checked the reciprocal-aware all-row systems for both balanced families at k=2..6. Those earlier results remain scoped to generic Q(m).
- W66 `review/VERDICT.md` withdrew the earlier finite geometric active-slot truncations (A/B are reciprocal Lagrange moments, not finite polynomial coefficients). W102 cannot reverse that correction. The 48-row cofactor-support replay, finite exceptional loci and actual-prime transfer are separate obligations.

## Independent exact identity from the original columns

Take the original convention K(i,j,c,d) as the coefficient of x^i y^j in (x+y)^c(x+my)^d; put ε=m^{-1}. The row-normalized coefficient is

$$U_s(c,d)=m^{-d}K(s,c+d-s,c,d)=\sum_{j=0}^{s}\binom{c}{s-j}\binom{d}{j}\varepsilon^j.$$

The columns on the last three original rows at weight w are explicitly

$$F(c,d)=(1,c+d\varepsilon,\binom c2+cd\varepsilon+\binom d2\varepsilon^2)^T,$$
$$B=F(c,d),\quad C=F(c-w,d),\quad \widehat D=F(c,d-w).$$

Here the unknown in the last column is the normalized coefficient ε^w times the original D coefficient. Subtract B from C and D, then compute the remaining 2x2 determinant. The exact identity is

$$\det[B,C,\widehat D]=\frac{w^2(w+1)}{2}\varepsilon(1-\varepsilon).$$

At w=2r, this is 2r²(2r+1)ε(1−ε). Its ε-leading term and det[V(c),V(c−2r),W(c)] = −r(2r+1) agree with the W102 script; the derivative V'(c) instead gives −2r². Over odd characteristic, singular specialization occurs precisely at ε=0, ε=1, or p|w(w+1). The finite slope m=1 remains singular even if p does not divide r(2r+1); formal invertibility for ε an indeterminate does not imply invertibility at arbitrary finite slopes. Characteristic 2 needs separate treatment.

For the original weight 2 right-hand side, A has entries U_{s+2}(c,d), s=0,1,2 under gauge A₂=1. The Cramer numerator for Dhat is det[B,C,-A], and direct coefficient extraction gives numerator at ε=0 equal to 6 C(c+1,4); at ε=1 equal to 6 C(c+d+1,4). The denominator is 6ε(1−ε). In characteristic zero this gives the genuine base leading coefficient d₁=C(c+1,4) and a genuine pole at m=1 when c+d≥3.

Replay `python3 -B check_full_columns.py` and `python3 -BO check_full_columns.py`: byte-identical PASS, symbolic identities plus **2,100** direct integer column determinant comparisons, **3,552** odd-prime specializations (477 singular; 197 slope-only, 237 characteristic-only), **598** recurrence coefficient checks and **46** terminal leading-coefficient checks. Integer tests use direct binomial coefficient summation in m rather than the normalized symbolic columns. These are exact diagnostics, not new geometric exclusions.

## Explicit conditional generic all-k derivation (not a finite-characteristic proof)

For the balanced families (a,b,c,d)=(3,4k−1,2k,2k) or (3,4k+1,2k+1,2k+1), k≥2, assume the original coefficient identities, reciprocal A/B and finite polynomial C/D model and translation-normalized h₁=0 over Q(m). Consider a putative solution with nonzero h₂. The w=2 B,C,D minor above forces A₂≠0; at w=3 the first active A row (where B,C,D are zero) has nonzero coefficient and forces A₃=0, after which the B,C,D minor forces all weight-3 coefficients zero. Reciprocal A with degree 3 then has polynomial denominator 1−A₂z², so all odd A moments vanish and all even A moments equal A₂^r. Subsequent odd weights through the C/D degree have homogeneous equations and nonzero B,C,D determinant, hence vanish; the same original equations are necessary even if some earlier augmented system is already inconsistent. Dividing even coefficients by A₂^r is now valid, giving gauge A₂r=1. This is conditional on the original reciprocal model and normalization; no above-cardinality truncation of A is used.

Let B_{2j}, C_{2j}, D_{2j} denote the original even unknowns. Set b_j=ε^j B_{2j}, c_j=ε^j C_{2j}, d_j=ε^{3j} D_{2j}, with b₀=c₀=d₀=1. The normalized row equation at weight 2r after multiplying by ε^r and eliminating the common m^d factor is

$$\sum_{i+j+l+h=r}\varepsilon^{i} b_j c_l d_h U_{s+2i}(c-2l,d-2h)=0,\qquad s=0,1,2.$$

Terms with l or h beyond the declared polynomial degree are absent. Assume all earlier normalized b,c,d regular at ε=0 and c_l(0)=0 for l>0. At ε=0, known RHS terms are scalar multiples of V(c) since terms with i>0 or l>0 vanish. Every Cramer numerator then vanishes at ε=0 because B and Dhat specialize to the same V(c) and the known RHS lies on its line. The simple determinant zero implies that b_r,c_r,d_r are regular. Independence of V(c), V(c−2r) gives c_r(0)=0 and S_r=Σ_{j+h=r}b_j(0)d_h(0)=0.

The case r=1 has the additional A term at first order, and the explicit original Cramer numerator gives d₁(0)=L=C(c+1,4), b₁(0)=−L, c₁(0)=0. For r≥2, project the first-order equation away from V(c),V(c−2r). Terms with i≥2 or i>0 and l>0 are at least second order. The i=1,l=0 term is proportional to S_{r−1}, hence zero. The i=0,0<l<r terms are proportional to S_{r−l}, hence zero. The l=r term is projected away. The contribution from coefficients' own first derivatives with l=0 lies on V(c), and the common dW(c) term is dS_rW(c)=0. The remaining projected term is

$$-2 W(c)\sum_{j+h=r}h\,b_j(0)d_h(0),$$

which vanishes because the projected W(c) determinant is nonzero. This leaves d_r(0)=L^r/r!, b_r(0)=(-L)^r/r! by substituting in the two equations and applying the alternating binomial identity; the coefficient r of d_r is nonzero in characteristic zero. All induction steps apply through r=k (c,d are 2k or 2k+1).

At terminal r=k+1, C,D endpoints are absent; B is the only remaining unknown. For s=0,1 subtract (c+dε) times row 0 from row 1, canceling B exactly. The i≥1 and l≥1 terms cancel to first order by the same lower-S identities; contributions from subleading lower b,d and the common dW(c) term cancel by the row operation. The remaining first-order contribution comes from h≥1,j≥1,j+h=k+1 and equals 2 L^{k+1}/k! on the left, or −2 L^{k+1}/k! in the normalized RHS minor. This is nonzero for k≥2 and proves the generic obstruction under the assumptions above. It is not a theorem about arbitrary specialization of m or finite fields: a nonzero rational function can vanish at admissible finite slopes, and denominators can also fail in small characteristic. The v₂=0 branch and actual-prime transfer remain separate.

## Recommended release

Archive the exact derivation and diagnostic replay as a scoped generic algebra supplement, not as proof that W102's original all-48 H3 theorem is finished. Keep PR #2 draft/HOLD and Issue #4 OPEN. Fix report-path portability, bind the original reciprocal matrices and normalization to all 48 inputs, keep all singular cases and recompute actual prime support.
