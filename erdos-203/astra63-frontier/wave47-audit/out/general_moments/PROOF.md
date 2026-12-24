# General moment identity beyond four directions

For a rectangle A×B of nonempty distinct field subsets, let alpha=|A|, beta=|B| and let P(X,Y) be a product of all remaining line factors in any fixed number of directions, with degree D. Let Delta=D−(alpha+beta−2). For u,v >= 0, if P vanishes on A×B, the Lagrange weighted sum of x^u y^v P is zero. Expanding each remaining direction factor in its elementary symmetric coefficients gives the following exact necessary equation at total weight w=Delta+u+v:

For all nonnegative d_A,d_B,d_1,...,d_r summing to w, multiply h_{d_A}(A) h_{d_B}(B), the product of (-1)^{d_j} e_{d_j}(C_j), and the coefficient of X^{alpha−1−u+d_A} Y^{beta−1−v+d_B} in the product of L_j^{|C_j|−d_j}. Sum over the compositions. All out-of-range coefficients are zero. If w<0 there are no terms and the moment is automatically zero.

This follows by degree matching and the Lagrange formula used in ../d_m3/REPORT.md. At fixed lower weights, the expression is linear in degree-w elementary coefficients, because only one factor can carry all weight w. When Delta=0 the original critical-budget recursion starts at w=0. If Delta<0, choose u+v=-Delta to obtain the first non-vacuous leading equations; if Delta>0, lower coefficients below Delta must be treated as unknown, not presumed zero.

Independent direct checks in check.py use exact F29 weighted point sums and polynomial multiplication for 240 random configurations of total 3–6 directions and different degrees. They agree exactly. This is an algebraic identity and candidate framework, not a new arithmetic cover exclusion or proof of full classification for arbitrary direction counts.
