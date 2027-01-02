# Council — independent H3 genuine moment verification

**Vote: RELEASE two scoped balanced-local exclusions and reject an unrestricted expanded-row transfer; HOLD Issue #4, PR #2, and unrestricted Erdős #203.**

## Algebra

For a degree-balanced finite-field cover with square-free root polynomials and nonzero slope m, a genuine moment weight w comes from multiplying the vanishing Q by x^u y^v with nonnegative u,v and u+v=w. Weighted Lagrange extraction uses x-exponent a−1+i−u, giving row index s=a−1−u. Thus only s∈[a−1−w,a−1] is justified. In particular a=3,w=2 yields precisely s=0,1,2. A purported further row would require a negative exponent; that is not a consequence of the same coefficient functional. The first weight-three row has s=−1, so the only potentially nonzero term at that row is h3(A)U2(c,d), and the weight-zero condition U2=0 annihilates its coefficient. No h3(A)=0 inference follows from that row.

Independently confirmed the two genuine centered cover examples, all 18/30 pairs respectively; their real weight-two rows vanish, extra rows do not. Neither example has the c=d balanced shape, and m=1 is outside the original admissible H3 slope family. Therefore they refute unrestricted transfer but not every separately hypothesized special-family implication.

## Exact centered balanced (3,7,4,4) proof

For a,b<p both A and B can be uniquely translated to zero h1, while preserving coverage by translating C,D accordingly. The two genuine weight-one rows constrain the two remaining first moments with determinant (1−e)[(T−1)(T−e)−U2], T=c+d e. This is nonzero in the two cases: 21 mod 29 and 484 mod 607. Then C,D first moments are zero too.

Write X=h2(A), Y=h3(A). The size-three polynomial Xvar³−X Xvar−Y implies the reciprocal series coefficients h0=1,h1=0,h2=X,h3=Y,h4=X²,h5=2XY,h6=X³+Y². The independent program uses iterative multiplication for U_s, exact Cramer's rule for the pivot rows s=0,1,2 at weights 2–4, and symbolic weighted-polynomial arithmetic in X,Y (not numerical unit substitutions). At weights 5,6 only B_w is new; s=0 fixes it exactly. All weight 2–4 residuals vanish identically. Nonzero residuals at weights 5 and 6:

| (p,m) | w5, s=1 | w5, s=2 | w6, s=1 | w6, s=2 |
|---|---|---|---|---|
| (29,16) | 27XY | 11XY | 4X³+26Y² | 8X³+20Y² |
| (607,295) | 183XY | 59XY | 524X³+320Y² | 354X³+187Y² |

New independent strengthening: the two weight-six equations have determinants 17 mod 29 and 490 mod 607, both nonzero. Thus weight six already forces X³=Y²=0 and hence X=Y=0; a centered size-three root set would then consist solely of roots of Xvar³, impossible with three distinct elements. This is valid even without distinguishing pure and mixed branches. The selected pivot at weight five is necessary for every cover, so substituting it into weight six is legitimate irrespective of the remaining weight-five constraints.

Both slopes satisfy the specified arithmetic relation e=−2³·3⁷ mod p, and p is prime; p>b. The only conclusion is local nonexistence at these two prescribed (p,m) and shape. Other 32 finite arithmetic roots, larger shapes, singular families, and any global transfer are not closed by this proof.

## Replay

Run `python3 -B h3_transfer_check.py > h3_transfer_B.json` and `python3 -BO h3_transfer_check.py > h3_transfer_BO.json`; outputs byte-identical. No implementation imported from the specialist. The coefficient matrix from symbolic generation reproduces its forced scalar residuals, and independently yields the determinant proof above.
