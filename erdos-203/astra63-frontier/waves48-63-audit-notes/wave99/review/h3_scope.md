# Wave 99 Issue #4 scope and next mathematical obligations

**Verdict: local QR theorem RELEASE; original H3 and all-k finite specialization HOLD.** Prior W98 verified the same local theorem analytically (Fourier/Gauss sum and characteristic-q Frobenius). W99 exact Bareiss checks on 15 odd primes confirm the stated formula; they do not newly solve the original H3 implication.

## 1. Keep three distinct matrix statements separate

- QR translation matrix: for odd prime q, $M_{ij}=1_{i-j\in R_q}$. Write $M=\sum_{r\in R_q} T^r$, where $T^q=I$. In characteristic q the commuting summands give $M^q=((q-1)/2)I$, hence full rank. In rational characteristic the Gauss-sum determinant supplies the result. Neither is the original four-factor coefficient matrix.
- Local projective/reciprocal H3: the original coefficient extraction needs corrected projective roots, exact mixed terms with distinct factor indices, and reciprocal Lagrange rather than truncated polynomial moments. Full rank of the QR matrix proves nothing about the rank of an unrelated augmented original matrix unless an explicit invertible row/column equivalence is established.
- Original all-k family: the generic rational-function obstruction was derived and independently supplemented in W64, under its centered-even setup. Do not call it a proof for every specialization of m or every field.

For the normalized three-column matrix in W65, subtract B from C and Dhat. Writing $e=m^{-1}$ and $P_s(c,d)=[z^s](1+z)^c(1+ez)^d$, the columns are $P_{0,1,2}(c,d), P_{0,1,2}(c-2r,d), P_{0,1,2}(c,d-2r)$. Their determinant is *exactly*
$$
2r^2(2r+1)e(1-e),
$$
as already recorded in W64_MATRIX_AUDIT.md. Thus for odd q the 3×3 normalized matrix is invertible at finite nonzero m other than 1 precisely when q divides neither r nor 2r+1. In particular r=1 is singular in characteristic 3, unlike the rational-function base case. This supplies a concise exact rank gate for the normalized family, **not** the H3 row enumeration. Valuation and terminal obstruction also require the W64 convolution regularity/cancellation induction. Even when the intermediate determinant is nonzero at a given m, a nonzero rational terminal minor can specialize to zero; therefore its numerator roots and denominator loci must be accounted for independently.

## 2. A precise transfer checkpoint

Consider distinct eligible primes $p_i$, with exact $e_i=|\langle 2,3\rangle|$ in the multiplicative group modulo $p_i$, and choose a generator $g_i$ of this subgroup. Put $2=g_i^{u_i},3=g_i^{v_i}$. For a specified target $g_i^{t_i}$ to hold at *one common pair* of integer exponents $(a,b)$, the necessary and sufficient condition is

$$
u_i a+v_i b\equiv t_i\pmod{e_i}\quad\text{for all }i.
$$

There is a compact exact lattice criterion that avoids conflating common-exponent compatibility with componentwise CRT. Let $A=[u\ v\ \mathrm{diag}(e_1,\ldots,e_n)]$ and $A'=[A\ t]$. All matrices have full row rank. The gcd $D(A)$ of all maximal minors is the index of the column lattice in $\mathbb Z^n$ (Smith normal form). Since adjoining $t$ enlarges the lattice, the congruences are solvable iff $D(A)=D(A')$: equal indices force the lattices to coincide. This certifies compatibility for a *selected set* of realizable residues/eligible primes, not the existence or nonexistence of a complete global covering. A different problem with freely chosen multiplier $m$ may combine separately realizable per-prime residues by ordinary CRT; it must not be rejected by demanding a single scalar exponent. For a chosen prime one cannot assign several mutually incompatible cosets simultaneously. The previous W97 p=7,11 example demonstrates this distinction.

For practical certificates, use the integer column-lattice/Hermite normal form or Smith normal form, not combinatorial enumeration of all maximal minors; supply the target-vector inclusion witness (or nonmembership certificate). Ensure the exact subgroup orders and target membership are derived from complete eligible prime pools.

## 3. Prioritized remaining obligations

1. Freeze the *original* W63 polynomial and branch conventions. Prove candidate supports separately for zero/nonzero v3, including cofactor content, rank, zero leading coefficient and denominator loci; take their union (LCM of divisors), not intersection. The cofactor 143 split into supports 11 and 13 is a simple diagnostic.
2. Reproduce projective homogeneous roots and both mixed RHS5 extraction paths with a single direct four-factor generating-product oracle. For (Y(bX+cY)) and (b\ne0), roots are [1:0] and [-c/b:1]; at q=13,b=1,c=2, the latter is [11:1]. The q101 countermodel with v2=v3 supported on the same factor has mixed RHS5 zero; no repeated factor index is allowed. Do not extrapolate a few controls into completeness.
3. Rebuild **all 48** beta11 rows with authenticated raw inputs, exact relevant factorization and primality certificates (including nonmaximal primes), rank conditions and reciprocal recurrence. Each LIVE/exception/unfactored branch needs its own disposition. CERT_COMPLETE merely meant factorization complete in the W64 ledger; not all LIVE cases eliminated. The 5 W67 surviving local covers are not global counterexamples.
4. For all-k, bind the exact normalized matrix to the source family, retain characteristic-zero regularity and cancellation proof, then treat separately q=2, q dividing r or 2r+1, special slopes, and any terminal numerator roots. The exact determinant above gives a better gate than an O(e²) expansion. A generic nonzero leading coefficient is not a uniform finite-field obstruction.
5. Connect the local configurations to the actual-prime arithmetic by proved eligibility/completeness and exact full-modulus realizability (as in the lattice criterion). Cover-all-points and cross-prime compatibility have different quantifiers; a local QR cover or local rank alone settles neither.

Only the local QR statement is discharged in W99. Issue #4 remains OPEN; no further period is excluded and 160/557 remains unchanged.
