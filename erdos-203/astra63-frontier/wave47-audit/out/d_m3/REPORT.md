# q=29 local four-direction problem: exact moment continuation

**Scope**: 57 open canonical orbits from W46 S10 only. This does not settle Erdős #203 or independently certify earlier wave eliminations. The 57 are resolved here by 52 exact necessary-condition contradictions and five direct covers; the code needs independent council review.

## Derivation

Let A,B be complement sets of the first two line families (sizes alpha=q-a, beta=q-b), and C,D the offsets of the other two (sizes c,d). For a 56-line cover, c+d=alpha+beta-2, and P(x,y)=prod_C(x+y-t) prod_D(x+my-t) vanishes at every A×B point. Translate x,y to center A,B (sizes nonzero mod q). Then use the two first-order equations to force C,D centered for each of the 57; the script explicitly checks the unique zero solution rather than presupposing it.

For every nonnegative u,v, apply the necessary identity

    sum_(x in A,y in B) x^u y^v P(x,y)/(f'_A(x) f'_B(y)) = 0.

By Lagrange interpolation, $\sum_{x\in A} x^{\alpha-1+k}/f_A^{\prime}(x)$ equals the complete homogeneous symmetric polynomial h_k(A) for k>=0 and zero for -alpha+1<=k<0. This follows directly by the partial-fraction expansion of 1/f_A(z) at infinity. Write e_i for elementary symmetric coefficients, e_0=h_0=1, $h_k=\sum_{j=1}^k(-1)^{j+1}e_j h_{k-j}$, and all e_j beyond set size equal zero.

For w=u+v each equation is exactly the sum over nonnegative da+db+dc+dd=w of

    h_da(A) h_db(B) (-1)^(dc+dd) e_dc(C) e_dd(D)
      * [X^(alpha-1-u+da) Y^(beta-1-v+db)]
         (X+Y)^(c-dc)(X+mY)^(d-dd).

Note the sign h2=-e2, h3=e3, h4=e2^2-e4 (after centering), so w5 includes h5=e5-2e2e3; w7 includes h7=e7-2e2e5-2e3e4+3e2^2e3. This unified moment convolution includes all $M_2M_3$ and $M_3M_4$ interactions and avoids manually coding special-case mixed terms.

At fixed lower e coefficients, weight w is affine-linear in the e_w variables of the four sets, since one degree-w factor uses the entire weight. Solve each linear system over F29 exactly and enumerate every free parameter. Zero e2 is retained; the e2 vector is taken modulo actual simultaneous scaling t^2 for t in F29*, and e3 is taken modulo its t^3 action for the stabilizer of the chosen e2. This is legitimate because applying the same scaling to all four offset sets preserves vanishing on A×B and multiplies each e_w by t^w. At later weights there is no quotient.

Root sanity pruning is exact: for sizes 2–5 precompute all centered subsets by enumerating the smallest n−1 elements and calculating the largest as the unique negative sum, retaining prefix coefficient tuples. At full set size, test all 29 field elements against the monic polynomial and demand exactly n roots. No constraint is imposed on larger partial polynomials. Each branch is retained unless necessary affine equations or distinct-root feasibility fail. There is a defensive node cap; no case hit it.

Running to w=max(alpha,beta,c,d) suffices to reconstruct complete polynomials in a surviving branch. It is not claimed that vanishing at every grid point follows from these finite moments; instead directly test every surviving concrete candidate on all 841 points. All five passed.

## Results

- Through weight 7 alone (with small-root prefix feasibility): 30 eliminated, 27 not resolved (moment7.py).
- Through full polynomial coefficient depth (with exact split tests): 52 eliminated, 5 explicit covers, no timeout.
- Five new canonical cover profiles: (25,25,4,2,4), (25,22,7,2,28), (25,13,10,8,2), (21,18,13,4,28), (19,17,14,6,2).
- Direct coverage verifier: verify_new_witnesses.py; new_witnesses.json includes actual four line-offset families, not just moments. Every witness has 56 distinct lines and covers all 841 points.

Run from the audit directory layout: python3 -B -O out/d_m3/moment_full.py; python3 -B -O out/d_m3/verify_new_witnesses.py. No third-party dependencies. The input is the W46 S10 JSON at the documented relative path. No exact global theorem or ledger improvement is implied.
