# Council B: q=29 moment obstruction

## Interpolation derivation
Write the survivor rectangle as A × B with sizes α=29−a and β=29−b, and diagonal hit sets C,D of sizes c,d. The line count 56 implies c+d=α+β−2. The polynomial

$$
P(X,Y)=\prod_{t\in C}(X+Y-t)\prod_{s\in D}(X+mY-s)
$$

vanishes on the rectangle iff the four families cover the plane.

For a nonempty finite set A, let $`T_A(f)=\sum_{x\in A}\frac{f(x)}{\prod_{y\in A\setminus\{x\}}(x-y)}`$. Lagrange interpolation, or partial fraction expansion of ∏(1−x t)^−1, gives T_A(X^j)=0 for j<α−1 and h_{j−(α−1)}(A) otherwise. The same is true for B. Consequently (T_A⊗T_B)(X^u Y^{w−u}P)=0 for every 0≤u≤w. Expanding P in elementary symmetric coefficients, only indices da+db+dc+dd=w survive. The coefficient contribution is

$$
(-1)^{d_c+d_d}[Z^{\alpha-1-u+d_a}](Z+1)^{c-d_c}(Z+m)^{d-d_d}h_{d_a}(A)h_{d_b}(B)e_{d_c}(C)e_{d_d}(D).
$$

This is the candidate term formula; invalid degrees map to zero. Finite field interpolation is valid because roots are distinct and all denominators invertible. No need to claim the finite moment list is sufficient for coverage; it is necessary, which suffices for elimination. The five surviving root tuples are checked directly.

## Symmetry and recursion
Translate each coordinate to make e1(A)=e1(B)=0 since α,β are nonzero mod 29. C,D offsets transform by the corresponding linear forms, so this does not force their centers arbitrarily. The candidate checks a unique e1(C)=e1(D)=0 solution to the two first moment equations, otherwise returns HOLD. Nonzero global scalar t multiplies each e_w by t^w, preserving all necessary equations (homogeneous weight w), finite-field root distinctness, and coverage. Lexicographic e2 representative then e3 representative under the e2 stabilizer does not discard all representatives. No symmetry is claimed for independently scaling coordinates.

At weight w, all lower-degree terms are already fixed. The only terms with one degree w are linear in the four unknown e_w, with coefficient (-1)^(w+1) in the complete-homogeneous h recursion. Variables for degrees greater than the set size are exactly zero. On failed recursive return every assigned degree is reset; successful returns stop the search. The replay wrapper also checked that higher-degree entries in both h calls were zero before evaluating RHS (stale-state guard). Small-root prefix membership enumerates increasing centered sets: each set is emitted precisely by taking all but its largest entry and checking that the derived last root is larger. Taking subsets of possible coefficient prefixes can relax but cannot falsely eliminate. At full degree the root scan enforces distinctness exactly.

## Boundary of claim
52 local canonical orbit eliminations only, conditional on the canonical orbit partition inherited from W45/46. The 5 LIVE are genuine explicit finite affine plane covers, not merely moment-satisfying tuples (live_roots.json). These are not covers of Z² by prime-induced congruences and not a resolution of Erdős #203. The candidate is finite exact exhaustive enumeration with time cap returning HOLD/TIMEOUT; no timeout may be relabeled ELIM. This council does not certify every earlier W44/45 elimination.

Executable checks:
- `python3 -B -O check.py` succeeded; 56 positive interpolation controls PASS, 57 classifications matched (52 ELIM/5 LIVE), 5 independently reconstructed covers PASS.
- An optional earlier full-solver positive-control run (positive_solver_partial.log) returned LIVE for 53 controls, then was stopped to avoid redundant runtime. The complete direct interpolation controls in replay_fast.log are the intended independent positive-control check, and the 57 actual classifications were all rerun.
