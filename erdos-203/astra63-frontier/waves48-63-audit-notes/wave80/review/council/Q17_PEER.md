# Second council: q17 mandatory-C obstruction and exact unrestricted replacement criterion

**Scoped PASS; no global closure.** At the pinned checkout 44bd926ac607c66503de672eedaa36e86324b3a2, independently reran `python -B -O check_independent.py` from the q17 review. Exit 0; 224/224 certificate checks, 99/99 pairs in the 23-slot witness, pure candidate sizes 24 each. This is an actual replay of the independent checker.

For singleton lifts $x'=x+17u_x$, $y'=y+17v_y$, $z'=z+17w_z$, the C equation when $z=(x+y)\bmod17$ is $u_x+v_y-w_z=-\lfloor(x+y)/17\rfloor\pmod{17}$. If the D residue is absent in the fixed D projection, C is mandatory. The checker accumulates each supplied coefficient times these rows; all coefficient sums vanish mod 17 while the RHS is nonzero. That is a sound contradiction, independent of slope digit. Summing mod 17 is sufficient even without unique coefficient representatives. If multiple lifts per projected C label are allowed, delete all constraints attached to those labels. Any true cover respecting singleton A/B and fixed C/D projections induces a consistent remaining system, so the minimum deletion count is a necessary lower bound on extra C slots. Consistency is not sufficiency; discarded equations and ambiguous C-or-D cases remain. The lower bound cannot be applied to unrestricted replacement with different output projections.

## Exact optimization target for the next wave

For each fixed pair of input residue sets A,B and slope m mod q=17, enumerate the 17 possible slope digits $m'=m+17s\pmod{289}$. Use Boolean inputs $U_{x,i}$, $V_{y,j}$ for $i,j\in\{0,\ldots,16\}$, and output indicators $C_z,D_z$ for all z mod 289. The finite integer program is:

- `sum_i U[x,i] = 1` for every x in A; `sum_j V[y,j] = 1` for y in B.
- For each x,y,i,j set X=x+17i, Y=y+17j. Enforce `U[x,i]+V[y,j]-C[(X+Y)%289]-D[(X+m'*Y)%289] <= 1`.
- Minimize `sum_z(C[z]+D[z])`. No output residue constraints.
- Without loss fix the digit of one designated x and y to zero, by independent translations by multiples of 17; shift C by the sum of translations and D by the first plus m' times the second. This preserves cardinalities, mod-17 projections of A,B and covering relations. It does not require any C,D projection assumptions.

Feasibility corresponds exactly to a cover in the fixed-singleton-input, unrestricted-output model: each selected input pair forces one of its two output labels, and any cover gives such indicators. Minimize over all s. For a claimed upper bound K (e.g. 23), prove optimality by an exact UNSAT certificate for the cardinality bound K−1 for every slope digit, and supply a verified K witness. When fixing all A/B lift choices, the remaining graph is bipartite and minimum cardinality follows from Kőnig's theorem; this is useful for upper bounds and branch-and-bound, but optimizing the lift choices is essential. The reported circular-cut search does not enumerate these digit choices in full. Exact proof-producing SAT translation (one-hot inputs, implications, cardinality constraint, independently replayable UNSAT proof) is a clearer verification route than relying on a floating MILP solver status alone.

This criterion does not cover multi-slot A/B, arbitrary replacement of input residues, higher q-adic depth or simultaneous prime constraints. Issue #4 remains OPEN; PR #2 HOLD.
