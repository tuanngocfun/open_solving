# Independent council: synthetic projection contraction

Verdict **PASS, finite pure-cover relaxation only**. No new prime-count theorem or global charge deduction.

## Proof and scope

At a maximal q-adic depth, a lower-depth set is constant on each fixed fibre of the other CRT coordinates and first q-adic digits. An atomic maximal-depth congruence is empty or a line because the normal is primitive. A synthetic intersection is empty, a line or a point. Enlarging each potential point to an arbitrary parallel line is safe for a *no-cover* test: a hypothetical cover by smaller sets would also cover by those larger lines. Multisets present no problem. If the full maximal family is certified unable to cover, delete it, since each fibre not already covered by lower sets would contradict that certificate. Deleting several certified families simultaneously is safe by sequential deletion at the original fibre depths: each still-present family is a subset of its certified family, and no new sets appear in the deletion pass.

If every one-row deletion fails to cover the fibre for every choice of offsets, all sets are necessarily active in any fibre not already covered by lower-depth sets. Any set's projected atoms are necessary for activity. Intersecting the projected atoms over all sets contains those fibres. It may enlarge the true projection of their intersections, but enlargement is in the correct direction for a cover relaxation. A contracted result may contain multiple atoms of different depths, and subsequent applications use their true maximal depths. No assumption of independent offsets is needed.

For low-cardinality D=q+1 alternatives, absence of a full parallel class and a complete concurrent pencil is necessary for the nontrivial blocking-set bound. If a pencil or full parallel class is possible, the relaxation must be a union of projected intersections for the candidate subsets. An example with a full pencil and an additional set inactive on the test fibre disproves replacing this union by intersection of projections across all candidates.

## Independent exact density without SNF

For homogeneous equations a_i k+l ≡ 0 (mod d_i), generalized CRT for l says exactly that gcd(d_i,d_j) divides (a_i-a_j)k for every pair. For the three supplied atoms, the k divisibility requirements are 256, 4096 and 4096, hence k period K=4096. For each admissible k, l occupies one residue class modulo L=lcm(d_i)=4,874,240. The image index is K*L=19,964,887,040 and the homogeneous kernel has reciprocal density. Inhomogeneous offsets either make the system inconsistent or define a translate of this kernel, preserving the density. This is an independent derivation of the previous determinant-minor result, not a reliance on it.

## Tests

`python3 -B -O independent_crt_and_relaxation.py` verifies the integer CRT calculation and 57,000 fibres on random multicomponent sets over modulus q² for q=2,3,5, with 38 intentionally coherent full-cover constructions plus 11 spontaneously covered fibres. It checks that no full fibre is lost by projection contraction. Explicit OR-vs-AND regressions for each q confirm that intersecting all candidate projections can be wrong. These tests do not independently regenerate the underlying 12,140-prime pool.

The count 12,137 genuine + 1 synthetic is a representation of a relaxed cover family. The synthetic set is not a prime; neither this count nor tiny new density can be used as a new cardinality bound or direct BBMST subtraction without a compatible charge proof.
