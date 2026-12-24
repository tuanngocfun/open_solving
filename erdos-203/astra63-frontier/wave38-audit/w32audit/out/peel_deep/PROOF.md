# Synthetic projection-contraction after geometric peeling

## Scope

Finite prime pool p≤1,000,000, index≤2, pure finite periodic covering model. This is a relaxation of possible covers, not an unconditional prime-count improvement. No saving is applied to the BBMST ledger.

Each original set is an atomic linear congruence $a_pk+b_p\ell=c_p\pmod{e_p}$, with primitive row mod e_p. A projected atom uses a divisor $d\mid e_p$ and reduces the same congruence modulo d. A synthetic set is an intersection of such atoms. Offsets remain arbitrary; a synthetic set need not correspond to a prime or a single congruence.

Let M be the largest q-adic exponent among all atom divisors retained, and fix every coordinate other than the last q-adic digit. All sets with no atom at depth M are constant on this fibre $\mathbb F_q^2$. Each depth-M atom restricts the fibre to an affine line or the empty set; primitive normal comes from $(2^{e_p/q},3^{e_p/q})$ in the cyclic subgroup of order q, independent of the reduction divisor. Multiple atoms of a synthetic set give an intersection of lines. Different normals imply at most a single point. A point can be enlarged to a line of any prescribed direction to apply a no-cover certificate.

## Mandatory-row contraction

Write the cover as lower-depth sets and the maximal-depth family G. If for every proper subfamily $`G\setminus\{j\}`$ a no-cover certificate holds for arbitrary offsets, then every maximal-depth set must be nonempty in any fibre not fully covered by a lower-depth set. This follows because otherwise only a proper subfamily is present. For each atom in each maximal-depth set, project off the last q-adic digit, reducing its modulus by q exactly when its q-depth equals M. The intersection of all these projected atoms contains every fibre where all sets are nonempty: actual projection of an intersection is contained in the intersection of projections. It is constant on that fibre. Replacing the whole maximal-depth family by that synthetic intersection therefore preserves the implication “if old family covers, new family covers.” No independence or offset compatibility is assumed; deliberately replacing possible fibre coverage by a superset is safe.

A finite exact test checks each distinct normal deletion (or point deletion), using area, direction, Jamison or homogeneous-polynomial obstruction. If a subfamily has no full fibre then every subset also fails. Repeated projection or no-cover deletion is sound with arbitrary synthetic intersections. We used only full mandatory contraction, not the weaker alternative of intersecting just a subset of mandatory rows. For a full pencil in D=q+1, N<3(q+1)/2 and q prime, the Bruen–Blokhuis theorem gives an OR-of-AND alternative: every cover must contain a full parallel class or a full concurrent pencil. Replace maximal family by the union of projected intersections over q parallel rows or choices of one row each of the q+1 directions (without enforcing concurrency). This is a safe relaxation but the alternatives must remain a union, never merge into intersection. No eligible such layer appears in the current 12,140-row core.

## Finite pilot

Start from the independently generated polynomial-peeling core of 12,140 genuine rows. The max q=2 depth15 group has exactly 2 rows, p=163841 (e=163840) and p=557057 (e=557056), both with direction Y mod2, so deleting either gives only one line. Contract to one synthetic set with atom moduli 81920 and 278528. At next q=2 depth14, there are 2 sets again: the synthetic set and p=114689 (e=114688), so contract them. Final output: 12,137 genuine rows plus one synthetic set (12,138 sets total), no further peeling. This is not an original-prime cardinality bound; it is an exact finite relaxation.

Final synthetic set has constraints:
- p=114689, d=57344, a=68922 mod d, b=1;
- p=163841, d=40960, a=94362 mod d, b=1;
- p=557057, d=139264, a=106800 mod d, b=1.
Each a is exact log base 3 of 2 in the order p−1 subgroup. Base 3 primitive-root and log checks replay in verify_density.py.

Its index is obtained from the image of Z² in $G=\bigoplus\mathbb Z/d$. The quotient G/im has size gcd of maximal minors of integer matrix [a b diag(d)], as follows from Smith normal form. $|G|=327104709263360$, gcd minors=16384, so image index=19964887040. The simultaneous coset is empty or has exact density 1/19964887040, independently of offsets. The crude lcm bound would only give 1/4874240. This offers a possible strong local symbolic charging reduction but has not been inserted into a global model.

Replay from release root:
python3 -B -O out/peel_deep/intersection_peel.py > pilot.json
python3 -B -O out/peel_deep/verify_density.py

The synthetic result is intentionally not fed to existing prime-only charge kernels: joint atom weights and source provenance must be handled before any global deduction.
