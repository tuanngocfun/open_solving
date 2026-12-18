# A three-line obstruction below the cube cardinality bound

**Corollary.** Suppose a finite pure cover, or a finite noncube hybrid
cover in the specified polynomial-coset model, contains fewer than
3,290 distinct fixed primes. Consider its nonempty prime-hit classes
with $3\mid e_p$ and $3\nmid i_p$, projected to affine lines in
$\mathbb F_3^2$. Then some two or three of these lines have empty
intersection. The lower cardinality cutoff is separate from the
[1,654-prime bound](README.md). In particular this result does not
exclude all covers with between 1,654 and 3,289 primes.

**Proof.** Assume instead that all projected lines share a point $z$
(the empty collection imposes no condition). For a noncube hybrid let
$D$ be the least common multiple of the algebraic moduli used in the
cover, including 4 if the fourth-power cell is used; take $D=1$ for
a pure cover or if there are no algebraic moduli. No used modulus is
3 and $3\nmid D$. In the hybrid case the original multiplier is a
$D$-th power: every used modulus divides every prime valuation of the
multiplier. Choose a translation vector $v$ with $v=z\bmod3$ and
$v=(0,0)\bmod D$. Replace each class $C_p$ by $C_p-v$.
This shifts a target $h_p$ to $h'_p=h_p2^{-v_1}3^{-v_2}\bmod p$.
All algebraic cells after translation remain in their original allowed
loci since $v$ is zero modulo the corresponding modulus.

Each residue $-1/h'_p$ for a nonempty row is a cube. If $3\nmid p-1$,
every nonzero residue is a cube. If $3\mid i_p$, all of $H_p$ is
contained in the cube subgroup. In the remaining case $3\mid e_p$,
the translation makes the row's character target zero mod 3, so
$h'_p$ is a cube in $H_p$. Negation and inversion preserve the cube
subgroup. In the hybrid case $-1/h'_p$ is also a $D$-th power,
as it is the old multiplier residue times $2^{v_1}3^{v_2}$, and
$D$ divides both coordinates of $v$. The intersection of the cube
and $D$-th power subgroups of a cyclic group is its $3D$-th power
subgroup, since $3\nmid D$. In the pure case this assertion just
reduces to the cube condition.

Choose a $3D$-th root of each such residue modulo its prime. The
Chinese remainder theorem chooses a common positive integer root
congruent to 1 modulo 6. Its $3D$-th power realizes the translated
nonempty prime-hit classes, is a cube, and still permits all the
translated algebraic cells. Empty rows may be dropped. Thus the
translated system is a cube hybrid with at most the original number
of fixed primes, contradicting the exact 3,290-prime certificate.

Finally, if an inconsistent family has two distinct parallel lines,
they are already disjoint. Otherwise choose two independent lines:
they meet in one point, which must be excluded by a third line.
This proves the corollary.
