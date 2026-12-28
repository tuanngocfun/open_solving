# Independent Wave74 geometry review

## Full-plane top-two peeling theorem: PASS

For a finite family (even allowing repeated lines) on the affine plane over
the prime field with r elements, let n be the number of line slots and let
t1≥t2 be the largest two direction multiplicities.

If n<r, covering all r² points is impossible by the total number of incidences.
If t1<r and n<r+t1, take a parallel class of t1 lines. It uses u≤t1 distinct
columns; an uncovered column exists. Every remaining line intersects that
column once, so at least r other lines are necessary.

Now assume t1<r, n=r+t1, t2≥2. Choose the t1-class vertically and the
t2-class horizontally by an invertible affine transformation. Let X be
the set of covered vertical columns, of size u≤t1<r. The r nonvertical slots
must cover each uncovered column exactly once (the r points and r slots
saturate the counting bound). Consequently all their lines are distinct,
and every intersection of two nonparallel such lines lies in a column in X.
Select two distinct lines from the horizontal class, say y=b1 and y=b2.
For every oblique line, its two intersections with these fixed horizontal
lines have distinct x-coordinates x1,x2∈X; because the ordered pair determines
the oblique line uniquely, at most u(u−1)≤t1(t1−1) oblique lines are possible.
But n−t1−t2=r−t2 such lines are required. Thus
t1(t1−1)+t2<r implies noncoverage, exactly W74's new full-plane exclusion.

This argument repairs the informal proof sketch, which attributed the
oblique-line count to not exceeding a direction multiplicity. It also handles
identical or incompatible candidate congruences: one can extend any covering
subfamily with arbitrary intercepts for the remaining direction slots, and
the same necessary full-plane counting would give a contradiction.

The independent checker exhaustively inspects all 2^6−1=63 and 2^12−1=4095
nonempty distinct subsets for r=2,3 respectively; no false exclusions.
For r=5,7,11 the selected two vertical/horizontal classes leave at most
two possible oblique lines under saturation, fewer than r−2.

## Restricted escape-set strengthening: REFUTED

In the submitted synthesis the claimed sharp restricted bound
n < (q−1)+t is false without direction restrictions. The q−1 nonzero-slope
origin pencil lines y=m x, m∈F_q*, alone cover
O_q=(F_q*)², have t=1, and have n=q−1 < (q−1)+1=q. The submitted toy
verifier unnecessarily adds a vertical line and misses this counterexample.

A sharp corrected universal statement for 1≤t<q−1 is that n<q−2+t
cannot cover O_q. To see this, choose a largest parallel class and a line
of that direction not used. For a non-axis direction each such line
has at least q−2 points in O_q; all other directions meet it at most once,
so n−t≥q−2. For an axis-aligned largest class, choose an unused
nonzero coordinate line (possible since t<q−1), which has q−1 escape
points, giving the stronger n−t≥q−1 for that particular class.
The universal version is attained by taking the q−1 slope-pencil lines
and adding t−1 distinct translates of one of its slopes. Maximum class
multiplicity is t and n=q−2+t. Independently n<q−1 is excluded by point counting.

## q-adic top-digit caveat

For the escape defined by the mod-q nonzero coordinates, a top-r-digit fiber
preserves escape membership whenever q divides L/r. This holds when r≠q
and q divides L, and also when r=q and the maximal q-adic valuation of L is
at least two. Only when the varied top digit changes the relevant projection
(e.g. v_q(L)=1 for an escape modulo q) does the full-plane argument not
automatically apply. If the obligation is defined modulo q² rather than q,
the same principle requires divisibility by q². Any global or mixed-depth
lifting must state that projection exactly.

The numerical C++ finite-pool census uses the valid full-plane rule; this
review does not imply that it inherits a restricted escape-set proof when
the relevant projection is not preserved. Do not apply the false restricted
bound in a future theorem or strengthen a global closure claim from it.

## Reproduction

    python3 -B -O verify_geometry_independent.py

See geometry_independent.log. All tests are arithmetic toy checks independent
of the archive's checker; the universal claims are justified by the arguments
above, not by finite coverage alone.

Verdict: full-plane theorem scoped PASS; escape-set strengthening requires
correction; global proof HOLD.
