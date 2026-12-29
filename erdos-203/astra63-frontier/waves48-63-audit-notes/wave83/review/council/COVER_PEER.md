# W83 T02 independent council peer — scoped PASS

I independently rebuilt the full incidence map of 88 ordered input pairs, checked every rectangle and computed a different unimodular minor from the sixty mandatory C-only equations. The accompanying `cover_peer.py` does not import the submitted track or the specialist implementation. Executed with `python3 -B -O cover_peer.py --out cover_peer.json`: PASS, 90 explicit constructions.

## Corrected modular classification and omission tests

At q=17, precisely two integer D-only pairs wrap into BOTH, so the modular counts are C-only 60, D-only 14, BOTH 14, 74 mandatory equations and 16 forcing rectangles. For q>=19 no wrap is possible: the maximum absolute difference between an integer sum and a C label is 17, and between an integer difference and a D label is 12. Thus 60,16,12,76,22 holds for every prime q>=19, not just the four checked primes.

Each forcing rectangle has opposite corners uniquely labeled C and the other opposite corners uniquely labeled D. If both labels are singletons then the two pairs of equality equations imply (m+1)(B_b-B_b')=0 modulo q^r. The B difference is a unit because the two projected labels differ. This contradicts m != -1 modulo q^r at every depth, including when the first slope digit happens to be zero.

I exhaustively enumerated all sets of up to four of the 17 family-labeled output labels. For q=17 and q>=19, no set of size at most three hits every rectangle, and the sole four-label hitting set contains all four D labels. This independently proves each of 17+136+680=833 one/two/three output-label removals leaves an intact contradiction rectangle; it is not merely a count copied from a test. The submitted label-omission description should not be read as removing individual equations.

## All-depth exact bound

The C-only pairs are the same at q=17 and every q>=19, and their integer sums have no carry. Writing singleton lifts of A,B,C as a+q*x_a, b+q*y_b, c+q*z_c, the 60 homogeneous equations hold modulo q^(r-1). I independently selected anchors A_-4, A_-3, B_-5, verified the affine parameter submatrix determinant is a unit, and used an independent SymPy rational row basis plus Bareiss exact determinant of a 29x29 complementary submatrix to certify determinant ±1. In particular the affine family with common unit u=1+q*lambda and independent translations is the **entire** kernel over Z/q^(r-1), not merely over a field.

Consequently both wrapped q=17 alternatives are impossible at depth r>=2: the difference from their projected C singleton is ±17*u, nonzero modulo 17^r. All sixteen integer-missing C pairs therefore require D. Within each of the four D residues their b-values are pairwise different modulo q and the tilted values differ by u(m+1)(b-b'), nonzero whenever m != -1 modulo q^r. Their respective multiplicities 3,5,5,3 were checked directly. Hence at least 16 D slots plus 13 C slots are needed; the integer representatives with the sixteen actual tilted D values attain 29 labeled output slots. Independent verification covers all 90 prime-power examples.

## New corollary: expanded C/D slots, fixed projections, singleton A/B

With 17 required output labels, a cover using at most 21 family-labeled output slots can expand at most four labels. Every forcing rectangle must have an expanded label, by the singleton contradiction above. The unique hitting set of size four forces all expanded labels to be D labels; C remains singleton. The 29-slot theorem then contradicts the 21-slot budget. Thus at least **22 slots** are necessary under fixed A/B singleton lifts and fixed projected A/B/C/D support, no added projected residue, and genuine nontrivial slope tilt. Attainability at 22 is not claimed. Count family-labeled slots, not the cardinality of a merged C union D set.

Neither result covers simultaneous non-singleton A/B lifts, arbitrary new projected lines, primes whose order omits q, or global actual-prime labeling/CRT. Issue #4 remains OPEN and PR #2 HOLD.
