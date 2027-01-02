# Independent T02 audit — PASS with corrected scope

The submitted track ran under `python3 -B -O`, reproducing 18/18 checks. This confirms the executable result, **not every interpretation in the synthesis**. Our independent residue-based audit uses neither the submitted elimination nor its integer pair classification.

## Correction at q = 17

A pair can be exclusive over the integers but not exclusive after modular reduction. Two integer D-only pairs, `(-4,-5)` and `(4,5)`, have sums `-9` and `9`, which reduce to the C labels `8` and `-8` modulo 17. Thus the genuine modular classification is:

| q | C only | D only | both | mandatory equations | forcing rectangles | rank | consistent at nonzero tilt |
|---|---:|---:|---:|---:|---:|---:|---|
| 17 | 60 | 14 | 14 | 74 | 16 | 33 | no |
| 19,23,29 | 60 | 16 | 12 | 76 | 22 | 33 | no |

The source's integer 76-equation matrix at q = 17 treats the two extra equations as mandatory prematurely. The stated conclusion survives after correction: the 74-row matrix is inconsistent itself. Independently checking every 1-,2-,3-label omission gives 0 consistent out of 17+136+680=833. Sixteen truly forced rectangles have the same unique minimum hitting set: all four D labels. For q>=19 there is no modular wrap in any sum or difference, so the 22 rectangles apply. All of their nonzero differences are units for q>=17. The unique four-label hitting set is therefore an all-proper-prime obstruction to nontrivial slope under fixed singleton A,B and at most three expanded output labels (no newly projected residues).

## Sharp all-depth bound with singleton A,B,C

Let q>=17 be prime, r>=2, and m≡-1 (mod q) but m≠-1 (mod q^r). Represent each singleton lift as A_a=a+q x_a, B_b=b+q y_b, C_c=c+q z_c in Z/q^r. The 60 sum-only integer pairs remain sum-only modulo q. Their equations are x_a+y_b-z_c=0 in Z/q^(r-1).

Our independent integer elimination produces 29 unit pivots on the 32 variables, with no residual rows. Free labels B_5,C_3,C_4 give an affine-coordinate determinant -1. Since all pivots are ±1, this proves the common kernel in every ring Z/q^(r-1), not just over prime fields. It is exactly

* A_a = u a + q α,
* B_b = u b + q β,
* C_c = u c + q(α+β),

where u=1+q λ is a unit. At q=17 the two modular wrap pairs cannot use their C alternatives: their difference from the lifted C label is ±17u, nonzero modulo 17^r. Hence all 16 originally D-only integer pairs must use D after all; no circular assumption about D is used.

For fixed projected d=a-b in D, the tilted difference is u[d+(m+1)b]+q(α+mβ). Distinct b for this label differ by nonzero integers of magnitude <q, hence are units. Since u is a unit and m+1 is nonzero modulo q^r, their lifted values are distinct. Different projected d labels are already distinct modulo q. The counts are exactly 3,5,5,3. Thus at least 16 D slots and 13+16=29 output slots are necessary, with no newly projected residues and singleton A,B,C. The bound is attained: take A,B,C literally over the integers, and D as the 16 distinct a+m b values for pairs not covered by integer C. All other pairs have their integer C slot. The reproducible script directly checks 90 instances (five primes, depths 2–4, every nonzero tilt valuation below the depth and three unit coefficients). This proof extends the tested q² statement to all depths and all q>=17.

When m=-1 mod q^r the original four D slots suffice. The argument does not handle simultaneous non-singleton A or B, replacing or adding projected residues, or arithmetic realization by actual prime labels.

## CRT boundary

The diagonal integer embedding is a genuine local cover with fixed cardinalities at m=-1 modulo any product of distinct proper primes. This does not imply an independent cartesian-product cover. A D-only pair in one coordinate, e.g. (-4,-3), and C-only pair in the other, e.g. (-4,-4), fail both global predicates in a naive product, although each coordinate is covered. Product cardinalities must not be presented as a CRT covering construction. Parity distributions depend on chosen representatives and common translations; zero-free shifts and CRT local witnesses are not sufficient actual-prime arithmetic compatibility conditions. No Erdős counterexample or global impossibility follows.

**Recommendation:** retain scoped local results, correct q=17 counts and reasoning, keep Issue #4 open.

Replay: `python3 -B -O independent_lifts.py` from this directory.
