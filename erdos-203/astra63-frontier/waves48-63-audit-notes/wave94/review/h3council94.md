# W94 independent geometry council

**Verdict: HOLD Issue #4 and theorem-level merge.** Independently reran the actual W94 suite (6/6 PASS) and separately enumerated all point-line incidences with direct equations, without importing the W94 geometry code.

## Construction and missing-direction theorem

Let q be an odd prime power, R the nonzero squares, N the nonsquares. Use x=c and y=c for c in {0} union R, then x=s y for s in R. All points not covered by the first two families have both coordinates in N; their ratio belongs to R. The family has (3q+1)/2 distinct lines and m=(q-1)/2 missing directions: it saturates n+m=2q. Parallel multiplicity is (q+1)/2; pencil multiplicity is at most (q+3)/2 (at origin), strictly less than q for q>=5. Thus these are neither full parallel bundles nor full pencils.

Adding lines x=s y+1 for all but one nonsquare s gives 2q-1 lines with precisely one missing direction. No q≡3 mod 4 assumption is necessary unless specifically designating -1 as the missing direction.

For any cover omitting m>=1 directions, choose one missing direction as vertical. Write the cover lines y=ax+b and dualize to points (a,b). Since for every (x,y) some original line passes through it, the dual set meets every nonvertical line b=-xa+y. Its vertical classes a=c miss exactly m-1 of the q possibilities. Add one point in each missing class to make an affine blocking set of size n+m-1. The classical Jamison–Brouwer–Schrijver affine blocking-set bound gives n+m-1>=2q-1, or n>=2q-m. No nontriviality assumption is needed. This is a deduction from the cited general bound, not a new proof of that classical theorem.

## Independently counted coverage

| q | family | lines | missing | covered/total |
|---:|---|---:|---:|---:|
| 5 | corrected core | 8 | 2 | 25/25 |
| 5 | corrected extension | 9 | 1 | 25/25 |
| 5 | literal +1 core | 8 | 2 | 23/25 |
| 5 | literal +1 extension | 9 | 1 | 24/25 |
| 7 | corrected core/extension | 11/13 | 3/1 | 49/49 each |
| 11 | corrected core/extension | 17/21 | 5/1 | 121/121 each |
| 43 | corrected core | 65 | 21 | 1849/1849 |
| 43 | corrected extension | 85 | 1 | 1849/1849 |
| 43 | literal +1 core | 65 | 21 | 1618/1849 |
| 43 | literal +1 extension | 85 | 1 | 1838/1849 |

The corrected q=43 extension histogram is {1:745,2:641,3:261,4:200,22:1,23:1}; matches W94. Literal +1 extension histogram {0:11,1:492,2:915,3:430,43:1} gives a full pencil at (1,0), even while missing 11 points. Therefore replace the blueprint's base +1 with zero and remove contradictory provisional comments; keep +1 only on extension lines.

H3-b and H3-c as actually worded are **answered YES** by the corrected core, not OPEN. If one narrows H3-b to exactly one missing direction, n<=2q-2 is impossible by the bound above, whereas the omitted-multiple-direction case is refuted by the core. Any arithmetic hypothesis must state additional necessary side conditions rigorously; an unspecified 'spread' condition cannot be retroactively used to reject explicit counterexamples.

## Original issue scope

Independent review of LOCAL_ALGEBRA_AUDIT.md confirms the original Issue #4 requirements are not settled by these affine examples: branch-support union vs intersection, projective root inversion, repeated-factor RHS5 term (both paths), all 48 rows, all-k Step 2 including r=1 and singular loci, and correct transfer to actual prime/modulus realization. QR constructions supply local geometry counterexamples, not an arithmetic counterexample to Erdős #203. Accept the verified executable coverage only, not the erroneous written formulation or theorem transfer. No new finite-period exclusion. Keep #4 open.
