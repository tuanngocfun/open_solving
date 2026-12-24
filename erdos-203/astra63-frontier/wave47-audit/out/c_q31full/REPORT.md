# Council H: complete q=31 four-direction local classification

**PASS for local census, source-accounting and witnesses; final 55 independent replay PASS.** This is not Erdős #203 closure.

Independent canonical census reconstructs normalized third/fourth normals through coordinates in the basis of first two normals, then rescales coordinates so third is X+Y. It enumerates sorted positive line counts summing to 60, all 29 permissible slopes, every S4 permutation, and directly calculates the binomial coefficient H in each transformed basis. Exact 734 H-blind orbits match archived set; profiles with nonzero H in any transformed basis cannot cover by necessary leading coefficient test.

Independent registry checks:
- 113 distinct parity witnesses regenerated, each 60 lines and all 961 grid points covered.
- First small-slice result set: 174 ELIM + 1 LIVE.
- Merged full result set: 325 ELIM (270 initial +55 final), 114 LIVE, 7 TIMEOUT. All 7 timeouts recovered by direct independently checked cycle witnesses; no timeout counted as exclusion. All redundant cycle witnesses checked as well.
- The final 55 are exactly the original 446 residual profiles minus the first 391 records, with byte-equivalent decoded JSON records in consolidated results. No dropped/duplicate/overlap except intentional copied final records.
- Every LIVE polynomial decoded independently via direct finite field polynomial evaluation; distinct root counts required, complements A/B converted to actual line-offset sets, canonical identity reconstructed, and all 961 points covered in each. All parity and cycle witnesses likewise checked directly.
- Registry is partitioned by exact canonical keys, 734 = **499 NO COVER +235 COVER**. It retains actual offset sets and slope for every COVER. 
- Independently replayed 55 final profiles, all ELIM, exact node count vectors agree 55/55. Prior 174+270 elimination records not all freshly replayed in this council pass; method proof independently audited in Council A, generalized e1 treatment below.

The full solver enumerates M1 solutions after centering A/B by translations, quotients C/D first coefficients by common field scaling, and later degree 2,3 use stabilizers of every earlier coefficient vector. The zero orbit retained. Centered subset prefix tests disabled for noncentered sets; full distinct-root checks retained. Timeout raises explicit TIMEOUT and each successful leaf verifies true coverage; no false elimination mechanism identified.

## Reproducibility fix
Original finals31.py run() dynamically reads summary.json['remaining'], now overwritten to empty after merging final results. Preserve originals; new final55_input.json pins the actual 55, and replay55.py verifies its exact unique membership against final results then calls check() independently for each profile, requiring ELIM and exact count vectors. check.py explicitly verifies pinned profiles are the complement of original first 391 and consolidated equality. Run from any working directory with python3 -B -O replay55.py. Prior merged reports retaining '55 unresolved' are historical and must be labeled as such.

Files: check.py/check.log, registry.json, final55_input.json, replay55.py/replay55.log. No original sources modified.
