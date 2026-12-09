# 53 in the base; 47 as final fiber

**Result:** The reversed choice improves the available lower bound, but neither tested family certifies a positive escaping mass. This is not evidence that a cover exists.

**Input.** With joint order at most 100,000, recover the 864 new order indices, check the pinned digest for all 2,506 rows, and peel to the 2,399-row core. Set aside the 184 rows divisible by 47. Of the 2,215 remaining rows, 154 are divisible by 53, all to the first power. The implementation reuses the existing discrete-log and local-cap code; this is not an independent verification of those routines.

**Measures and uniformity.** Freeze the 47-candidate local measures through 43. At 53 choose two nonparallel anchor rows from these 154 and delete their lines. Translate their intersection to the origin; this only relabels the offsets of other rows. Use the four unused normals (1,18), (1,33), (1,37), (1,40) as spare rays. Their inflated caps never enter the observed rows. The two anchors have zero mass, other rows parallel to an anchor have cap 1/52, and other observed normals have cap 1/53. These are offset-independent upper bounds, not exact masses for all rows.

**First search.** For each of 11,537 unordered nonparallel pairs compute the escape lower bound L=1−W+AB, where W is the sum of row caps, A sums caps of rows supported on {2,3}, and B sums those coprime to 6. The two subfamilies use disjoint coordinates, hence their covered sets are independent under the product measure. When A,B≤1 their combined coverage is at most A+B−AB; all other rows are union-bounded. The best pair is (107,743); recomputing its row weights individually gives

    L = −476381574762476724059163548762677 / 76578244795241149737541979934720000
      ≈ −0.006220847396.

**Second search.** Only for this winning pair, enumerate every bipartition of the active prime coordinates, counting complements once. For each side sum caps for rows supported entirely on that side; mixed-support rows still contribute to W but not A or B. Subset summation uses integer arithmetic over a common denominator. Among splits with A,B≤1, one maximizing side is {5,7,17,19,23,29,37} (the other side is its complement). The improved lower bound is

    L = −246880064842148008902535669790572109 / 62241095630798778925568842580275200000
      ≈ −0.003966512195.

The second optimization is not joint over all anchor pairs and partitions. Neither bound improves the trivial nonnegative floor to a positive one. Consequently no conditional mean or rare-direction penalty is certified, and neither an exclusion nor a cover follows. A next test is to jointly vary the split and anchors, or bound overlap among mixed-support rows with a separately proved offset-uniform inequality.

**Replay.** From the repository root, run `python3 erdos-203/combined-screen/tools/pilot_swapped_53.py` with Python 3.10+. The script checks the pool hash, compares the optimized pair against direct per-row summation, and checks both exact floors.

A [recursive split test](RECURSIVE_53_SPLIT.md) narrowed the deficit further
for the same fixed anchors, but still did not certify a positive floor.
