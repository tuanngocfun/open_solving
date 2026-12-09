# Recursive independent splits in the swapped 53-smooth pilot

**Result.** With the same complementary measures and fixed mod-53
deletions `(107, 743)` as the [swapped-fiber pilot](SWAPPED_53_PILOT.md),
recursively splitting the 15 coordinates improves the best signed
escape lower bound from about `-0.003966512195` to
`-0.002427431548`. The usable floor remains zero. This proves neither
a 53-smooth exclusion nor a cover, and does not settle Erdős #203.

## The bound

Write `W(S)` for the sum of the offset-uniform upper caps of rows whose
entire support lies in a coordinate set `S`. Let `L(S)` be a lower
bound on the measure escaping those rows, and `E(S)` the actual
escaping mass. For a split `S = A ⊔ B`,
escape from rows supported inside A is independent of escape from rows
supported inside B under the existing product measure. The rows
crossing the cut have total upper cap `W(S) - W(A) - W(B)`. Therefore

```text
E(S) ≥ L(A)L(B) − [W(S) − W(A) − W(B)].
```

The algorithm takes the maximum of
the union-bound floor `1-W(S)`, all such split bounds, and zero.
At the root it also records the strongest signed bound before clipping.
Induction on the number of coordinates proves validity. Each row is
charged once, at the first cut it crosses or at its unsplit leaf.
No pairwise intersection of individual row events is assumed.

The exhaustive search optimizes this recursive **family of bounds**
for the fixed pair. It does not optimize all choices of measure or
jointly search different anchors. In particular, the remaining
deficit is not a lower bound on the true distance to an exclusion.

## Exact replay

```sh
python3 erdos-203/combined-screen/tools/pilot_recursive_53_split.py
```

The runner rebuilds the pinned 2,399-row core and 2,215-row base. It
computes support subset sums, evaluates **7,141,686** unordered cuts across
all subsets using scaled integers, and then independently replays
the winning tree as exact fractions over the original row list.
Its best signed root value is

```text
−305224240691000012993193414463309 / 125739587132926826112260288040960000
```

The script includes small checks that separate a nested split from a
flat three-block split and catch a missing debit for a crossing event.
Since the floor was not positive, no mod-47 conditional mean is
evaluated. Even a positive floor would still have to be large enough
for the rare-direction inequality; a sign change alone would not
prove the exclusion.
