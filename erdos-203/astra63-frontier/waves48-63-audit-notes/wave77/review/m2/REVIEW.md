# Wave 77 Track 01: independent M2 audit

## Source issues

- `enumerate_key_exact` has a zero-weight-2 branch bug: it calls `dfs(E0,3,None)` where `E0` is four lists `[1,0]`. The zero coefficient at index 2 has not been appended. Later `extend_state(E,w,v,t)` appends weight-w values at the end, so this branch assigns the w=3 result to index 2 and ends with undersized monic coefficient vectors. It is not an exhaustive zero-vector branch. Correct call: `dfs(extend_state(E0, 2, [0]*4, t), 3, None)`. Independent verifier starts at w=2 without excluding zero. The bug is structural even if its effect on this finite census is nil.
- The submitted `known4_keys` value records previous ledger keys only; it does not re-enumerate them. `main()` enforces status counts but does not enforce exact unique key sets nor validate the 8 new expected per-key counts. The immutable original pinned ledger protects this run, but a general fail-closed checker should compare exact expected key sets and semantic counts. A finite classification of these particular keys cannot imply universal absence of local covers.
- The quadratic projective and one-step affine pruning used by the source can be justified by total weight grading: the next residual of weight w+1 is affine in one coefficient of weight w>1, since 2w>w+1. At weight 4, with weight1 coefficients zero, weight3 cannot contribute, and the dependence on weight2 is homogeneous quadratic. This explains why the source's nonzero-ray pruning is sound, but independent audit uses neither shortcut.

## Independent method

Use previous W67 ordinary signed elementary polynomial quotient calculation, but independent reverse-column modular elimination. For each degree and prime enumerate all distinct-root centered subsets, choosing the smaller complement when possible. For a proper set in a prime field, each translation orbit has q elements (proper nonempty sets cannot be invariant under a nonzero translation); because the set's degree is invertible, each orbit has exactly one centered translation. Thus each family has \(\binom qn/q\) centered subsets, explicitly checked with unique monic coefficient polynomials. Store every attainable initial coefficient prefix; this prunes precisely those prefixes which cannot complete to a distinct-root centered polynomial. For each key, independently verify K0 and two-by-two centering rank. Then enumerate *all* affine linear solution branches one weight at a time, including weight2 equal to zero, and check actual weighted quotient residual after each step. Upper weights cannot affect lower weighted equations. Finally recover every actual split root set and check every pair in A×B by direct membership, with unique complete ordinary coefficient states in a set. `independent-cover-ledger.json` contains the actual exact centered covers, not merely one witness per key.

## Generic slope m=-1

A separate exact integer convolution script `check_neg1_independent.py` recomputes all 61 shapes and minors with direct permutation determinants, rather than importing W77's formulas. Confirms six generic K0-zero shapes and four generic rank≤2 shapes. The latter have det(CD1) nonzero in every proper prime, because all prime factors are at most the maximum shape degree. All four nongeneric proper key incidences have no M2 rank drop; the other two generic K0-zero shapes have no proper rank drop as well.

**New explicit infinite local-cover family** for all four generic rank-drop shapes (not a global obstruction): choose k∈{1,2,3,4}, and integer sets

```
A=B={-5,-4,...,5},
C={-(9-k),...,(9-k)},
D={-k,...,k}.
```

Sizes (11,11,19−2k,2k+1) give precisely the four shapes (11,11,17,3), (11,11,15,5), (11,11,13,7), (11,11,11,9). For x,y∈A×B, |x+y|+|x−y|=2 max(|x|,|y|)≤10. If x−y∉D then |x−y|≥k+1 so |x+y|≤9−k, hence x+y∈C. For **any prime q>max(shape)** reduce integer representatives modulo q, preserving sizes (each set is a consecutive interval of length less than q), centering (symmetric around zero), and membership. Therefore these proper centered local covers exist for every proper prime q at the excluded generic slope m=−1. The direct independent check verifies all 121 integer pairs and 160 (shape, prime) incidences q≤200. Not a classification of every possible cover, but closes the existence-vs-nonexistence question for these four generic shapes.

These local covers do not relax any outstanding arithmetic realizability or prime-order lifting obligation, and cannot justify a global solution claim. Keep PR #2 HOLD and Issue #4 OPEN until the remaining H3 factor/support and B1–B5 bridges are proved.

## Actual execution evidence (not inferred)

Submitted track `ERDOS_REPO_DIR=<pinned checkout> python -B -O <source>/w77_t01_m2_8open_and_245.py` exited 0, live runtime 127258 ms. It reports 245 for the ten previous LOCAL_COVER keys, 437 across the eight new keys, 8/8 live, 0 eliminated. The raw JSON is `t01-live.log`.

The focused source-fix experiment `check_zero_branch.py` restores the missing weight2 zero coefficients and visits just that branch, for all 22 relevant keys (including four previously known half-slope keys). All 22 return zero valid covers; the reproducible `zero-branch.log` confirms the zero-branch bug does not affect these particular source counts. The independent full checker still avoids using this patched source or its projective/affine pruning, instead directly enumerating all linear solution branches and testing prefix membership.

Independent full run completed with exact results below (all 22 relevant keys, including the four previously recorded but not re-executed by T01):

| Previous status | Keys | Independently enumerated centered covers |
|---|---:|---:|
| LOCAL_COVER | 10 | 245 |
| HOLD_HIGHER_NULLITY | 8 | 437 |
| KNOWN_LOCAL_COVER_HIGHER_NULLITY | 4 | 546 |
| Total | 22 | 1,228 |

`cover-counts-and-digests.json` contains exact per-key normalized counts, a witness, and the sorted full cover-list SHA-256 digest; the full witness output is regenerated by `independent_m2_cover.py`. `cover-summary.log` rechecks every cover for centered distinct sets and direct membership, verifies the eight new per-key outputs against W77, and confirms **zero of 1228 covers have all weight2 coefficients zero**. Thus the zero-branch omission is repaired in the independent logic and no numerical count discrepancy remains. The previous 552 local covers included one additional q=13,m=2 parameter key (6 covers) not in this M2 rank-drop census; the four overlapping higher-nullity keys account for 546, not all 552. Combined disjoint normalized local-cover counts (if retaining that prior six-cover key) total 1234, with the known-4 set counted once. No global inference.

Reproduction in an exact pinned checkout (using fresh temporary paths for generated large witness list):

```sh
python -B -O check_neg1_independent.py
python -B -O independent_m2_cover.py "$ERDOS_REPO_DIR" /tmp/m2-covers.json
python -B -O summarize_exact.py /tmp/m2-covers.json t01-live.log /tmp/counts.json
```
