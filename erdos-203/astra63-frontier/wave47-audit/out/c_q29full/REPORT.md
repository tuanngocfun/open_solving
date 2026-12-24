# Council D — complete local q=29 orbit registry

**PASS under the finite model and exact necessary moment equations.** This combines the previous independently reviewed moment proof with the complete exact replay logs. No claim is made to solve Erdős #203.

The registry is of canonical four-direction line-count/slope profiles for the affine plane F_29²: directions X, Y, X+Y, X+mY with distinguishable m∈{2,…,28}, all four positive line counts at most 28, sum 56. Coordinate changes and direction permutations identify profiles. A witness establishes existence of some choice of offsets, not that every choice covers.

The coefficient of X^(28−a)Y^(28−b) in (X+Y)^c(X+mY)^d must vanish for a cover, from the w=0 interpolation identity. Hence it must vanish after every permutation of the four directions. The independent registry enumerated all sorted count tuples (a≥b≥c≥d≥1, a+b+c+d=56, a≤28), slopes 2..28, and regenerated normalized determinant slope transformations. This yields 562 strict-H-blind profiles. Profiles outside this necessary test cannot cover. Directions with an entire parallel class, zero direction counts, or different total line counts are not classified by this artifact.

| Source group | Actual direct witness profiles | Exact moment exclusions |
| --- | ---: | ---: |
| W44 | 98 | 266 |
| W45 | 44 | 12 |
| W46 | 56 | 29 |
| New | 5 | 52 |
| Total | 203 | 359 |

The earlier 307 elimination profile keys match independently generated sets exactly; all 307 replayed results are ELIM with no example or timeout. The newer 57 keys match exactly the W46 unresolved set; 52 ELIM and 5 LIVE. The registry rechecks each of 203 witness profiles on all 841 grid points, legal distinct offsets, total 56 lines, and canonical orbit labels. Its dictionary rejects overlap and verifies complete set equality. The 203 direct examples (actual line lists and slopes) and 359 classifications with enumeration counts are in registry.json.

The proof obligation for elimination is the finite moment search soundness argued in Council B; this script checks key alignment and output semantics, not a second independent implementation of the full exhaustive moment solver. The latter executed earlier on all 359 eliminated profiles. The moment equations are necessary, not claimed generally sufficient. The direct cover test establishes sufficiency for the 203 explicit examples.

Reproduction: from this directory, `python3 -B -O registry.py`. Source data and earlier replay artifacts are used relative to the audit directory; no originals altered.
