# Wave 70 Track A3/A4 independent review

**Scoped result: pass; PR #2 / Issue #4 remain HOLD / OPEN.**

Fresh execution under `python -B -O` of the actual W70 wrapper with authentic pinned W65-W67 input data and strict checkers completed (exit 0):

- Four data SHA-256 pins match.
- 511 tested entries, 431 covector classes (histogram 362 singletons, 63 pairs, one triple, five quadruples); 10 historical W6 survivors at q>=11 in five classes.
- 1,225 primal and 1,225 dual private witness checks; 64 geometric mod-q^2 lifts with 26,756,368 points, 33,224 origin-only escapes.
- 137 moduli proved prime by deterministic MR64 implementations + 17 strict W65 Pocklington (97 checked proof nodes) + 1 strict W67 ECPP (23 links; terminal 2270707041304381), totaling 155 distinct tested root-bearing moduli.
- All nine W67 ECPP regression/mutation checks passed; W65 repeated-factor rejection passed; six composites rejected, one unsupported MR64-domain input refused, two live pin/schema checks rejected.

Independent calculation not using the wrapper's canonical BFS: enumerate all 24 permutations of covectors U=(1,0),V=(0,1),W=(1,1),Z=(1,m). For an ordered permutation(u,v,w,z), the normalized slope is
`det(w,v)*det(u,z)/(det(u,w)*det(z,v)) mod q`. Permute the four line counts correspondingly. The lexicographically smallest pair and orbit-cardinality match the W70 BFS on all 511 rows. Grouping by field and class gives identical 431-class histogram; the five W6-survivor classes agree whether field q is included or not for the actual data. For generic grouping, always include q.

A separate full base-grid sweep of all 1,225 odd moduli q and t in the W70 family (6,498,625 grid points) confirms full four-family coverage and 2,450 private origin-near witnesses. This is local geometry, not proof of existence of global arithmetic covers.

## Provenance

The data are pinned. The two strict checker modules are imported by command-line path, but their byte hashes are not checked by W70 prior to loading. Authentic locally executed checker SHA-256 values:

- W67 `verify_ecpp_strict_w67.py`: `b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318`
- W65 `verify_max_primes.py`: `4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d`

Pin these files by SHA before loading, or define a precise immutable ancestor tree identity with independently verified file hashes. Keep actual scope explicit. Genuine W70 strict verifier fixes both W69 mathematical regressions (mixed CRT ECPP, repeated Pocklington factors); no such regression remains in the authentic test paths.

The count-difference 523 historical bad-prime incidences versus 269 root-bearing row-q incidences is 254 across 48 rows; this is a count-difference only and does not prove arithmetic absence or exhausted support. Three absent maxima separately verified prime. Do not close Issue #4 merely because 155 root-bearing moduli are prime.
