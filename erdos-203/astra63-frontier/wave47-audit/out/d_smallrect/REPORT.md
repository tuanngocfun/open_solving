# Exact small-rectangle census (q=29, four directions)

Each target has canonical line counts (26,b,c,d), slope m; uncovered coordinate sets A,B have sizes 3 and beta=29-b=c+d-1. Cover requires every point of A×B to be hit by x+y∈C or x+my∈D.

1. Translate/scale both coordinates by a common nonzero scalar to normalize A={0,1,t}. The six choices of ordered distinct x-coordinates generate the usual affine triple equivalence; retain the minimum t. This gives exactly five representatives.
2. Independent y-translation retains the normalized A and changes C,D by corresponding shifts. Use D'=m^{-1}D and enumerate translation classes, represented by the least numerical bitmask among shifts placing 0 in D'. For nonempty proper subset D' the translation action is free since q is prime; count per t is binomial(29,d)/29.
3. For each x, U_x=(C-x)∪(D'-m^{-1}x). A valid cover contains B in every U_x, while |U_x|≤c+d=beta+1. Hence each directional disagreement $U_0\setminus U_1$, $U_1\setminus U_0$, and $U_x\setminus(U_0\cap U_1\cap U_t)$ has size at most one. Enumerate all binary C-membership strings of size c, pruning only when a fully known disagreement already exceeds one. Check exact cardinality of U0∩U1∩Ut at completion. A surviving subset of size beta gives a witness; exhausting all cases excludes the orbit.
4. No use of W46 moment-based eliminations, LP heuristics or floating point. Positive controls 4,4,1,9 and 10,10,1,3 reconstruct known W46 covers. The finite run is a certificate by exhaustive replay, not an analytic claim about all q.

Replay: `bash replay.sh`. Search logs preserve exit status: only `EXHAUSTED` followed by exit=0 counts as exclusion, never timeout. Report applies only to the four-direction 56-line census, not actual number-theoretic covers or Erdős #203.

Observed triple-pruned replay: 37/39 completed exact exclusions, no witnesses; two 5-second timeout cases (26,11,10,9,7) and (26,11,10,9,20) remain unresolved in that run. A separate longer replay is tracked in final_two.log. Thus the reported 57 open labels can be reduced to at most 20, pending independent review of source and any longer replay. This reduction does not independently validate earlier W44–46 eliminations.

**Final update:** both 20-second reruns completed successfully, with no witnesses and 114/1 completed C candidates respectively. All 39 target orbits therefore exhausted. All canonical-D counts agree with 5 binomial(29,d)/29. Subject to independent code audit, this eliminates all a=26 residual labels, 57→18 remaining reported labels.
