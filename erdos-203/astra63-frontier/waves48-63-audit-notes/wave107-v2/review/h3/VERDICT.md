# Wave107 v2 Track1 independent audit

Pinned all48 SHA256 e6016e5f724cd3ed447c5386182fb8dc9942ed7a5bdf701c7155c54bde9bb8fb. 48 rows, 511 root tests, 218 distinct live branches. This is an inherited ledger not a new full arithmetic replay. The claimed 131 unclassified count follows from disjoint classification (59 exact-size impossible, 12 full-diagonal positives, 5 explicit positives, 11 exclusions, 131 unresolved). The exact-size impossible counts depend on interpreting row parameters as exact set cardinalities, not upper bounds.

- Compiled both source programs with g++ -O3 -std=c++17 -Wall -Wextra -Werror. Row4 reproduced 377520 normalized cases, 4 positives, min required 7. Direct pointwise witness matches previous audit.
- Row48 m=3 and 9 each reproduce 18876 normalized cases, no positive, min required 11; an independently written direct Python oracle on fixed B and unnormalized A checks 22308 cases each, no positives and min 11.
- Six additional negative controls run through stock classifier. Three q17 controls cannot run through this classifier: beta=11 unsupported, reports exit 0. All nine new controls independently proved by the one-hole bound below.
- Four q17/19 AP positive witness outputs directly verified by Python including exact set cardinalities and every point in A×B. These are local covers, not globally realizable arithmetic counterexamples.
- Independent direct small-case oracle matched 150/150 normalized cases.
- For fixed missing sum s∉C (|C|=q−1), the y satisfying y∈B and s−y∈A lie in intersection B∩(s−A), of cardinality at least a+b−q. Each requires s+(m−1)y∈D, distinct because m≠1. Thus D≥a+b−q. This proves rows 12,18 (q11),23,30 (q13),34,42 (q17) at listed slopes; e.g. row34 4>3 and row42 5>4. No dependence on heuristic witness search.
- General CLI unsafe: q32 causes UB shift; negative slope OOB (sanitizer); invalid alpha>q yields false local obstruction (0 checks), c>q yields false positive exact cardinalities, c=q and d>0 emits D={} of wrong size, unsupported beta and unknown mode exit zero; no explicit q-prime/slope/domain validation. Fix and reject malformed inputs before interpreting outputs. Witness finder intentionally caps DFS and heuristically searches; NO_WITNESS_FOUND_HEURISTIC is not obstruction.
- Normalization valid for prime q, fixed B=Fq or B=Fq\{0,1} via affine symmetry and independent x translation. Counts are normalized A/one-side offset combinations with completion existence, not number of all possible tuples.
- Status scoped PASS for named exact-grid controls with supplement, HOLD for generic CLI and global/arithmetical transfer, Issue #4 OPEN.

Reproduce using classifier.cpp and witness_finder.cpp binaries built in this directory as above. audit.py reads pinned source and logs. raw_oracle.py independent of C++ solver. Logs retain actual observations. Binaries omitted.
