# W103 finite mathematical gate audit

Independent direct integer-set oracle, no W103 residue grouping code in the reference path. Tested 680 cases (five prime pools, n=1..17, every center subset), checked exact maximum union against the mathematical upper bound, sampled 85 native C++ CLI runs, and independently verified 120 full integer GCDs (L=1..120) using Python arbitrary-precision exponentiation and Euclidean GCD. All matched. 496 strict finite results within this toy domain. The H-B min-cost relation is an algebraic identity, not a second independent mathematical bound.

The new Python engine genuinely constructs fibres from the prime pool and grid; it ignores caller-provided aggregate arrays. Declared center cardinality and membership, prime count, H (explicit or derived), B, margin, cost and strict status are checked. The exact GCD check plus deterministic prime verification establishes the entire pool for the checked L, not a claim that a partial sieve is complete.

Scope: the fast C++ recurrence computes successive residues by multiplying unsigned 64-bit values by 2 or 3 before reducing. This is fine for the shipped fixture prime ranges but not sufficient to justify unrestricted exactness for primes near the unsigned 64-bit limit. Use widened modular products or GMP for every recurrence, and check count/index integer width before interpreting the native engine as general. Python arbitrary precision and dual parity give independent protection for the tested scope. Empty GCD pool (G=1) is rejected by the nonempty-factor contract; that is an unsupported simple true case, not a false positive.

A per-file mathematical verdict does not authenticate a historical cohort, imply unbounded hybrid exclusion, or close Issue #3/#4.

Additional actual CLI tests: all 27 outcomes across python/cpp/dual modes matched expected status, including 3 valid exact L=12 certificates, 3 that contain ignored empty shortcut arrays but still recompute genuine bounds, and 21 invalid mathematical rows (incorrect margin/H/B, center duplicate, width mismatch, prime power mismatch, one-point falsely strict claim). No false acceptance observed in these ordinary finite fixtures.
