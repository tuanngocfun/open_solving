# Council: Lean replication and scope

**Independent vote: original FAIL (exit 1); repaired conditional lemma PASS (exit 0).**
Official Lean 4.19.0, commit 6caaee842e94. Original SHA256 beffd21d57e04864693ba73a39afe6624671c61855baa7b9f93d1835e6cf3eda; separately repaired SHA256 43ba784de577db1ebdbe7e238f7f6ba9a39432b10d7ae46e4bee0cfa903f520d. Independent compiler rerun reproduced the original failures and the clean patched compile.

Independent diff against the untouched input shows precisely two proof-body replacements: the list-filter length lemma now uses the standard sublist theorem, and the false-membership branch explicitly rewrites the Boolean equality. No definition, theorem type, hypothesis, or conclusion changed. This is a legitimate proof repair, not a weakening of the theorem.

The theorem erdos203_no_covering_m assumes positivity of listed moduli and an already universally strict fan upper bound for witness list S. It concludes existence of a point in S avoiding divisibility by every modulus in the list P for each natural m. It does not verify that the concrete 32 JSON rows meet that hypothesis, prove the finite-representative bridge between their enumerated assignments and all functions r, bind a complete GCD prime pool, enforce positive exponents if the grid starts at zero, or settle the general problem. Accept this independently compiled lemma as separate evidence, not numerical Lean certification. Retain original input unchanged. PR-wide HOLD; no basis to close #3 or #4 from Lean evidence alone.
