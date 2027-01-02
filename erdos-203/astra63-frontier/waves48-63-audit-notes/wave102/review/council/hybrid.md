# Council vote: perturbation lemma PASS; unbounded numerical hybrid claim HOLD

Fix a finite witness set S and core C. Let U be the union of the chosen core fibres, and let w_p(T) be the largest size of a single p-fibre intersected with T. A putative pure cover using at most one fibre per distinct prime in P covers at most

B_C(P,S) = max over core assignments [ |U| + Σ_(p in P outside C) w_p(S outside U) ].

When Q is a finite set of distinct extra primes, disjoint from P, neither C nor S changes, and each additional event is one such fibre, pointwise monotonicity gives

B_C(P ∪ Q,S) ≤ B_C(P,S) + Σ_(q in Q) w_q(S).

For the fixed-S (non-remainder) version the additional summands are constants, hence equality. Thus a **strict** external weight budget below the slack suffices, not mere equality. Empty core fibre choices can be omitted if the aim is a valid union upper bound: replace an empty choice with any nonempty fibre before bounding the actual cover. However, the numerical value of the resulting relaxation need not equal the version enumerating empty choices. The specialist checked this distinction on toy inputs and exact seven base values using both conventions.

The specialist's 7/7 base and 7/7 mod-5 recomputations match the original reported values for the stated 40×50 grid. Two pools were originally complete and five originally marked incomplete; reconstruction from prior exact register plus the specified capped pool/claimed maximum makes these particular results reproducible, but does not transform a truncated pool into a complete one. If 5 divides m then p=5 indeed cannot divide 2^a 3^b m+1; this merely eliminates that prime's event. It does not characterize m as a perfect power or exhaust the polynomial-factorization events of the hybrid model.

**Independent council check:** `hybrid_check.py` performs full direct scalar residue counts on the specialist's four finite witness sets (no bitset optimizer), checks each distinct q by deterministic trial division, checks the q-threshold, and directly checks that q is outside the *actual* joint-GCD support via modular exponentiation. All outcomes byte-identical under -B and -BO.

| L | q threshold | Claimed K | Recomputed sum | Gap |
|---:|---:|---:|---:|---:|
| 10004400 | 1000 | 40 | 278 | 278 |
| 10208880 | 1000 | 62 | 390 | 390 |
| 10462320 | 500 | 48 | 394 | 394 |
| 10462320 | 1000 | 63 | 395 | 394 |

These are explicit finite witnesses that the **claimed K values do not universally meet the strict additive budget**, even for q≤200,000. They do not prove an augmented cover exists or refute a tighter remainder-based certificate for those external sets. A cutoff-specific result could still be true, but the original summary lacks the source generator, declared upper q cutoff and full external lists for all 14 checked augmentations (only ten entries given for each). Require exact lists, cutoff and/or a proven uniform tail bound before ratification. Polynomial cosets also require their own direct bound on their actual union or complement; the prime-fibre perturbation lemma alone is not a hybrid theorem.

Council disposition: accept the elementary conditional lemma and the scoped base/mod-5 diagnostic; retain all claimed universal K maxima and original 14 augmented results as HOLD until reproducible, and do not infer general hybrid exclusion, #3/#4 closure, or PR #2 merge. This does not invalidate independent W102 32-row pure-period certificates.
