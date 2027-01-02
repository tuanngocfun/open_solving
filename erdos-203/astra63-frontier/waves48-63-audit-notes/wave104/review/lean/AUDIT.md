# Wave104 Track7 — independent Lean and finite-model audit
**Original: FAIL (actual Lean 4.19.0). Separate repair: PASS.**

Original source SHA256 `85700d582900702c2b66fb6cbf508f5d77ce42b7132612d586d62663e0c9d5a2`.
The prefix ending immediately before the separator newline preceding the Wave104 section has length 19334 and SHA256 `05331689d77e971527b5eabe4788e6d8f0a35a5bb617029e1191c3b5f3599c48`, exactly the prior repaired W103 source. No alteration to that prefix.

## Reproduction and minimal repair
Downloaded the official Linux release from https://github.com/leanprover/lean4/releases/download/v4.19.0/lean-4.19.0-linux.tar.zst and extracted it with `tar --zstd`. Actual tool version: Lean 4.19.0 x86_64-unknown-linux-gnu commit 6caaee842e94 Release. Archive SHA recorded in sha256.log, for reproducibility rather than independent release authentication.

- `lean W104TopKResidual.lean` returned **1**, with eight errors (stock_compile.log). The reported lack of Lean means this is a new independent compilation failure, not misrepresentation of a tested success.
- Three failed proof steps near lines 512,521,527: simplification reduced inequality goal to True, not the original inequality proposition. Correct with trivial.
- Line 622: explicit Sublist constructor indices needed to bind the sorted tail; otherwise Lean cannot infer metavariable.
- Line 786: List.sum_append is absent in this version's Std; prove a local nat-list sum append lemma by induction and omega.
- Line 882: redundant decide after rw already closed goal.
- `lean W104TopKResidual_repaired.lean` returned **0** with no diagnostics. The separate repaired source is SHA256 `ebec61f211c9860243c404dc3e248fd47a5656264525a34315fe31c04fd54280`. All preexisting theorem statements and definitions unchanged, one small new helper lemma only; see repair.patch.
- A second run with appended `#print axioms` and `#check` commands returned 0; axiom_audit.log reports only propext, Classical.choice, and Quot.sound (no sorryAx, custom axioms or native_decide). The main finite theorem and its concrete instantiation were checked.

## Independent mathematics
1. `python -B verify_topk_math.py` passes **1,476,566** cases, all lists length 0..6 over weights 0..3, all sublists, all k from the sublist length through n+1. These checks are sanity tests rather than replacement for the kernel theorem.
2. `python -B verify_concrete.py` independently builds masks by modular exponentiation and enumerates every distinct-mask tuple for all 11 subsets Q of E_small of size at most two. **678,405** mask tuples; exact maximum cover equals the claimed direct sum in every subset, maximally 12/16. Prime weights: {5:4,7:3,13:2,11:2,31:1,41:1,61:1}. L12 exact integer gcd=455, L60 gcd=47322275, but the pure theorems themselves take explicit modulus lists and do not prove these arithmetic identities.

## Scope and governance
The repaired general theorem is a sound finite-list union bound: if the center-specific bound is < |S| for **every** center assignment, every duplicate-free Q of length <=k chosen from the explicitly finite E leaves at least one witness uncovered by P++Q. It assumes the universal strict bound and Q containment/cardinality. It does not establish these assumptions for the four large W104 cases, determine an inherent cap on K, handle arbitrary external primes, prove complete arithmetic pools, or solve Erdős #203. The concrete theorem quantifies m : Nat and the given four external moduli; not all integers (extension by modular congruence is possible but not part of the source). It is independent of the historical 748, H3 arithmetic realization, GE100 list, and unfinished Batch1B. Release the repaired finite theorem separately; do not describe the original as kernel-verified. Maintain PR #2 HOLD and Issues #3/#4 OPEN on these grounds.
