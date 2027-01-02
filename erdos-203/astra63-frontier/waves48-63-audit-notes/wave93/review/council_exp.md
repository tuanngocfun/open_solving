# W93 independent experiment council — scoped regression PASS, release HOLD

Reviewed the independent Exp1–4 reports and source. Confirmed smallest invalid survival replay and exact certificate distinction using unmodified source under Python -B. No remote/source changes; no new exclusions.

## Council decisions

| Experiment | Scoped credit | Remaining restriction |
|---|---|---|
| Exp1 | 960 independent filter rows passed; limits, CLI, omission status fixed | Supplied primes only beyond checked omission threshold; no scalable Bernstein/product-tree evidence, no production source binding |
| Exp2 | 11 positive and 23 negative independent certificate checks; bounded 1,792 candidate RUP sequences on satisfiable CNFs reject | Farkas sound for Ax≥b,x≥0; arithmetic-combination VIPR helper and positive-hint RUP only, not full production certificate checkers |
| Exp3 | 1,150 independent exact orbit rows passed; boolean/forbidden distortion regressions fixed | Invalid survival range accepted; unconditional use of conditional tail input unsafe without certified domain-specific tail bounds |
| Exp4 | Complete gcd factorization independently resolves both fixed periods; 1001 Capelli cases agree | Neither complete reciprocal sum proves closure; helper nonunit validation and test coverage still require repair |

### P1 — true Exp3 API defect
Direct replay:
`compute_conditional_tail_bound(2,1,[1])` returns lower_bound='1', strictly_positive=True in default proof_gate_mode=True. Numerator/denominator 2/1 is the smallest integer-denominator normalized positive overflow; a normalized fraction cannot exceed one. 3/2 returns 1/2 positive; -1/1 also is accepted though not a valid probability. Reject unless (0\le n\le d), in addition to d>0, irrespective of mode.

The underlying expression is a conditional union bound, and the return scope does say conditional. Do not classify every accepted numeric tuple as a proof falsification. The extra problem is that proof_gate_mode doesn't enforce its intended mathematical premises and the same labels are returned in exploratory mode. A concrete **valid range, unsatisfied premise** control: use m=1 on common 12×12 torus for primes 7 and 5; translate by (12,12). The orbit through (2,0) is singleton, p=7 base survives (2²·3⁰+1 ≡ 5 mod 7), p=5 hits (same expression ≡0 mod 5). Actual remaining fraction is 0. Using joint order 4 for p=5 and distortion 1 with base fraction 1 returns claimed lower_bound=3/4. The error arises from assuming uniform hit density 1/4 on this orbit, not from the subtraction itself. Entire finite torus may admit uniform fiber density 1/joint order; a single directional coset need not. Require full domain identity, prime/base linkage and independently replayed measure bounds or proven distortion before any production positivity label. Clarify docstring: certificate dict is not actually accepted; proof mode forbids distortion below 1 unconditionally.

### P1 — Exp2 binding/inference contract; arithmetic itself sound
Exact replay `verify_farkas_dual(2,1,[(0,0,1),(1,0,-1)],[1,0],[1,1])` returns valid, y_dot_b='1', col_sums=['0']. The contradictory input encodes x≥1, -x≥0. For feasible x≥1, `verify_farkas_dual(1,1,[(0,0,1)],[1],[1])` rejects E_FARKAS_COL_VIOLATION. Indeed multiplying each row by nonnegative y yields yᵀAx≥yᵀb>0, inconsistent with yᵀA≤0 and x≥0. No arithmetic counterexample identified.

On the feasible x≥1 system, `verify_vipr_combination([[1]],[1],[1],[1],1)` correctly returns valid. This validates the linear combination only, not infeasibility. The helper's lack of final contradiction is scope limitation, not a false arithmetic PASS. A production gate must reconstruct canonical period-bound matrix/CNF and enforce the full inference graph and contradiction independently, not accept a caller-supplied irrelevant contradictory input. Do not label these Full VIPR/LRAT format checkers; use exact linear-combination and strict RUP primitives. Sparse duplicate summation is a defined interpretation only if producer/consumer agree; reject duplicates or canonicalize explicitly. A fresh lower clause ID does not unsoundly derive UNSAT, although full format requirements are different.

### P2/P3 — scoped helper and performance findings
- Exp1 matching is joint **order dividing** L, not equality. Correctly labels unchecked omission status. Cap configurable omission resource use or leave it explicit research-only. This is not evidence of a mathematical defect in finite supplied-list outputs.
- Exp3 reject malformed (1,2,999) directions and guard standalone nonunit order helper (nontermination risk, but internal bases 2/3 and primes ≥5 are safe).
- Exp4 exact complete joint-order sums: L=55,440: 21493/18480 > 1; L=65,520: 4519/4095 > 1. Neither is an exclusion nor evidence of actual cover. Source partial results correctly retain period_closed=False. Its public order routine accepts nonunits; called domain safe. Broaden selftest to catch negative odd-power branch, Sophie-Germain branch and closure-label mutations.

## Release status
Credit regression repairs independently, but never equate these selftests with real-input semantic track replay. Priority is authenticated inputs and gate semantics, then Exp3 proof-domain/range, then helper scope/validation and performance. Existing certified count unchanged (160/557); remaining 397, including any gated Batch 1B; PR #2 DRAFT/HOLD and Issues #3/#4 OPEN. Global Erdős #203 remains OPEN.
