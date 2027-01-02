# Independent Track 1: receipt gate v4

## Verdict

**PASS for exact finite-list relaxed-envelope calculations and the three-way receipt semantics; HOLD for a production proof-carrying receipt that authenticates full support or an independent K theorem.** Scope: local mathematical fixture arithmetic, not a global Erdős #203 result.

The verifier explicitly distinguishes observations (never certifies an upper bound), strict refutations W>B, and all-center exhaustive recomputation. The W104 local prefix gap is no longer treated as a refutation of the global max: the 2×4 B=7 fixture separately verifies both global maxima. The 1×1 example correctly separates all residues (max 2) from nonempty residues (max 1). The bound is the fan relaxation, not the exact maximum union size.

Independent test script: `independent_receipts.py`. It uses direct integer points, explicit residue tuples and all K-subsets (rather than sorting the top K), compares the result to the stock exhaustive verification function (144/144 PASS), then reruns each packaged fixture via the stock CLI (12/12 expected exit codes and verdicts). Run `python3 -BO independent_receipts.py /path/to/w105/source`. Output: `results.json`.

## Findings

1. **Proof dependencies are not verified.** `verify_exhaustive_conditional_bound` accepts a syntactically valid lowercase 64-hex manifest and proof hash, as well as boolean completeness declarations. It never reads and authenticates either artifact or binds a period/GCD to the explicit support. Its output scope correctly says explicit finite list, but `conditional=false` can be emitted merely on an unverified K-proof hash. A local mathematical illustration is period L=12, grid 2×2, base [5], no external primes and K=0. The explicit subpool has B=2<4, but the complete GCD is 455=5·7·13, and all four points are covered using one residue each (5:1, 7:2, 13:3). The supplied finite arithmetic is valid; it cannot independently establish an exclusion for that period. The result should distinguish finite explicit support verified from support completeness authenticated, and mark K proof verification false unless linked proof evidence is actually checked.
2. **Refutation target must remain the relaxed fan score, not coverability.** On a one-point grid with three base primes, an empty center residue gives W=2 but the maximum actual union is 1. Thus W>B refutes a claimed upper bound on the relaxed envelope, not a genuine bound on actual union unless independently justified. Document this distinction in the result type.
3. **Dual mode can return PASS without native verification.** Without binaries, it verifies row format and metadata relations only. The field `native_parity_checked=false` is honest, but status PASS cannot mean verified prime-pool coverage. Require both native verifiers for mathematical release, or call the no-binary result metadata-only. The packaged master invokes both, so this finding does not invalidate W102's separately checked 32-row results.

## Release advice

Keep prior GE100/Beyond-GE100 exact scoped receipts separate. Mark stock Track1 finite explicit-list arithmetic RELEASE; production support/K-proof authentication HOLD. Do not change PR #2/Issues #3 and #4 status based on this component.
