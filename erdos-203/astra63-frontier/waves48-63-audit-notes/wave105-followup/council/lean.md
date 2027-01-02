# Council independent Lean audit — finite CRT-primary avoidance

**Vote: RELEASE abstract finite avoidance / peeling lemma only. HOLD arithmetic CRT transfer and global Erdős claim.**

## Independent kernel replay

- Executed the official Lean 4.19.0 binary (commit 6caaee842e94) on unchanged `lean/CRTPrimaryPeel.lean`; exit 0, no diagnostics. Input SHA-256 `56184a13b800536e23743d2dd5ed647da500d49e4acccc3dedc5686a2d04d7f7`.
- All 10 entries in specialist SHA256SUMS checked. Independent `lean_compile.log` byte-identical to specialist's `compile.log`.
- All six active theorem axiom audits contain only standard Lean axioms `propext`, `Classical.choice`, `Quot.sound` (or subsets); no sorryAx. Only `import Std`.
- Independent concrete witness tests in `lean_witness.lean`: two predicates over [0,1,2] hit 0 and 1 respectively. Both strict-sum avoidance and primary-peel extension are instantiated and proved using Lean kernel reduction/decide; compilation exit 0. The witness test is supplementary, not a change to the original theorem file.

## Statement review

The proofs are sound: list-count union bound, strict inequality implying an unhit element, and extension from a residual state to a point in its list of primary-coordinate choices. Repeated list entries are harmless for this counting logic, but an application using probability must establish the correct uniform counting measure. In particular, the theorem assumes each unaffected event is a function of the residual state alone and the affected-hit count sum is strictly below the fiber length for every residual state; it does not show those hypotheses from number theory. The arithmetic CRT isomorphism, reduced-order subgroup image sizes, exact rational-to-integer count derivation, membership in complete prime ledgers, and linkage to the reported 1100–1350 computations remain outside this Lean file. Therefore the audited six theorems are a genuine formal component, **not formalization of an actual bounded-order exclusion or of Erdős #203**.

Replay original: from outputs, `lean lean/CRTPrimaryPeel.lean`. Council witness example: `lean council/lean_witness.lean`. Logs and return codes are adjacent. No Git changes.
