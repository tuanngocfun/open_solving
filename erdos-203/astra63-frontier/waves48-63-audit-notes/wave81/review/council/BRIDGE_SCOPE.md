# Council comparison: local cover versus bridge and global realizability

**Scoped PASS. Global verdict remains HOLD.**

Two independently checked constructions must not be conflated.

| Model | Input shape | Output size | Slope and modulus | What has been proved |
|---|---|---:|---|---|
| Remaining generic balanced local stratum | A=±1..4, B=[−5,5] | 13+4=17 | exactly −1, modulo any N≥17 | Integer pairwise cover, no splitting condition, rank-three/nonzero v2 at every proper prime |
| AP k=1 augmentation | A=B=[−5,5] | 19+3=22 | any m≡−1 modulo q, modulo q^r, q≥19 | Two extra distinct C labels suffice for arbitrary slope digits and depth, with all baseline singleton projections retained |

## Why the first is an obstruction to the research strategy

The integer identity is verified on every one of 8×11=88 pairs. If a+b is not in the displayed C, the omitted sum is ±5,±7,±9, and the corresponding difference is one of ±1,±3 in D. Each set's diameter is ≤16. Reduction therefore yields the same cardinalities over every admissible prime and its powers at exact slope −1. Unlike a consistent truncated moment system, these are actual local sets. Nonzero second moment 60 and the maximal-minor gcd 2³·11²·13² confirm the precise rank-three model at every q>13. Increasing the moment weight cannot eliminate a genuine solution to those same local constraints: the next test has to impose a condition not implied by the local covering identity.

For arbitrary m≡−1 modulo q but m≠−1 modulo q², this particular integer witness is not automatically valid: a−b becomes a−b+qtb and may no longer agree with a single lifted D label across pairs. It would be incorrect to claim arbitrary-digit lifting for the balanced 17-output stratum from the exact-slope example.

## Why the second narrows the AP bridge

For k=1 the second construction includes every integer sum except −10 and −9; only three input pairs need D, and their a+mb values have distinct projected labels {0,−1,1}. Choosing these values as D works for arbitrary m≡−1 modulo q^r at *the residue level modulo q* (no condition on higher digits), preserving the retained output projections. This gives 22 output slots, not a balanced 17-slot cover. The finite q=19,k=1 one-new-residue obstruction with nonzero first slope digit proves sharpness of +2 in that narrow model. No claim of universal minimum for q>19, duplicate slots, different A/B lifts, or unrestricted replacement follows. The shared exact solver's 15,564-case census is evidence for precisely the stated family and eight (q,k) combinations, not a universal classification.

## What remains outside both constructions

Neither construction assigns the output labels to admissible genuine primes, proves enough multiplicity/capacity for those labels, or enforces consistency of simultaneous local projections over all components of the original CRT covering problem. The two examples use different input shapes and output budgets; they are not two proofs of the same arithmetic event, and one cannot transfer the other's lifting conclusion without a new proof. A local cover does not contradict Erdős #203.

Priority: (1) isolate genuine-prime support and multiplicity/CRT requirements for the surviving balanced family; (2) classify permissible slope digit constraints under fixed projections versus arbitrary replacement, retaining the +2 AP witness as a positive test; (3) certify finite-prime specialization for the six additional generic exclusions. Treat global bridge B1–B5 and historical finite coverage/provenance independently. Keep PR #2 draft and Issues #3/#4 open.
