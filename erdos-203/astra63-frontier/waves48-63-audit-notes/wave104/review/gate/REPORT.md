# Wave 104 Track 8 independent mathematical receipt audit

**HOLD for a reusable/publishable Top-K certificate gate; scoped finite arithmetic PASS.**

## Independent positive check

`python3 -BO independent_gate.py` builds fresh integer point values and direct set/count oracles without importing the verifier's implementation. It exhaustively enumerates all center residues and all K-subsets of a small candidate pool, then checks both universal and ranked-prefix bounds on rectangles 1..5 by 1..5 and four center/base/external configurations. **850/850** exact receipts match, including K=0, K=pool-size, empty center list, and the margin and strict-inequality metadata. These support the formula for the supplied finite prime lists, not their completeness.

## Witness vs proof

A single center tuple plus one alternative list can establish only a lower bound on the maximum of the residual upper-bound expression. It cannot demonstrate an upper bound on the expression. The root's additional examples show witness mode returns PASS for unproven upper bounds/strict labels and accepts an unbound empty prime pool. Independently, witness mode also rejects a *true* universal result:

- Grid 2x4 (8 points), C={5,7}, base={5,7,11}, candidate pool={13,17,19,23,29}, K=1.
- Exact enumeration gives both global universal and ranked-prefix bound **7**.
- At center residues (1,2), |U| + base leaf residual = 5. Whole-grid ranked prefix q=13 contributes 1; q=17 contributes 2. Hence the local two totals are 6 and 7.
- Witness-mode receipt with true declared global B_topK=7 exits 1, W104_GATE_ERR_PREFIX_SCOPE_INFLATION, because local alternative 2>prefix 1. Full-mode receipt for the exact same lists and global B exits 0.
- Crucially, a local improvement to an individual prefix residual is not a contradiction to a declared *global* upper bound; even global prefix and universal maxima can coincide. One may refute a claim of pointwise dominance with that witness, but only refute a global bound when the witness's computed total exceeds that bound.

The exact evidence is in independent_gate.json (including both real CLI outputs). The direct enumeration and both test modes are separate from the original package.

## Scope and binding requirements

Full mode checks exact arithmetic over lists supplied by the receipt; it does not establish that the base is all primes of a particular G(L), or that the candidate list exhaustively represents a range or a complete heavy census. The top-level label UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL does not itself pin any such inputs. For release, use a distinct scope label "over explicit finite list" unless verified provenance/complete reconstruction exists. Require a grid identifier/hash, verified complete base prime-power factorization, external range and independent candidate enumeration or complete heavy census with correct singleton allowance; include K and its independent mathematical premise in the result. Require labeled partial results never to promote a canonical period. Distinguish two entrypoint modes explicitly: witness observation/rejection, vs exact complete bound certificate; the former must not report a generic proof PASS.

Optional empty-center switch: the gate can compute a smaller expression maximum when empty center classes are omitted. For 1x1, C={5}, base={5,7,11}, K=0, all-residue maximum=2; nonempty-only maximum=1. This is not itself an unsound *cover exclusion* because replacing an unused center class by any nonempty class cannot reduce actual cover union, but it is an important scope distinction if reporting an exact expression maximum. Record the convention rather than conflate numerical expressions. See center_scope.py and center_scope.json.

No general K bound, no extra period exclusion, and no grounds for closing Issues #3/#4. Pure W102 dual checks are handled in the root's independent master and are not disputed here.
