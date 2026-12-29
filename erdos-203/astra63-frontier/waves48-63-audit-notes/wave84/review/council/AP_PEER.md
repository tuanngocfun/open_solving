# Independent council: delayed-tilt AP theorem

**PASS, strictly scoped.** A new dense-vector checker (not importing the specialist or source validator) reconstructs every eligible output-label subset and every mandatory row independently from the W83 shards. Actual run at pinned W83 checkout under optimized Python, exit 0: 1,016 configurations, 1,012 exclusions, 8,009 integer terms, four constructive families. Exclusions by number of active additions: 4, 88, 920. Exact distribution of absolute residual unit coefficient: 1 (664), 2 (45), 7 (5), 8 (24), 9 (235), 10 (39). Supplemental checks: 22,264 delayed-unit tests with two distinct arbitrary input-lift samples and 136 explicit complete cover constructions (including all nonzero slope digits at q=23, r=2). These are not exhaustive over arbitrary inputs; the following integer identity is the universal proof.

## Scope and proof

Take a prime q>=23, depth r>=2, and m congruent to -1 modulo q but not modulo q^r. Retain all AP projection labels A=B=[-5,5], C=[k-9,9-k], D=[-k,k], k=1..4, add at most two new distinct projected output labels, keep each C/D label singleton separately in its family. For q>=23 the possible signed sums and differences in [-10,10] are injective mod q. Output additions outside these residues cannot affect any input pair. The original combined C+D size is 20, hence 22 relevant possible additions and 254 relevant subsets per k (1+22+231). The checked certificate shards exhaust all 4*254=1016; inactive-label removal cannot create a false positive.

For every C-only projected pair (a,b), a putative full cover necessarily satisfies A_a+B_b-C_(a+b)=0 modulo q^r. For every D-only pair, it necessarily satisfies A_a+m B_b-D_(a-b)=0 modulo q^r. Let c_i be the signed integer coefficients of a certificate on mandatory pairs. The independently checked dense coefficient sum at m=-1 is the zero **integer** vector. Hence the same combination of actual lift equations gives

    (m+1) U = 0 mod q^r,   U = sum over D-only rows i of c_i B_(b_i).

The independently computed residue of U modulo q is the signed nonzero unit -rhs, with absolute magnitude in {1,2,7,8,9,10}. It is coprime to q and therefore invertible in Z/q^r. Thus the full combination forces m=-1 mod q^r. This is incompatible with any nontrivial tilt, even if the first nonzero q-adic digit is delayed to depth r-1. No division by m+1 is used; only a unit is cancelled. This proves all 1,012 exclusions for arbitrary depth, not merely the formerly studied first-digit cases.

The impossibility applies also to arbitrary multiplicities in the input projections A/B, provided each is nonempty for every original projected label and there are no added constraints that change the retained output labels: choose any representative in each required input residue. A full cover restricts to this singleton selection and still satisfies all mandatory congruences. This does **not** imply constructive feasibility for every multiplied input set, nor permit output multiplicities (the proof needs the same C/D lift at every occurrence).

For the four remaining cases, k=1 and both extra labels C: (-10,-9),(-10,9),(-9,10),(9,10). Choose integer input sets A=B=[-5,5], C=[-8,8] with the designated two additions, and D equal to a+m b for the three pairs whose sums are absent from C. Their D projections are exactly -1,0,1, so they are distinct, and all 121 pairs are covered. Construction works for every depth and any m congruent to -1 modulo q. Thus for nontrivial tilt the number of feasible **projected label-family and slope choices**, not lift assignments, is 4*(q^(r-1)-1); no zero/one-addition choice. For exactly m=-1 modulo q^r the base integer cover works, so this case is correctly excluded from the count.

No inference to replacing labels, additional directions, unrestricted output multiplicity, actual-prime offset assignment, or global CRT. Keep Issue #4 OPEN and PR HOLD.

## Reproduce

From the council directory, with CHECKOUT a separate clean checkout of pinned W83:

    python3 -B -O ap_delayed_council.py --repo CHECKOUT --out /tmp/ap_delayed_council.json

The generated JSON matches the published output deterministically.
