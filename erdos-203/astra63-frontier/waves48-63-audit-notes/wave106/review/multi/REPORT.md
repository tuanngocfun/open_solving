# Independent W106 track 6 audit: scoped PASS, generic API guard needed

Reproduced the stock script with `python -B`. The independent stdlib implementation `independent.py` does not import the candidate. It independently checks deterministic trial division, exact minimal joint orders, and divides every exact GCD from L=1 through 1428 by all applicable prime powers. All residual cofactors are one (326 primes). It independently peels, computes quotient masks by powering actual residues, and sums every leaf separately (no grouping). All five exact fractions match on 5,005 states each. See independent.log and stock.json.

- Cap 1359 single pivot: 1102520570029/1142762100480.
- Cap 1360 single pivot: 19451372481469/19426955708160 (not strict).
- Cap 1360 dual: 48488057004557/48567389270400.
- Cap 1427 dual: 424845110725879/424964656116000, margin 119545390121/424964656116000.
- Cap 1428 dual: 425395209274879/424964656116000 (not strict). This failure is not a cover witness.

## Proof and assumptions
On the uniform finite period square, condition on x,y mod M=60. For an order e character, quotient fibers are given by raising 2^x 3^y to e/gcd(e,M); consistent classes have conditional mass gcd(e,M)/e. The centers have orders 4,6,10,12 dividing M and all their choices are enumerated, with empty choice conservative. CRT coordinates of pivots e23=11 and e239=119 are disjoint from each other and M (pairwise coprime) so the pivot events have exact conditional union mass 1-(10/11)(118/119). For each noncenter, nonpivot leaf, a pivot whose order is coprime to the leaf order is independent of both the leaf and every other pivot; consequently the leaf survives that subset of pivot events with the corresponding product of factors. Ignore overlap with noncoprime pivots for a valid upper bound. Union bound over all leaves after removing pivot union needs no mutual independence of leaves. Peeling is strict: for each current prime-power coordinate q, fixing all other coordinates, removed cosets can cover at most sum(1/q^v)<1; any full cover would induce a cover by the retained primes. Iterate until no strict peel available. Thus the named calculation validly excludes pure covers with joint orders <=1427, under the ordinary prime coset model only.

## Generic guard
The candidate eval_multi_pivot(cap,pivots,m) does not validate its own assumptions. Require distinct pivots present in residual, no center overlap, gcd(e_p,M)=1, pairwise gcd(e_p,e_q)=1 (unless an alternative independence proof is supplied), and center orders dividing M; reject unsupported M. Actual residual at cap1427 contains p31 order30, so calling it a pivot is allowed currently but conditional mass on quotient (0,0) for residue1 is 1, not the formula 1/30. This falsifies the unconditional derivation for arbitrary parameter choices, though not the two named pivots. Avoid generic certification via this API until guarded.

Prior repo cap35,000 is stronger; this is a local method advance only, not a canonical frontier extension or closure.
