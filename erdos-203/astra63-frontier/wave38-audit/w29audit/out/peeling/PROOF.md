# Maximal prime-depth affine-line peeling

**Scope**: finite pure periodic covering model, or an explicitly specified hybrid with all algebraic cells constant on the fibre under examination. This is an offset-independent finite-pool pruning theorem, not a proof that an unrestricted pure cover is impossible and not a solution of Erdős #203.

**Relation to existing work.** The elementary $N<q$ digit-layer peel already appears in the pinned repository’s `lean/ReversePeeling.lean` and `lean/PrimePowerPeeling.lean`, with sharpness at q parallel graphs. The useful addition here is the direction-multiplicity criterion, q+1 affine-line classification, and a precise activation-feasibility extension. This is not claimed as new mathematics in the literature.

Let the rows be cosets $C_p$ of the kernel of the surjective homomorphism
from $\mathbb Z^2$ to $H_p=\langle2,3\rangle\pmod p$, of order $e_p$. Rows with target not in $H_p$ are empty and can be discarded. The remaining row induces primitive affine linear congruences separately on each primary component of the exponent group $(\mathbb Z/L\mathbb Z)^2$, $L=\operatorname{lcm}_p e_p$.

## The maximal-depth fibre

Take a prime q dividing L, $M=\max_p v_q(e_p)>0$. Let T be all rows with $v_q(e_p)=M$, and R all others. Fix the exponent pair on every non-q primary coordinate, and fix both q-coordinates modulo $q^{M-1}$. The q-primary fibre consists of q² possible lifts
$(k,l)=(k_0,l_0)+q^{M-1}(x,y)$, $(x,y)\in\mathbb F_q^2$, with the other primary coordinates fixed by CRT.

Every row R is either absent on the entire fibre or contains it. Each T row is either absent (inconsistent fixed lower components) or has one primitive affine linear equation defining an affine line of q points. This is because the $q^M$-primary projection of the homomorphism is onto, so at least one of the two log coefficients is a unit mod q. Its direction is independent of the target and of the fibre.

Consequently, if the whole family covers, but R does not cover the fibre, the active T rows must cover its full affine plane. In an irredundant cover a private point of any T row ensures such a fibre exists: otherwise R alone covers and every T row would be redundant. The stronger conclusion below does not need irredundancy: if no entire affine plane can be covered by any subset of the abstract line family T, then R itself covers everywhere.

## Exact combinatorial obstruction and q+1 classification

Write $N=|T|$, and $n_d$ for the number of T rows of each mod-q direction, counting even repeated rows.

* $N<q$ cannot cover q² points since each active row has q points.
* If $\max_d n_d<q$, then for any direction d at least one of its q affine parallel lines is missing from the active family. This missing line needs q transverse intersections; every transverse line contributes at most one. Hence $N-n_d\ge q$ for every direction d. This uses only global counts; choose the largest n_d for the strongest obstruction.

If N=q, covering requires q disjoint lines, all parallel and distinct. If N=q+1 and no q distinct parallel lines cover, then all active lines must be distinct and have distinct directions. Indeed if only q active lines can cover they are parallel by the first case. Otherwise q+1 active distinct lines remain. If a direction occurs m with $2\le m<q$, a missing parallel line cannot be covered, since only $q+1-m<q$ transverse lines remain. If $m\ge q$ but fewer than q distinct parallel lines, a missing line likewise cannot be filled by at most one transverse line (q≥2). Thus all q+1 lines have distinct directions, necessarily all directions of $\mathbb F_q^2$. List them arbitrarily. The first contributes q points and every subsequent line intersects a previous one, so contributes at most q−1. Their total union size is at most $q+q(q-1)=q^2$. Equality forces every added line to intersect the preceding union in exactly one point. After two intersect at a unique point c, each subsequent line must meet both earlier lines at c, hence all lines are concurrent. Conversely the q+1 lines through c cover the plane. This proof works for q=2 as well (a pencil or a parallel pair).

If $N=q+c$ and there is no direction with q rows, a necessary count condition is $\max_d n_d\le c$. This is only a necessary condition, not sufficient. An offset-independent peel can delete T when either $N<q$ or ($\max_d n_d<q$ and $N-\max_d n_d<q$), without changing existence of a cover. Recompute q depths after every deletion. If all rows peel away, no cover exists on that finite row pool. If a row pool has no prescribed offsets (target free for every prime), failure to peel does not establish feasibility.

## Additional activation condition

For actual fixed targets, each T row is active on the examined fibre exactly when its fixed primary congruences are met: at r≠q its full r-primary projection, and at q its modulo $q^{M-1}$ projection. Thus these are affine conditions on the space indexing fibres. If N=q or N=q+1 without a parallel block, the full T family must be active simultaneously on any fibre not already hit by R. One can intersect these prior-coordinate congruences via elementary modular row elimination (Smith normal form works after common moduli are chosen). If this intersection is empty, R alone covers. More generally for each candidate subfamily of q or q+1, infeasible joint activation excludes its line cover. Pairwise activation consistency does not imply joint activation consistency: over $\mathbb F_q$, $x=0$, $y=0$, $x+y=1$ have every pair consistent, but no common point.

This cannot be upgraded to a uniform arithmetic obstruction just by assuming one shared m. For arbitrary distinct primes p, at a chosen exponent pair choose target $t_p=2^k3^l$ (in $H_p$). The common m solving $mt_p\equiv-1\pmod p$ for all p exists by CRT, so all rows can activate even simultaneously. Restricting the *full cover* rather than a local fibre is the nontrivial issue. For fixed known offsets or additional restrictions (e.g. m a perfect power), joint consistency may furnish additional necessary tests, but those must be checked explicitly.

## Hybrid exception

For a specified algebraic cell, e.g. the residue condition $q_0\mathbb Z^2$ arising from a q0-th power or an affine mod-4 Aurifeuillean cell, the peel remains valid only if that condition is constant throughout the maximal-depth q fibre, or the cell is included as another separately analyzed set on that fibre. If the algebraic cell depends only on q-primary coordinates modulo $q^h$ with $h<M$, or is independent of q, it is constant and may be included in R. If $h\ge M$, the cell can remove individual points/lines or more complex subsets of the fibre; the pure plane classification cannot be assumed. In particular, a punctured q-fibre at depth 1 must be separately handled. The local theorem does not address prime/composite values not explainable by a finite cover.

## Reproduction

`python3 -B -O verify_affine_peeling.py` exhaustively enumerates all distinct line subsets of sizes 0..q+1 at q=2,3,5, checks the classification, and tests deterministic random near-threshold subsets for q=7. Repeated rows are irrelevant to union coverage and cannot strengthen these necessary count conditions.

## Finite arithmetic pilot

`python3 -B -O pilot_finite_pool.py --pmax 200000` and the same command with `--pmax 1000000` enumerate p>3 via an exact smallest-prime-factor sieve; factor p−1 and reduce it by prime factors while both powers remain 1. Verify minimal joint orders by modular exponentiation. Keep index at most 2. This certifies the *prime-capped* row pool, not an order-capped family with an unproved p tail. Batch deletions use the hereditary obstruction and are repeated to a fixed point.

| p cap | genuine rows | ordinary remaining | direction-aware remaining |
|---:|---:|---:|---:|
|200,000|16,294|3,833|3,830|
|1,000,000|70,959|15,885|15,649|

At 200k, q=3 depth 7 has N=3, direction multiplicities 2 and 1, so three rows can be removed beyond the ordinary count rule. At 1M, three direction-only groups have (q,N,max multiplicity)=(3,3,2),(239,240,4),(233,234,5); after overlaps and cascading pruning the core shrinks by 236 rows. JSON logs record complete remaining prime IDs and each direction-only class. This is a useful exact finite preprocessing gain, but the nonempty core and the arbitrary p tail both remain. It does not numerically modify the current global MB ledger.
