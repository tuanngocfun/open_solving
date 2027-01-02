# Wave 99 council: overlap and width extensions

**Verdict: scoped RELEASE for the mathematical inequality and finite arithmetic; HOLD the full receipt contract, PR #2, and Issues #3–4.**

Independent reasoning confirms the running-intersection proof. Given a point-active set $A$, each active prime occurs on a nonempty connected subtree. The sum of bag cardinalities less the sum of separator cardinalities is therefore $|A|$. Subtracting the count of nonempty bags and adding the count of nonempty separators replaces $|A|$ by $|A|-c_A$, where $c_A$ is the number of components of the active forest. Since $c_A\ge1$ for nonempty $A$, the junction-tree redundancy is bounded by $|A|-1$, with equality exactly iff $c_A=1$. This applies to arbitrary width or a forest under RIP, but not arbitrary cyclic hypergraphs.

Rechecked the peer JSON arithmetic for $n=400$: $H=538,519$; strict exclusion requires lower redundancy greater than $138,119$, respectively. The exact width-one stars centered at 5 yield 64 and 57, width-two fans $\{5,7\}$ yield 88 and 78, and the best of four tested width-three extensions yield 98 and 89. The improvements against the independent like-for-like star are 37.5% and 36.84% at width two, rather than the 42–44% comparisons to the weaker historical baselines 62/54. Width three gaps are 40 and 30. Neither target period is excluded. A maximum-upper witness is not necessarily a maximum true-union witness.

## New alternative: conditional pairing of leaves

Fix the center residues and union $U$ of their bins. For every remaining prime $p$, put $m_p=\max_r |A_{p,r}\setminus U|$. A disjoint pair $p,q$ reduces the conditional union upper bound by the nonnegative weight
$$
w_{pq}=m_p+m_q-\max_{r,s}|(A_{p,r}\cup A_{q,s})\setminus U|.
$$
For any matching $M$ of remaining primes, the union is at most
$$
|U|+\sum_p m_p-\sum_{pq\in M}w_{pq}.
$$
This follows from a union bound across independent singleton/pair groups and exact pair maximization. Consequently the matching can be chosen separately for **each** center assignment; maximize its total weight to obtain a valid conditional upper bound, then maximize the conditional upper over all center assignments. Each group bag has center plus one or two leaves; with two centers the width is at most three. This skips the much larger third-center domain but is not guaranteed stronger than ordinary width-three fans.

Exact subset-DP maximum matching among the first 12 leaves for every center assignment produced finite lower costs 94 and 83, gaps 44 and 36, on the same canonical $n=400$ sample and complete prime pools. All other leaves contribute their singleton maxima. This is an independent additional pilot, not globally optimized grouping and not a new period exclusion.

## Priorities
1. Canonical exact receipt equality, checks of complete pool, exact separator/witness metadata, and actual provenance before treating any release chain as a scientific certificate.
2. Width-three adaptive conditional upper bounds as inexpensive improvements to a fixed two-center fan; compare exact cost, full-window gap, and timing on the same point list.
3. Only after those, explore larger center sets and disjoint pair/triple groups (conditional set-packing; complexity grows quickly) or combine conditional bounds with compact SAT/CEGAR.
4. Keep large periods and general H3/all-k obligations explicitly open. No statistical inference from these windows to the entire problem.

The peer receipt checker still accepts inconsistent metadata in fields such as H-minus-n, witness, separators, unknown keys and numeric aliases. Recomputing the mathematical bound is important but insufficient for exact typed receipt verification.

### Adaptive choice of third center

For a fixed assignment of the first two centers $C=\{5,7\}$, evaluate the conditional maximum upper bound $M_{q}$r_C$$ after promoting each candidate third center $q$ in $\{11,13,17,19\}$. Every one is independently an upper bound given $r_C$; take the minimum of these bounds and then maximize over $r_C$. This is valid because the minimum is taken **before** maximizing the common center assignment (the selected decomposition can depend on that assignment), and is at least as tight as the best fixed choice, by max-min ≤ min-max. Pair-group bound may also enter the same pointwise minimum.

The exact pilot gave upper bounds 438 and 429, respectively, hence redundancy lower bounds **100 and 90** and gaps **38 and 29**. The pair-group bound did not improve the maximum of the adaptive third-center comparison on these two samples, although it remains separately valid. These numbers modestly improve the best tested fixed width-three results 98 and 89. Still no exclusion.

Replay: `python3 -B council_tree_pairs.py` alongside the complete-pool mask builder `large_jtree_independent.py`. Output `council_tree_pairs.json`.
