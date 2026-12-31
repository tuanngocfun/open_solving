# Junction-tree redundancy: arbitrary width, exact slack, and nested fans

**Scope:** finite covering windows, not an exclusion of either target period or a solution to Erdős #203.

For a fixed point, let $A$ be the set of primes whose selected residue bins contain that point. Let the bags $B_i$ cover the complete prime pool and form a forest satisfying running intersection (RIP), and for each edge $ij$ put $S_{ij}=B_i\cap B_j$. Define $R(X)=\max(0,|X|-1)$. Each active prime belongs to a connected subtree, so counting its vertices minus its edges gives one. Summing over primes yields
$$
\sum_i |A\cap B_i|-\sum_{ij}|A\cap S_{ij}|=|A|.
$$
Let `Gamma_A` contain the bag vertices meeting A and the tree edges whose separators meet A. This is a forest; for nonempty A its component count $c_A\ge1$. Therefore
$$
C_{JT}(A)=\sum_iR(A\cap B_i)-\sum_{ij}R(A\cap S_{ij})=|A|-c_A,
\qquad R(A)-C_{JT}(A)=c_A-1.
$$
For empty A both redundancies vanish. Equality for a nonempty active set holds exactly when its active bag/separator graph is connected. There is no restriction on width in this argument. Summing over the finite window gives the precise slack and the union-size upper bound. Arbitrary bag hypergraphs with cycles or non-RIP decompositions are not covered.

## Nested fan family

Choose a center set C. Each leaf p outside C has bag C union {p}; connect all bags by any tree (shared separator C), including the degenerate center-only case. If U denotes the union of selected center bins, the maximum over residue choices of the junction-tree upper bound is
$$
M_C=\max_{r_C}\left[|U|+\sum_{p\notin C}\max_r|A_{p,r}\setminus U|\right].
$$
It bounds the true maximum coverage, and redundancy-deficit lower bound is H−M_C. Adding another center q cannot raise M_C. For any fixed enlarged center assignment the increment |A_q minus U| is at most the previous independent maximum for q, while all other outside-bin maxima weakly decrease when U enlarges. Taking the maximum proves monotonicity. Equality is possible, so strict numerical improvement requires computation. Eventually the all-prime center computes exact maximum coverage at exponential cost.

Store residue bins as exact point masks (including an empty representative where available). Let $d_p$ be the compressed domain size, $n$ window points and $w$ machine word size. Direct enumeration costs on the order of $\prod_{p\in C}d_p\,(\sum_{p\notin C}d_p+|C|)\lceil n/w\rceil$ word operations and $O(\sum_p d_p\lceil n/w\rceil)$ mask storage. Prefer small-prime centers; restrict search to a documented shortlist and compare exact bounds. This is a width-|C| fan with bag size |C|+1. Neither a high finite redundancy lower bound nor a large shortlist implies an unbounded theorem.

The independent pilot script `tree_generalization.py` reuses the verified complete-pool factor/mask construction in `large_jtree_independent.py`, evaluating all triples extending {5,7} with one of the four other smallest primes. The JSON records all exact results rather than claiming globally optimal centers.

## Pilot result (n=400, complete prime pools)

| L | H−n | Width-2 {5,7} | Width-3 {5,7,11} | {5,7,13} | {5,7,17} | {5,7,19} | Remaining gap |
|---|---:|---:|---:|---:|---:|---:|---:|
| 55440 | 138 | 88 | 98 | 96 | 97 | 92 | 40 |
| 65520 | 119 | 78 | 87 | 84 | 89 | 83 | 30 |

All tested extensions satisfy the proven monotonicity. Best tested centers yield gains of 10 and 11 over the width-2 fan. **Neither strict exclusion gate passes.** These are pilot bounds over the same finite sample and complete prime pools, not new global exclusions.
