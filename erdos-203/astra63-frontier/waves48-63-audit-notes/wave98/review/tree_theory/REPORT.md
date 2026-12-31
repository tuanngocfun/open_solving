# W98 bounded extension: junction-tree union bounds

## A valid generalization (no new global exclusion)

For each prime p, choose a represented residue bin A_p or the empty set, as in the finite covering model. Let a tree of bags B cover all primes (ideally a running-intersection tree decomposition). Write U_B = union of A_p for p in B, and U_{B intersect C} for each edge separator. Then

$$
|\bigcup_p A_p|\le\sum_B|U_B|-\sum_{BC\in E}|U_{B\cap C}|.
$$

For each point x, mark exactly those bags whose union contains x, and mark tree edges whose separator union contains x. Every marked edge connects two marked vertices. The marked graph is a forest; its vertex count minus edge count is its component count, at least one if x belongs to the full union and zero otherwise. Summing over points proves the inequality; running intersection is not necessary for validity but is needed for consistency of the efficient DP. A tree with edge bags (and singleton separators) gives the existing forest bound by counting each vertex union once, and subtracting each edge's pair overlap. Triangle bags instead exactly account for triple duplicates, avoiding cyclic pair overcount.

Maximize the right-hand side over residue assignments using tree-decomposition DP: for separator assignment s at bag B, maximize its local union cardinality minus its parent separator cardinality plus each child's message over choices of all other primes in B. For a root omit parent subtraction. Running intersection guarantees compatibility of independent child assignments; certificate should regenerate every bag table and maximum exactly. The number of states per bag is the product of sizes of its prime domains; this is a tractable bounded-treewidth extension, not an efficient method for arbitrary large width.

For disjoint bags (separators empty) the bound simplifies to summing each bag's maximum union. This matches capacity for singleton bags and permits independent pair/triple exact maxima.

## Executed pilot

Run `python3 -B group_bound.py /path/to/w98/incoming > results.json`. Independently verifies exact prime factor product against direct GCD and trial division; direct modular powers generate bin masks. First 12 primes (all if fewer) are considered for disjoint pairs/triples; other prime capacities included without overlap. Enumerates every bag assignment and optimizes disjoint partitions by exact subset DP.

| Period, subset | H−n | Best pair partition penalty | Best triple partition penalty | Strict? |
| --- | ---: | ---: | ---: | --- |
| L36 nine points | 0 | 1 | 1 | yes, inherited local core |
| L55440 grid100 | 71 | 6 | 10 | no |
| L65520 grid100 | 69 | 5 | 10 | no |

Across the three runs 5,087,766 bag assignments examined. On L55440 grid100, 14 triples had strictly higher exact penalty than the strongest of their three spanning trees; on L65520, nine. In both, bag {5,7,13} had exact penalty 9 versus 7 from the strongest internal spanning tree; THIS IS A LOCAL IMPROVEMENT, not a claim to outperform the globally optimized W98 forest. L36 core has union upper bound 8 from either grouping.

Suggested next step: build width-two junction-tree decomposition by replacing chosen high-overlap two-edge paths in existing optimized forest with a triangle bag, retain remaining edge bags and appropriate single-prime separators. Exact union-separator DP retains the original forest bound or improves it when the removed pairwise terms are accounted for more tightly. Search bounded useful bags and compare exact penalty against H−n; independently verify running intersection, complete arithmetic and table identity before release. Neither large period is excluded and frontier remains 160/557.
