# Forest-overlap certificate — independent mathematical peer

**SCOPED PASS (lemma, not new exclusion).** Let S be a nonempty finite selected point set, n=|S|, and let A_p be the actual coverage bin of the chosen residue (or the empty bin). For h_p=max_r |B_{p,r}| define H=Σ h_p, D=Σ(h_p−|A_p|), and R=Σ |A_p|−|∪A_p|. Then

```
D ≥ 0, R ≥ 0, |∪A_p| = H−D−R.
```

For any fixed simple forest F on the prime labels, define C_F=Σ_{pq∈F}|A_p∩A_q|. A point v belonging to exactly k selected sets contributes max(0,k−1) to R and exactly |E(F[T_v])| to C_F, where T_v is its set of k covering labels. An induced subgraph of a forest is acyclic, hence has at most max(0,k−1) edges. Summing gives C_F≤R. Consequently a full selected-set cover requires D+C_F≤H−n **for every forest**; an independently verified lower bound D+C_F>H−n on all residue choices for any one forest suffices to exclude the finite instance. Equality is not sufficient to exclude.

The forest restriction is sharp for a universal guarantee over arbitrary set systems. For a graph containing a simple cycle, let one point belong exactly to the labels of that cycle; the induced subgraph has at least k edges while redundancy is k−1. For example, three pairwise intersections all contain the same point, so summing 3 exceeds redundancy 2. A cyclic graph may still satisfy the bound for a particular incidence system; it is not universally justified.

## Exact independent check

`python -BO overlap_peer.py` enumerated all 1,099 simple labelled graphs on 1–5 vertices and all 33,866 possible point membership patterns across those graphs. The 339 forests satisfied the bound in every case; each of the 760 cyclic graphs had at least one violating membership pattern. This checks the structural distinction rather than assuming pairwise overlap sums are exact.

For the existing L=36 nine-point example, the two residue rows for p=5 and p=7 in the verified CNF report yield h5=3 and h7=2. Enumeration of all 35 choices including empty bins proves

```
min [(3−|A5|)+(2−|A7|)+|A5∩A7|] = 1.
```

The single-edge forest {(5,7)} thus gives a union upper bound 9−1=8, using capacity one each for p=13,19,37,73. This is a short exact coupled certificate for that example, not an additional frontier exclusion: L36's joint density 11/18 already excludes its full period.

## Prospective coupled solver route

For each prime let the domain contain all represented residue bins plus the empty choice. For a **fixed forest**, minimize D+C_F exactly by tree dynamic programming. With unary cost d_p(r)=h_p−|B_{p,r}|, edge cost c_pq(r,t)=|B_{p,r}∩B_{q,t}|, root each tree and define

```
m_p(r) = d_p(r) + Σ_{q child of p} min_t [c_pq(r,t)+m_q(t)].
```

Minimize each root over its domain and sum the minima across components. Integer minima and independently regenerated bitsets suffice for a simple replayable certificate; time is polynomial in the sum of edge-domain products (plus bitset intersection costs). If the minimum exceeds H−n, a complete pool and exact incidence certification exclude the entire finite-period cover. Otherwise the method is inconclusive, not evidence of a cover. Distinct forests can give different bounds; optimize the forest only as an exploratory selection and re-verify the chosen forest and its complete dynamic-programming table.

Alternatively, a Boolean/integer model with at-most-one residue indicator x and coupled y=x_p,r*x_q,t can add the necessary inequality

```
Σ_{p,r} |B_p,r| x_p,r − Σ_{pq∈F,r,t} |B_p,r∩B_q,t| y_pq,r,t ≥ n.
```

Binary y must satisfy all three conjunction inequalities; do not substitute uncontrolled fractional y. Such cuts are necessary, not sufficient for coverage. A useful exact separation oracle for a fixed integral selection is the maximum-weight forest with pair weights |A_p∩A_q|; every such forest is a valid cut. Avoid a sum over arbitrary cycles or treating a relaxed assignment as a proof.

At L=55440 and 65520, H−n is at least (3013/18480)n and (424/4095)n, respectively (and integral ceiling strengthens it). One forced shared point alone generally cannot clear this positive burden. There is no large-period solver or proof of such a strict bound in the present peer work. Maintain 160/557, no Batch 1B release, PR #2 HOLD; Issue #3/#4 OPEN. No change to incoming source.
