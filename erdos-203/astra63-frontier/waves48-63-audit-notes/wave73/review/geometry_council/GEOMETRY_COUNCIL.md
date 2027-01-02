# Cofactor geometry council

## Scope and result

**PASS** the finite top-digit peeling argument and its exact projective extension; **HOLD** unrestricted coverage/theorem release. Candidate completeness here refers only to the regenerated 50M G1/G2 depth-2 census. Mixed-depth additions can increase the maximum valuations and restore multiplicities.

## A stronger valid peeling rule

Let a finite pool of primitive log congruences have moduli dividing their LCM $L$, and fix a prime $r\mid L$. Let $H$ be its members attaining $v_r(L)$, $n=|H|$, and $t$ the largest projective-normal multiplicity modulo $r$.

If $n<r$, or if $t<r$ and $n<r+t$, then $H$ is excluded from every inclusion-minimal cover using this pool.

Proof: in an uncovered residue class modulo $L/r$, the two top digits vary in $\mathbb F_r^2$. Congruences outside $H$ remain absent on that fiber; each compatible member of $H$ produces an affine line and each incompatible member contributes nothing. A parallel class of multiplicity $t<r$ produces $u\le t$ distinct lines, leaving $r(r-u)>0$ uncovered points. Every line outside that direction contributes precisely $r-u$ points outside those lines (or zero for a non-compatible congruence). Thus if fewer than $r$ members lie outside that direction, their total cannot cover the residual set. This proves the stated rule, including for every subset of $H$ as long as it contains at least one member at the maximum valuation: the full group of possible lines cannot cover, hence neither can the subset. Consequently any minimal-cover candidate containing such a member is impossible. Repeat after simultaneous deletions with the newly computed maximal valuations.

The original $n=r$ nonparallel rule is included: then $1\le t<r$ guarantees $n<r+t$. The strengthened test only needs direction counts, not intercept choices.

## Counterexample to a generic Jamison/Brouwer–Schrijver diagnostic

A pencil through the origin has the $r+1$ lines $x=0$ and $y=ax$, $a\in\mathbb F_r$. They cover the entire plane. Their maximum direction multiplicity is one, and $r+1<2r-1$ for all primes $r\ge3$. Thus the conjunction $n<2r-1$, $t<r$ is **not** an elimination theorem. The Wave73 diagnostic groups must remain candidates for geometric study, not certified peelable groups. The stronger rule above permits this pencil, meeting its threshold $n=r+t$.

## Independent finite computation

Run the sibling pinned Wave72 census generator, which independently computes primitive joint orders and G1/G2 records. Feed its standard output to `projective_multiplicity.py`. On the regenerated 75,249 records, the newly strengthened rule gives:

| q | Input | Wave73 exact-rule survivors | Stronger-rule survivors | Rounds | floor(1e9 charge) |
|---:|---:|---:|---:|---:|---:|
| 5 | 48,510 | 7,202 | 7,168 | 3 | 473490497 |
| 7 | 17,536 | 1,774 | 1,749 | 3 | 345825043 |
| 11 | 4,407 | 142 | 142 | 7 | 65609629 |
| 13 | 2,682 | 0 | 0 | 7 | 0 |
| 17 | 1,263 | 0 | 0 | 4 | 0 |
| 19 | 851 | 0 | 0 | 3 | 0 |

Each integer floor is certified by summing termwise interval bounds at scale $10^{18}$, then confirming the lower and upper sums have the same floor at scale $10^9$. Elimination of every candidate for q=13,17,19 remains a finite-pool result only. A positive survivor count does not imply that the survivors make any actual cover.

## Independent toy tests

`test_projective_multiplicity.py` exhaustively enumerates all distinct affine-line subsets for r=2 and r=3, checking every subset ruled out by the criterion (19 and 673 respectively); it also samples 3,000 subsets each for r=5,7,11 and checks 2,477/2,217/1,995 applicable subsets. The explicit pencil counterexample is verified at r=3,5,7,11.

## Mixed-depth applicability

The same top-digit proof applies to a full finite covering family of any q-depth, using the actual primitive normals at the currently peeled prime r. However, a proof on a projected or restricted escape set requires establishing that all relevant top-digit points remain in that escape set. In particular when r=q and the escape condition itself depends on the varied q-adic digits, the full-plane argument alone cannot certify elimination for a formulation which covers only that escape set. Additional depth-1 and depth-0 primes can restore maximal valuation multiplicities; a peeling result for a smaller pool cannot be reused as obstruction for a larger pool. Retain HOLD for Issue #4 and PR #2 until the full support/global lift is certified.
