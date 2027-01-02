# Independent Wave 67 local H3 review

**Verdict: PASS for the ten pinned local cases; HOLD for Issue #4 and PR #2.**
The Wave 67 corrected solver no longer incorrectly truncates A/B reciprocal moments, and its two dilation square classes and v2=0 branch cover the stated normalized problem. We did not rely on the submitted solver for the independent classification.

## Census

`check_residual_census.py` recomputes K0 and the centering determinant for all 511 triples in the Wave 66 pinned geometry TSV, checks the exact ten-element candidate set against the Wave 67 JSON, checks the six involved prime moduli by trial division, and verifies the centering hypotheses on the ten. This is not a proof that the underlying candidate census is complete for every arbitrary prime, tuple, or slope.

## Complete direct enumeration, seven small-q cases

`verify_small_geometry.cpp` enumerates all A sets with the prescribed size and sum zero in F_q, choosing one canonical representative per multiplicative dilation orbit; then enumerates every B with the required size and sum zero. For each pair, form the bipartite edge relation on s=x+y and t=x+my. A cover chooses C,D such that every edge touches C or D. Equivalently, for any C-complement U of size q-c, D contains the union of all neighborhoods of U. Enumerate every such U whose union has size <=d, checking sum U=0 (equivalent to sum C=0), and enumerate every size-d superset D of that union with sum D=0. Pruning is monotone in the union size. Expand under every nonzero dilation, deduplicate, and directly check all A×B points. No moment equation, supplied solver, or prime-factor certificate is used in this enumeration.

| (a,b,c,d) | q | m | A orbit reps | A/B pairs | Normalized covers |
|---|---:|---:|---:|---:|---:|
| (4,11,7,6) | 13 | 2 | 7 | 42 | 6 |
| (6,11,9,6) | 17 | 9 | 49 | 35,672 | 120 |
| (8,11,14,3) | 17 | 9 | 95 | 69,160 | 0 |
| (8,11,14,3) | 17 | 15 | 95 | 69,160 | 0 |
| (8,11,11,6) | 17 | 9 | 95 | 69,160 | 120 |
| (8,11,9,8) | 19 | 10 | 228 | 906,984 | 153 |
| (10,11,11,8) | 19 | 10 | 280 | 1,113,840 | 153 |

All 552 normalized covers are explicitly retained in `small_geometry.log` as four bitmasks (bit x denotes membership x). Every orbit size agrees with the supplied result; each supplied sample cover is the lexicographic minimum in the independently generated set. `check_geometry_relations.py` separately checks all points, sizes, sum-zero constraints, no duplicates, and v2 nonzero via elementary pair sums. It also checks a complement involution at slope 1/2: (A,B,C,D) maps to (-C^c,B,-A^c,-D) at slope 1-m. For x' in -C^c, y' in B, if x'+y' is not in -A^c, then -(x'+y') is in A and the original cover forces -(x'+(1-m)y') in D. Thus the new cover holds. The paired 120/120 and 153/153 sets correspond exactly; these are four parameter tuples but two complementary families under this dual operation.

## Three larger q cases: independent polynomial remainder proof

`check_large_q_remainders.py` computes the remainder of P_C(X+Y)P_D(X+mY) modulo P_A(X),P_B(Y) using ordinary signed elementary coefficients for **all four** monic polynomials, rather than a reciprocal-series system. A true cover with distinct A,B requires this remainder to vanish. Weight w assigns coefficient index j weight j. The homogeneous total degree c+d-w part of the remainder is a polynomial of weight w in coefficients, so each new active coefficient e_i,w occurs linearly; higher coefficients cannot affect this part. The script builds the coefficient matrix by evaluating one active coefficient at a time. Centered e_A1=e_B1=0 and the invertible w1 C/D submatrix force e_C1=e_D1=0.

Exact nullspaces at weights 2,3 have dimension one; all active matrices at weights >=4 have full column rank. Parameterize these two free vectors by t and s. Weight 4 consistency depends only on t², weight 5 on ts, and weight 6 on a linear combination of t³,s² (when earlier conditions hold). For q=73,m=33, the evaluations (t,s)=(1,0),(0,1),(1,1) first fail at weights (4,6,4), forcing t=s=0. For q=2111,m=357 and q=71,m=61, they fail at (6,6,5), so ts=0, then t³=0 or s²=0, again forcing t=s=0. All higher coefficients are uniquely zero, hence the monic polynomials are monomials, impossible for the required distinct sets. This method independently confirms all three larger exclusions and does not require taking square-class representatives.

Combining these with direct enumeration: 5 eliminated / 5 surviving, 552 normalized local covers, no v2=0 cover. This proves classification *only* for the ten listed residual candidates in the proper-diagonal sharp-grid model. It does not settle Erdős #203 or establish that the 511 pairs exhaust every bad prime and specialization. The issue remains open pending nonmaximal-prime certification and global mathematical coverage.

Commands (provide actual source paths for the pinned Wave 66 TSV and Wave 67 summary):
```sh
g++ -O3 -std=c++17 -Wall -Wextra verify_small_geometry.cpp -o /tmp/w67geom
/tmp/w67geom > small_geometry.log
python3 -B -O check_geometry_relations.py "$W67_SUMMARY_JSON"
python3 -B -O check_large_q_remainders.py
python3 -B -O check_residual_census.py "$W66_CENSUS_TSV" "$W67_SUMMARY_JSON"
```
