# Independent projected commander AMO — scoped PASS, prospective engineering only

For a per-prime list of r primary residue variables, partition into consecutive groups of at most B. For each non-singleton group create fresh commander c; impose pairwise AMO on children and one implication child => c per child. Carry singleton groups unchanged. Repeat over commanders, and add pairwise AMO at the final root (no extra root flag). Allocate all auxiliary IDs deterministically after the primary range, independently for each prime.

**Projection proof:** If two distinct leaves are true, propagation through child-implies-parent edges makes the two distinct immediate branches under their first common ancestor true, violating that ancestor’s local pairwise AMO. Thus any satisfying extension enforces primary AMO. Conversely, for a primary assignment with zero or one true leaf, assign every commander the OR of descendant leaves. Each child implication and sibling AMO is satisfied. Therefore existential projection is exactly the original AMO, including all-false leaves (no at-least-one requirement). This proves equivalence of the formula family, not a proof for a particular L or a solver benchmark.

For current level length r>B, let q,r0=divmod(r,B). New auxiliary count q+1 if r0>=2, otherwise q. Clause increment q*(B*(B-1)/2+B), plus r0*(r0-1)/2+r0 if r0>=2. Continue with level length q+1 if r0>0 else q. At root add r*(r-1)/2 clauses. The construction is linear for fixed B. Full B-ary trees have approximately (r-1)/(B-1)-1 auxiliary internal flags (excluding root), with singleton carry reducing unnecessary flags. The independent executable checked actual generated counts against the recurrence for each B in {2,3,4,5,6,8} and all r=0,...,512: 3,078 exact matches.

A separate truth-table oracle exhaustively enumerated all primary assignments for each r=0,...,8 and **all** auxiliary extensions for the six commander sizes and binary-code AMO. Total 3,577 primary assignments (511 per encoding); 34,317 combined assignments (exact individual counts in log). For commander4 alone, 511 primaries and 1,887 combined assignments; every existential projection matches primary AMO. Binary-code variant assigns each primary an injective bit pattern, requiring each bit via implication. Two true primaries disagree on at least one bit; any zero/one-true assignment extends to the required code. It also passed the exhaustive test. Binary is lower-variable, but its O(r log r) clause count leaves less room under the 200k total clause cap.

## Exact input-size forecasts

All 55/56 eligible primes were independently reconstructed by exact GCD and full trial factorization; product residue bins were counted independently of W97 inverse code. Use same deterministic sample generator/seed 2026097. These are **sample sets**, not recovered 400- or 500-point CEGAR traces. The independent W97 rerun reached only 144/145 points. Also reconstructed its full actual terminal point sets and tested hypothetical seeded extensions to 400/500 in the JSON log; those extensions were **never solved**.

Table entries are total variables / initial clauses (including one positive coverage clause per point).

| L | points | pairwise | Sinz sequential | commander 3 | commander 4 | commander 8 | binary code |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 55440 | 400 | 11165 / 1667868 | 22275 / 33675 | 16730 / 33614 | 14885 / 37232 | 12759 / 56740 | 11575 / 96654 |
| 55440 | 500 | 13089 / 2384843 | 26123 / 39547 | 19606 / 39484 | 17449 / 43751 | 14954 / 66776 | 13502 / 114713 |
| 65520 | 400 | 11068 / 1613737 | 22080 / 33380 | 16583 / 33317 | 14754 / 36900 | 12653 / 56212 | 11486 / 95308 |
| 65520 | 500 | 12850 / 2277204 | 25644 / 38826 | 19245 / 38761 | 17127 / 42941 | 14680 / 65524 | 13269 / 111540 |

At the actual 144/145-point trace terminal, commander4 sizes are 6899/17050 and 6977/17233, while pairwise totals already exceed 300k clauses. For hypothetical 500-point extensions to those exact trace point sets, commander4 sizes are 17447/43746 and 17174/43062. Thus commander4 is a sensible balanced choice to test *without increasing* W97's 20k variable / 200k clause caps. Commander3 is lower clause but very near the variable cap at 500; commander8 or binary give more variable headroom at higher clause cost. None of these input-size counts bounds learned clauses or proof steps. Solver performance and proof production remain untested, and larger point sets may still cross caps.

**Next recommendation:** version and authenticate the linear encoding (prime pool, complete ordered points, exact primary/aux mapping and clauses), use pairwise on small exact controls, and compare commander3/4/8 and binary on the same trace prefix and hardware/time budget. Keep CP-SAT-native AMO exploration separate from proof-specific CNF generation. Do not infer UNSAT from sizing. W97/issue statuses unchanged; 160/557 remains, no new period excluded.

Replay: `python -BO commander.py` from the review directory (reads the two retained CEGAR JSONL files alongside it). No new large solver runs or repository-source modifications.
