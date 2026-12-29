# Independent council check: M6 width-64 primitive bound

**PASS as a necessary bound in the stated q=13 primitive cofactor/mass relaxation, not as a realizability theorem.**

The independent script `m6_peer.py` directly reads the pinned width-1024 capacity TSV and examines all 8192 choices for the 13 admitted low slots (2, 42, 47, 60, 72, 77, 78, 82, 100, 102, 104, 108, 114). Every cap there equals 1; all remaining low slots below cutoff 123 are excluded by the inherited caps. Unlike the original extension's subset-growing enumeration, this peer version explicitly enumerates all subsets of eligible penalty atoms and tests every subcollection with exact rational arithmetic.

At cutoff C=123, per-slot mass above cutoff is at most 1/C, and for a slot divisible by d the mass is at most the reciprocal of the first multiple of d at or above C. Hence h(d)=1/C−1/ceil_mult(C,d) is nonnegative. A candidate low distribution containing largest low power d=p^a forces at least p entries divisible by d under the inherited global maximal cofactor-power multiplicity law (the global maximal power is a multiple of d). If n of those entries are low, at least max(0,p−n) must be tail. For every selected set of distinct-prime powers, exact checks h(lcm(J))≥sum(h(d), d∈J) on every nonempty J allow their penalties to be summed without double debit. Taking the maximal safe penalty and then the maximal discounted low offset is therefore a conservative upper bound on achievable mass.

Independent exact result:
- maximizing low slots: (2,42,60,72,78,82,100,104);
- tail penalty: 18181/2798250;
- maximum offset: 8855759/16789500;
- positive mass deficit at K=1411: 16741/16789500.

Consequently K≥1412 for the stated relaxation. This does not establish existence at K=1412 (nor sharpness in that relaxation), actual compatible prime labels, unrestricted projection/global CRT constraints, or exclusion of all possible covers. The result uses the pinned table, not a newly certified full table; the first three low caps and excluded k<59 rows are inherited assumptions. No basis for closing issue #4 or merging PR #2.

Replay: `ERDOS_REPO_DIR=<pinned-checkout> python -B m6_peer.py`; exit 0.
