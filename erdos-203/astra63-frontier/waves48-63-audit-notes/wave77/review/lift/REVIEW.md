# Independent Wave 77 T04: scoped PASS; global HOLD

Original T04 ran with `python -B -O` against the pinned Wave 76 repository, exit 0. It reports 552 historical local covers, 43 dilation orbits, q13 singleton/extra results, q17/19 strictly relaxed lower bound 3 on the other 42 orbits (546 covers), and exact minima for four of ten sample representatives from the 245-cover ledger. This is a finite fixed-projection theorem, not a global period or cardinality obstruction.

## Independent stronger lower bound: at least four extra elements for all 42/42 historical q17/q19 orbits

`check_lift_independent.py` uses a different highest-pivot modular elimination and exhaustively enumerates subsets, rather than selecting only an upstream contradiction support. It checks every historical base cover directly, rejects duplicates and out-of-range masks, and reconstructs the full dilation orbit for each representative. The 42 orbits partition 546 local covers.

Write lifted residues as a'=a+qu_a, b'=b+qv_b, m'=m+qh. Each base pair is covered by some output element in C' or D'. For the strict pairs (only one legal output family at the base q level) the necessary equations when a target slot is uninflated are

* u_a+v_b-w_(a+b mod q) = -floor((a+b)/q), or
* u_a+m v_b+h b-z_(a+mb mod q) = -floor((a+mb)/q),

modulo q. If a C/D base slot is duplicated into multiple lifts, deleting all the strict equations for that slot is a valid relaxation. To exclude extra count <=r, select one lift per A/B base residue (this restriction preserves coverage), then there are at most r extra output elements C'/D'. Thus the set of distinct inflated C/D slots has size at most r. Strict equations at all other slots must remain consistent. All reasoning requires projections exactly the original A,B,C,D (no new projected residue).

Independent elimination removes the free output digit from each strict group by subtracting the first strict equation within that output slot, giving linear constraints in u,v,h alone; this is equivalent to consistency of all undeleted strict rows. Enumerating 0,1,2,3 omitted slots (distinct) exhausts this relaxation. The independent run yields:

| q,m,a,b,c,d | covers | orbits | strict LB=3 | strict LB≥4 | slot-subset tests |
|--|--:|--:|--:|--:|--:|
|17,9,6,11,9,6|120|10|1|9|5402|
|17,9,8,11,11,6|120|10|1|9|8233|
|19,10,8,11,9,8|153|11|0|11|9174|
|19,10,10,11,11,8|153|11|0|11|12760|

40 orbits are therefore unable to lift with <=3 extra elements. For the two exceptional q17 orbits, `check_three_extra_exception.py` enumerates all consistent strict-deletion triples. Zero to two extras have already been ruled out, so an actual 3-extra lift must duplicate exactly one element at each of three distinct slots in one of those triples. There are 3 candidate triples for the first exceptional key and 1 for the second. The independent full digit-disjunction checker tests all four; all are inconsistent. That checker enumerates each possible choice of C/D digit for each pair, allowing duplicate digit values (a safe enlargement for negative claims), prunes only inconsistent linear systems, and uses highest pivot and smallest-choice-first order. Therefore **all 42 orbits, i.e. all 546 historical q17/19 covers, require at least four extra elements in a lift with fixed projections**. A unit dilation of the base can be lifted to a unit dilation modulo q², preserving slope, cardinality and feasibility. No positive upper bound on the minimum follows from this lower bound alone.

## Four representative exact minima independently confirmed

The 10 split ledger keys include 245 covers in total, but the log supplies just one explicit cover per key. T04's four exact minima (and the independently emitted full explicit lifts) apply to those four representatives, not every cover in the 245-count corpus. All candidate multisets for extra count below the minimum were exhausted, and the independent positive witness was verified by exact pair membership, projection equality, and actual set cardinality. The six other representatives' strict lower bounds match W77 (two ≥3, four ≥4; capped relaxation only).

| q,m,a,b,c,d | exact minimum extras | m' | witness A',B',C',D' sizes |
|--|--:|--:|--|
|13,7,4,11,11,2|2|85|(4,11,13,2)|
|13,3,5,11,11,3|2|42|(5,11,13,3)|
|23,2,6,11,12,3|1|117|(6,11,12,4)|
|17,5,8,11,15,2|1|192|(8,11,16,2)|

The independent full witnesses (all residues in the ring, not just claimed counts) are recorded in `independent.log`. The earlier q13,m2 fixed-projection minimum of 4 was rerun by original T04 (560 multisets with 0..3 extra slots infeasible, explicit 44/44 witness). The W76 independent dense solver had already validated that result. All proofs are constrained to the enumerated base families; the new representative results do not invalidate the other scoped min-four theorem.

## Scope and fail-closed notes

Original T04 uses a sound strict-row deletion relaxation and closes each reported lower-bound search branch exactly. It does not independently require exact counts of four historical q17/19 keys/42 orbits in the aggregation before printing hardcoded totals; current pinned artifact is independently checked and valid. The original split example parser checks 245 declared counts and 10 examples, rather than regenerating all 245 witness sets. It also verifies the positive lift's projection and pair coverage, but not explicitly asserting witness_extra_cards == enumerated r (minimality would logically forbid smaller count if all smaller levels exhausted; our checker enforces this). The resulting mathematics is sound for current inputs and strict scope; general all-weight support, all slopes, unknown projection sets and bridge B1–B5 are still open.

## Reproduction

Run from the review directory with `B=/path/to/repo/erdos-203/astra63-frontier/waves48-63-audit-notes`:

```sh
ERDOS_REPO_DIR=/path/to/repo python -B -O ../../source/02_tail_m6_and_mod_q2_lifts/w77_t04_mod_q2_min_extra_lift.py
python -B -O check_lift_independent.py "$B"
python -B -O check_three_extra_exception.py "$B"
```

Original replay, independent strict/exact verification and exception tests are archived separately. No restricted queues or unpinned inputs used; no global claim and no approval to close Issue #4.

## Further complete four-extra landscape (new result)

A separate second search `check_four_extra_landscape.py` extends the 0..3 exclusion. For any lift with four or fewer extra elements across the four sets, selecting singleton A/B leaves at most four extra elements distributed among C/D. The prior complete <=3 exclusion implies exactly four C/D extra elements. Enumerate all multisets of four original C/D slots (allow repeats). Filter candidates only if strict-row deletion at the distinct inflated slots is consistent. At least three distinct strict slots must be inflated, since 0..2-slot deletion was impossible. Each remaining candidate undergoes complete full digit disjunction using the independent highest-pivot routine. This filter only relaxes and cannot lose any real lift. If a feasible candidate is found, its actual distinct elements and all covered pairs are checked; this proves the minimum exactly 4. Otherwise all multisets were tested, proving minimum at least 5.

| q,m,a,b,c,d | minimum=4 | minimum≥5 |
|--|--:|--:|
|17,9,6,11,9,6|2|8|
|17,9,8,11,11,6|0|10|
|19,10,8,11,9,8|0|11|
|19,10,10,11,11,8|0|11|
|Total|2|40|

The complete run exited 0; individual orbit results and the explicit two positive witnesses are in `four_extra_landscape.log`. A separate literal membership check confirms both witnesses cover 66/66 lifted pairs and preserve exact base projections; actual cardinalities (6,11,13,6) and (6,11,12,7), slopes 9 and 145 respectively. See `four_witness_direct.log`. This is a complete threshold classification through extra count four, not exact minima for the 40 negative orbit cases. It remains fixed-projection and applies only to the specific 42 orbits. Reproduce after the original three-extra tests with `python -B -O check_four_extra_landscape.py "$B"`.
