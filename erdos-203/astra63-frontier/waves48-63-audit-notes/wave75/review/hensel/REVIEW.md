# Wave 75 Track 05 independent local lifting review

**Verdict: scoped mathematical PASS for fixed-cardinality local lifts; HOLD any global lifting conclusion and Issue #4.**

The genuine W75 T05 was run live under Python -B -O, producing the attached `upstream_replay.log`. It matches the 511-root partition (77 oversize, 12 trivial full-diagonal, 9 full-axis exclusions, 6 near-full-diagonal exclusions, 397 nonzero K0, 10 residuals). It counts the additional 18 M3 roots (17 distinct primes) by reading the prior W74 log, rather than deriving them afresh. This 529-root label is a *scoped candidate census* (511 prior +18 additional M3), not a claim of all possible exceptional roots; 42 new M2 candidates are separate and belong to T02.

## Independent all-552 test

The supplied script reduces to 43 canonical representatives. In contrast, `check_lifts_all.py` checks all 552 explicit covers using a separate sparse incremental elimination implementation without gauge fixing and without orbit pruning. It validates uniqueness, masks, centering, set sizes, local covering, orbit closure, and complement-map equality.

For each x in A, y in B, write the lifted elements as x+q u_x, y+q v_y and the lifted slope as m+q h. If only the x+y line covers modulo q, the fixed-cardinality lift must satisfy
$$
u_x+v_y-w_{(x+y)\bmod q}=-\lfloor(x+y)/q\rfloor \pmod q.
$$
If only x+my covers, the corresponding equality is
$$
u_x+m v_y+y h-z_{(x+my)\bmod q}=-\lfloor(x+my)/q\rfloor\pmod q.
$$
For doubly covered pairs one of the two equations must hold. This is precisely a finite disjunction of linear systems. It is necessary and sufficient for choosing one lift per field element in each set. No geometric approximation or numerical tolerance. Fresh full small-field enumeration was previously performed independently in pinned W74; the current review replays its exact witness list, checking every witness and closure, rather than claiming a new complete search in this log.

| q | m | (a,b,c,d) | centered covers | dilation orbits | result |
|---:|---:|---|---:|---:|---|
| 13 | 2 | (4,11,7,6) | 6 | 1 | 6 × 64 complete two-way assignments inconsistent |
| 17 | 9 | (6,11,9,6) | 120 | 10 | strict equations inconsistent for all 120 |
| 17 | 9 | (8,11,11,6) | 120 | 10 | strict equations inconsistent for all 120 |
| 19 | 10 | (8,11,9,8) | 153 | 11 | strict equations inconsistent for all 153 |
| 19 | 10 | (10,11,11,8) | 153 | 11 | strict equations inconsistent for all 153 |
| Total | | | 552 | 43 | 0 lifts with cardinalities preserved |

All 384 disjunctive branch choices were exhausted for the six q=13 covers. Arbitrary slope lift h allowed. This independently establishes the exact no-cardinality-preserving-lift result for all 552, even if gauge argument were omitted. Also validated complete bijection of both complement-related pairs; reducing the 43 dilation orbits by these stated involutions gives 22 equivalence classes, *not* an assertion of full classification under every possible affine symmetry. For m=1/2 mod q, the complement map sends (A,B,C,D) to (F_q minus C,-B,F_q minus A,D), preserving the cover: if x' in F_q minus C, y'=-y and x'+y' in A, then x'+(m-1)y in D, equal to x'+my'. Centering kills pure translations when |A|,|B| invertible. Unit scaling yields the dilation classes under common affine action.

## Fail-closed and provenance gaps in T05

- Reconciliation only reads 18 roots from log; it does not rederive M3 factor/root census or execute the eliminated root's W67 arithmetic. It does not compare the ten geometrically surviving parameters explicitly to the W67 classification.
- `load_covers` counts rows but does not reject duplicates or demand closure under dilation. A count of 552 alone is not proof of unique coverage.
- `analyze_covers` prints, rather than checks, complement match counts/orbit counts. For a consistent strict subsystem it prints `LIFTS` when no double pair fails but does not raise or mark the gate failure. This is a semantic fail-open gap, distinct from tamper-resistant archive binding.
- The gauge used by upstream on q=13 is actually valid for proper lifts: translations A,B independently and multiplication by 1+qk change the three fixed coordinates independently since A contains two distinct base residues. But this reasoning should be stated. The independent checker avoids the gauge entirely.
- These omissions do not invalidate the live results for the authentic archive, because the independent complete checker verifies the claimed exact local enumeration and no-lift condition. They prevent treating T05 by itself as a fail-closed certification gate.

## Local-to-global: restricted hypothesis matters

The no-lift claim requires one lift per original element in every set. If arbitrary multiplicities per residue are permitted, taking all inverse images of any actual cover mod q automatically gives a cover mod q^2 (e.g. the q=13 cover expands from cardinalities 4,11,7,6 to 52,143,91,78). Also, local covers at period valuation-one do not inherently need to lift. Hence prove global necessity of this precise singleton-section model before claiming any global obstruction. The supplied B1–B5 specification itself labels all bridge obligations OPEN. Keep Issue #4 and PR #2 open; do not describe W75 as solving Erdős #203.

## Reproduce
From the repository root (and reviewer script next to this document):
```sh
b=erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/review/derived-h3
python3 -B -O check_lifts_all.py "$b/small_geometry.log"
```
