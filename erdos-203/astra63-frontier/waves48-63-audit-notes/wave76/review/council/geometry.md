# Final Track 05/06/07 geometry council

**Scoped PASS; HOLD global bridge.** I reran the complete fixed-projection minimum inflation checker in `geometry/check_extra_min.py`; output `geometry_extra_replay.log` confirms 13,91,455 distributions with 1,2,3 added slots respectively, all inconsistent, and the same explicit four-extra witness at class 565. I also implemented a separate exact dense-row/highest-pivot elimination algorithm (`check_lift_extra_independent.py`). It does not import the geometry checker's sparse incremental solver. It independently handles zero extras as well; all **560** distributions (1+13+91+455) are infeasible. Six stored centered base-cover tuples are distinct and form exactly one unit-dilation orbit. Direct membership evaluation of the stated four-extra witness confirms all 44 pairs, unchanged projected A,B,C,D and cardinalities (4,11,11,6), slope m'=2. See `geometry_independent.log`.

## Proof of exact scope and exhaustiveness

For q=13, m=2, retain the base sets specified in the geometry review. A total of N extra elements over the four cardinalities may include A/B inflation. Select one actual lift per A and B residue; this restricts the Cartesian product, so every selected pair must still be covered by C',D', which retain at most N extra elements. Thus to exclude N≤3, singleton A/B and all extra distributions in C/D suffice. There are exactly 7+6=13 possible residue/family slots, and choosing an unordered multiset of r additional slots enumerates every valid distribution, including multiple extras at one residue. Counts are \(\binom{12+r}{r}\) for r=0,1,2,3, giving 1,13,91,455. Distinct lift digits would further constrain the solution, but allowing duplicate values in equations is a valid relaxation for exclusion; the positive witness explicitly checks actual set cardinalities.

Write x'=x+13u_x, y'=y+13v_y, m'=2+13h. Every covering membership for pair (x,y) is one of two classes, each choosing any lift digit projected to the required C/D residue. Expanding modulo 169 leaves the linear equations

$$u_x+v_y-w=-\left\lfloor\frac{x+y}{13}\right\rfloor\pmod{13},$$
$$u_x+2v_y+yh-z=-\left\lfloor\frac{x+2y}{13}\right\rfloor\pmod{13}.$$

Every actual lift gives a consistent choice of rows, one per base pair. Exhaustively branching over each available row and discarding only inconsistent modular systems is complete. The independent checker uses dense row elimination with highest pivot, unlike the submitted sparse lowest-pivot solver; both agree. Unit dilation modulo 169 commutes with both forms, preserves cardinalities and slope, and maps the exact base projections by its residue mod 13. Thus the result extends to the six centered tuples, not arbitrary projections or the entire global model. If new residue classes are allowed, the exhaustive slot universe changes; no claim is made there. Local minimum inflation 4 is not a global cardinality obstruction without B2/B4 necessity.

## M6 caveat confirmed

The q13 example's proposed multiset has exactly 769 entries and charge 465312669/38795680. For the complete maximal-prime-power constraints, however, the multiplicities at r=7,11,47 are 1,3,1, below 7,11,47. The source's three tested constraints (2²,3,5) are only a relaxation, so its no-double-counting comparison is a correct *warning* against summing penalties but is not a complete joint cofactor witness. We independently computed the defects with exact fractions and integer divisibility, rather than trusting the source's label. The theorem does not justify generalizing that witness to the full feasible model. Keep B1–B5 and Issue #4 open.

Reproduce from the pinned checkout with `B=erdos-203/astra63-frontier/waves48-63-audit-notes` and the exact Wave67 `small_geometry.log`:

```sh
python3 -B -O geometry/check_extra_min.py "$B/wave67/review/derived-h3/small_geometry.log"
python3 -B -O check_lift_extra_independent.py "$B/wave67/review/derived-h3/small_geometry.log"
```

No Git writes by this council reviewer.
