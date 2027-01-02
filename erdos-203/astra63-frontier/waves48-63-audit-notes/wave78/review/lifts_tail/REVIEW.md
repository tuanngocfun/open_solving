# Wave 78 T05–T06 independent audit and extension

**Scoped PASS; PR #2 HOLD; Issues #3/#4 OPEN.** Audit pinned to 4a97a66621d605f61afe2227a24a47e0d104b03d. No external changes or private queue access.

## Live reproduction

After reading both scripts, ran:

```sh
ERDOS_REPO_DIR="$REPO" python3 -B -O "$PKG/w78_t05_q17_q19_replacement_and_b1_b5.py" > t05.log
ERDOS_REPO_DIR="$REPO" python3 -B -O "$PKG/w78_t06_m6_dp_and_w1024_verify.py" > t06.log
python3 -B -O verify_novel.py "$REPO" > novel.log
python3 -B -O explore_remaining.py "$PKG" "$REPO" > remaining.log
```

Both submitted live tracks exit 0, stderr empty. T05 confirms all 42 dilation orbits of 546 distinct historical covers; 2 fixed-projection orbits require exactly 4 extra C/D entries, the other 40 require at least 5. The proof first excludes cases via necessary consistency of exclusive-hit linear equations, then uses complete digit disjunction on the exceptional surviving triples and four-entry multisets. One-sided output-family replacement strictly improves seven named representatives across all four families. T06 reports 13/13 checks true (2855ms) including all 864 low-slot choices and exact DP. It verifies 6144 input rows' universe, shape and aggregate rational bound arithmetic against W77, but directly recomputes only **13** full-power GCD boundary spots. The separate W77 C++/GMP 6144-row run is the prior full computation, not a fresh Wave78 direct-power run. Report scope accordingly.

| q | width1024 necessary cardinality |
|---:|---:|
| 5 | 3297 |
| 7 | 5431 |
| 11 | 9941 |
| 13 | 12096 |
| 17 | 16559 |
| 19 | 18752 |

These are restricted pure depth >=2 G1/G2 upper-capacity relaxations below the required mass at K-1, not realizable covers.

## Independent sharp replacement minimum: q17 orbit 10

The original T05 enumerates bounded inclusion-minimal covers and uses zero-extra exact lifts. That would be insufficient by itself whenever a smaller projected cover could be augmented or lifted with multiplicity. Here an independent exhaustive enumeration of all 2^17 subsets of C with the D-neighborhood forced by unselected C establishes the projection floor 15, with *exactly one* projection cover of that size (the original C,D). Therefore any lift with total C/D cardinality <=15 must have exactly 15 projected slots, one lift each, and use that unique projection.

A dense modular elimination independent of T05's sparse dictionary implementation on its 54 exclusive equations in 33 variables has coefficient rank 30, augmented rank 31, excluding the unique floor lift.

Explicit arithmetic-progression pure-D witness with slope m'=9 modulo 289: A'={12,14,...,22}, m'B'={7,9,...,27}, C' empty and D'={19,21,...,49}. Reduction of A', B' matches the pinned A,B. Direct all 66 pairs covered, |D'|=16. Thus 16 is exact, versus fixed-projection minimum 19. No need to trust a search returning an opaque positive witness. Selecting one lift per A/B residue from any larger A'/B' preserves coverage of that subcollection, so additional input lift copies cannot evade the lower bound.

## New all-orbit direct replacement witnesses (40/42 strict drops)

Independent of the T05 exact solver, for each of the 42 dilation orbits choose either C or D output, a unit multiplier u, and circular cuts for the lifted A and slope-weighted B residue sets. Use the transformed integer sumset and invert the unit modulo q^2. Every witness is checked directly for A/B projections, modulus, and all A'×B' pairs. Complete explicit witness coordinates and per-orbit cardinalities are in novel.log.

40/42 show strict lower total C/D cardinality than the proved fixed-projection lower bound; distribution of guaranteed drops 1:11, 2:16, 3:8, 4:5. Remaining two (q17 first family orbit6 and q19 third family orbit6) attain equal cardinality 20 and 22 with these simple constructions. Supplemental T05 zero-extra searches over 98 and 89 minimal projected covers below those limits find no witness; these failures do **not** establish a sharp lower bound because arbitrary supersets and repeated slots are not exhausted. T05's seven tested representative improvements thus extend constructively to 40 orbits, not all 42 by this method.

## New M6 exact one-slot strengthening (abstract model only)

At K=769, T06's 864-choice exact DP upper relaxation gives max mass 899209/75040 and is attained by the full cofactor-feasible witness {2:1,42:1,60:8,64:2,67:751,70:6}. For each low-slot choice the upper bound is low_mass + (K-low_count)/67 - minPenalty. The relaxed minimum penalty is independent of K (and all minimizing discrete paths fit already at K=769). Hence the maximum upper bound shifts by exactly 1/67 for each additional slot. The same feasible witness with one or two further copies of 67 attains the translated bound and preserves maximal prime-power multiplicities, independently checked. Consequently:

| K | exact abstract optimum mass | 12 - mass |
|---:|---:|---:|
| 769 | 899209/75040 | 1271/75040 |
| 770 | 900329/75040 | 151/75040 |
| 771 | 901449/75040 | -969/75040 |

Thus **K>=771 is necessary in the stated width8 abstract parity-cap/cofactor model** (all smaller K excluded by monotonicity of the relaxed upper bound). K=771 only passes this abstract mass hurdle; no actual prime realization, cover or unrestricted obstruction follows.

## Council cross-review: q13 T04 and B1–B5

T04's first condition (total projected C/D slots <=13 with both nonempty) forces exact canonical projections, because the projection cover floor is 13, and the only non-single-family cover of that size is canonical. The second condition (both projected sizes <=7) forces **containment**, not exact equality: add any one of seven missing D residues to the canonical D and its sizes become 7/7. Therefore revise W78 synthesis's second statement, which says uniquely selects the canonical pair. The actual K>=17 conclusion survives. Cross-reviewed the local team's independent_q13.py dense elimination (opposite pivot order), independently enumerated minimal projected covers by D first, all carry signs, full disjunction and direct witness validation. Their 1400 negative cases cover 560 canonical K13..16 and 840 for all seven D+one supercovers; independent 3654 retaining cases allowing any new output residue at K13..16 also exclude all. Their pure-C and pure-D direct witnesses counter the weaker proposed footprint conditions.

These are finite local statements under fixed input residue collections and a slope congruence, not necessary conditions established in the global arithmetic problem. B1–B5 remain OPEN: normal-form equivalence, globally necessary projection retention or bounded multiplicities, simultaneous order/intercept realization, unrestricted CRT/fiber obstruction, and cutoff-free uniform tail obstruction are not supplied. The distinction between retained and replacement projected slots is substantive, including the 40 new witness drops. Do not merge or close Issues #3/#4.
