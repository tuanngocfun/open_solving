# W83 T02 independent audit — scoped PASS

Source replay under `python3 -B -O` passed all **18/18** checks. Independent dense elimination uses a different rank implementation; it confirms the modular classification at q=17 and q=19,23,29,31, ranks 33/34, zero consistent omissions out of 17+136+680=833, and unique minimum four-label hitting set consisting of every D label.

| Field | C-only | D-only | Both | Mandatory equations | Forcing rectangles |
|---|---:|---:|---:|---:|---:|
| q=17 | 60 | 14 | 14 | 74 | 16 |
| q≥19 | 60 | 16 | 12 | 76 | 22 |

For every proper prime q≥19 no relevant integer sum/difference wraps into a different output label, since maximum difference from a prospective C label is 17 and from D is 12. At q=17 precisely the pairs (-4,-5), (4,5) wrap to C labels 8,-8; these two are genuinely BOTH in the field. The 74 mandatory-row system at q=17 remains inconsistent at nonzero first tilt.

## Independent all-depth argument

The sixty mandatory C-only equations use 32 variables and no carry in the lifted sum equations. Writing fixed singleton representatives as A_a=a+qx_a, B_b=b+qy_b, C_c=c+qz_c, one has x_a+y_b−z_c=0 over Z/q^(r−1). The independent calculation uses free coordinates A_-4,B_-5,B_-4 (different from the submitted certificate), with parameter matrix determinant +1. Elimination on the complementary 29 columns has 29 unit pivots and zero remaining rows, and exact fraction-free Bareiss determinant of the selected square minor is −1. All 60 rows annihilate the affine parameter columns, so the entire kernel over every Z/q^(r−1) is:

- A_a=u a+qα;
- B_b=u b+qβ;
- C_c=u c+q(α+β);

where u=1+qλ is a unit. The two q17 wrap alternatives differ from their lifted C singleton by ±17u, nonzero modulo 17^r for r≥2. The sixteen pairs with integer sum outside C must therefore use D (including these two). Their projected D labels have multiplicities 3,5,5,3; within each fixed d, their b-values differ by units mod q, as verified directly. At slope m≡−1 mod q, m≠−1 mod q^r, two such tilted differences differ by u(m+1)(b−b′), nonzero modulo q^r. The sixteen D slots are necessary, and together with 13 singleton C slots yield 29. With integer A,B,C, taking D as the sixteen tilted values attains the bound. Independently verified all 90 source prime-power instances and all 34 nonzero depth-two tilts at q=17,19. This result is exact for fixed projections and singleton A,B,C; it says nothing about arbitrary new C or D projections, simultaneous non-singleton A/B lifts, or global arithmetic realization.

A small corollary: for fixed singleton A/B and fixed projections, allowing arbitrary output multiplicity, 21 or fewer total output slots is impossible at a genuinely nontrivial lift. There are 17 original output labels, so ≤4 added slots can expand ≤4 labels. Every forcing rectangle must touch an expanded label because the rectangle identity is (m+1)(B_b−B_b′)=0 and the latter difference is a unit. The unique hitting set of size four is all D labels, leaving all C singleton; the 29-slot theorem then contradicts ≤21. Thus at least 22 output slots are necessary in this somewhat larger, still local, model. No claim of attainment of 22 here.

## Minor reporting corrections

- Source T02's `runtime_seconds` is the raw difference of `monotonic_ns()` calls (745673888 ns in this run, about 0.746 s), not seconds.
- Synthesis phrases “single-row/pair omissions”; the actual test removes all equations associated with 1,2,3 output labels, not merely one or two individual rows.
- The 29 count is family-labelled output slots; no unrestricted global or actual-prime theorem follows.

Replay:
```sh
python3 -B -O SOURCE/w83_t02_cover_q17_fix_and_unimodular.py --repo CHECKOUT --out /tmp/t02.json
python3 -B -O independent_cover.py --out /tmp/independent_cover.json
```

Keep Issue #4 OPEN, PR draft/HOLD pending actual-prime/CRT/B1–B5 and unrestricted lifting obligations.
