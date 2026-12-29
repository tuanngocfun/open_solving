# Issue #3 closure council decision — OPEN

Issue #3 remains open as verified directly from the live GitHub issue. Its stated acceptance criteria are the **full duplicate-resistant period census**, portable inputs and provenance hashes, exact residual GCD equality and stripping across all retained claims, and independent one-command replay. The issue specifically names the original 45,000/65,145 residual rows, 10,163 archived Stage B rows, raw chunk inputs, and S17/S18 counts and shard outputs. Arithmetic agreement alone is explicitly insufficient.

## Wave 82 scoped progress

Independent peer arithmetic was reviewed in `GE100_PEER.md` and its exact JSON ledger. Three previously unresolved public GE100 periods now have unconditional exclusions **within the inherited pure fixed-period model**, not for arbitrary periods or hybrids:

|Shard|Period|Full charge|
|---|---:|---:|
|S17|10057320|1393033849/1470883050|
|S18|10515600|3578409217/3785616000|
|S19|10932480|5821937/6149520|

All fractions are strictly below one. Full exact GCD factor product equality, independent prime/order verification and disjoint pair-product surjectivity establish that the upper bounds include every eligible omitted prime. The S18 residual has exact mass 1/233680; S17/S19 residuals are one. In particular the new result does not follow from the original W82 T03 gate: that gate's conservative omitted-tail bounds were above one.

This brings the original 557 public GE100 targets to 3 newly excluded and 554 not excluded by this pilot. Do not simply subtract these 3 from an old historical cumulative unresolved count without an exact identity-to-ledger join. Likewise, the 85 numerically closed S19 periods (public in95_100 difference) are separate from GE100; original historical 85 S19 source rows and 678 S18 delta rows are still absent. Recomputed data establish mathematical conclusions, not provenance of vanished files.

## Next steps

1. Publish the three scoped exclusion certificates, exact GCD inputs/outputs, pair-order proof, prime factors, and replay commands with the unchanged submitted source in a separate audit folder.
2. Follow the council rank in [NEXT_PRIORITIES.md](NEXT_PRIORITIES.md): GE100 full GCD plus disjoint CRT overlap is first (4.85/5 qualitative score), in parallel with the second-ranked actual-prime CRT compatibility work. For the remaining public 554 GE100 IDs, prioritize positive known-only overlap margins, choose ten promising candidates, and compute fresh full GCD plus exact omitted-order bins before asserting a strict full bound. Measure runtime and exclusion yield before widening. Keep a row-keyed ledger of excluded and unresolved cases; never infer global completeness from pilot success.
3. Reconcile the archived raw S17/S18/S19 inputs and hashes with the original issue's entire finite census. Supply complete exact replay or explicitly narrow/split historical provenance obligations with maintainer approval. The 85 S19 replay and three new GE100 certificates do not discharge this gate.
4. Fix the reported interface inconsistencies separately. The 577 pins and 9/9 tracks/103 checks demonstrate live scoped replay, not proof-level release.

## Suggested GitHub update

Wave 82 adds three independently verified public GE100 pure fixed-period exclusions (S17 L=10057320, S18 L=10515600, S19 L=10932480) using fresh exact full GMP GCDs, complete factor/order accounting and disjoint pair-product overlap. The full exact charges are 1393033849/1470883050, 3578409217/3785616000 and 5821937/6149520, each <1. The source gate's original coarse-tail pilots did not establish these exclusions; the independent new residual certificates supply the missing proof. Of 557 GE100 IDs, 554 remain outside this pilot. Numerical S19 closure still does not restore 85 historical originals or the 678 S18 delta rows. Complete archived census, provenance and full exact replay remain outstanding. **Keep #3 OPEN; PR #2 HOLD.** No private queue is needed for the three public cases; no global Erdős #203 conclusion.
