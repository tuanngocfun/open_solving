# W90 AP / q17 / roots scope peer

**Scoped inherited mathematical checks PASS. No global closure.** Checkout head independently observed as `366e539b86d83561a62ef86555ddc678398558d2`.

Executed the independent W89 arithmetic checker against this checkout (`python3 -B -O wave89/review/ap_peer_w89.py --repo CHECKOUT --out ...`). Results: 1,016 AP configurations, 1,012 contradictions and 8,009 exact integer dependency terms; 4 constructive families; 80 duplicate-label contradictions / 570 terms; 92 zero-or-one extra-label cases / 692 terms; 224 q17 covers, 23,320 input pairs, 4,330 mandatory C-only terms. This checks full coefficient cancellation and unit RHS, shape and projected coverage membership. `ap_peer_w89_replay.json` records actual output.

New independent q17 census, `ap_peer_independent.py`: normalize C omission to ±1, loop centered D then centered A, generate admissible B subsets satisfying forced D membership and centering. Compare exact full cover sets after dilation. 15 normalized / 120 expanded for (9,11,15,3); 13 / 104 for (10,11,15,4). This changes enumeration order from the earlier A×B producer. Also ran 388 injectivity/attainment checks for canonical unrestricted AP over q=23,29,31,47,53 and r=2..6, all nontrivial r=2 slopes, all possible nonzero tilt valuations at larger r with representative unit digits.

## Theorem boundary (not merely regressions)

Let prime q≥23, r≥2, m≡−1 mod q but m≠−1 mod q^r. Retain projected A=B=[−5,5], C=[k−9,9−k], D=[−k,k], k=1..4. Restrict arbitrary nonempty input fibers to one representative from each. Each unaffected C-only or D-only pair forces its unique equation when that projected output label occurs once. A certified exact integer dependency at m=−1 cancels all base columns and forces (m+1)V≡0 mod q^r, with V≡U mod q and 0<|U|<23; hence V is a unit. For a duplicated output label, discard all rows involving that label, apply same argument. Therefore at least two extra output slots are necessary under retained labels, and two suffice for **existence**, not for every given lifted A/B assignment. At k=1 use one extra C label ±9 and duplicate D projection 0: the two actual D values differ by 10(m+1), nonzero modulo q^r. The four distinct projected-label families are only classification with singleton output labels/projection.

For canonical actual A=B=[−5,5] a different unrestricted-output statement holds: if x+my = x'+my' mod q^r, reduction mod q forces x−y=x'−y' as integer (difference range ≤20<q), then (m+1)(y−y')=0 mod q^r; because |y−y'|≤10<q, either points equal or contradiction. Thus D injective. There are exactly 21 attainable sum labels; every omitted C sum forces at least one unique D output, giving |C|+|D|≥21. Attained by C=[−9,9], D={±5(1+m)}. Not a statement for arbitrary lifted input sets, changed projection families, or compatible global actual prime/coset assignment. Exact local lifts at an individual prime cannot imply global realizability.

q17 C-only dependencies rule out lifting every retained projected C label to a singleton modulo 17² and hence higher powers by reduction. Repeating D at its retained residues does not alter mandatory C-only incidence. Repeated C slots/new projections require separate proof; deletion-relaxation lower bounds are not exact global minima.

## Producer caveats

- T04's two-moduli restricted CRT subcheck only loads pinned `crt_bounds_peer.json` and compares constants 577143/705399/793583 and prior counts. This is a historical regression, not a fresh primitive-order/GCD census. Restriction: all primes have both q1,q2 dividing e, are used once, and use prescribed four-family directions in both fields. One chosen jointly exclusive cell per line pair permits no double charge. General mixed moduli/offsets/directions not proved.
- T04 and T05 top-level `repo_head` is constant `W88_HEAD` rather than actual Git observation. T04 standalone does not check HEAD; T05's historical exception checks the observed child head only in the old-head-difference path. Unified checkout and exact pin checks may mitigate, but change each producer to observe/check git HEAD unconditionally for standalone use.
- T05 wraps W83 T04 and T06. The W4 Bezout and root arithmetic are inherited, not new Wave90 results: two disjoint finite ledgers 78 (74/4/0) and 8 (4/4/0); separate char-0 branch 62/63 with nonzero v2, four rank-two strata separate; canonical v2=0,v3≠0 proper q>max(shape), m≠0,1. No proof of unrestricted lifting/actual prime assignment or original all-k including r=1. Issue #4 OPEN; PR #2 HOLD.

- Fresh original W90 T04 live run under `python3 -B -O`: exit 0; PASS 13/13 declared checks, 121472 ms, errors/skips empty. This is a successful inherited replay, not a new theorem.

- Fresh original W90 T05 live run under `python3 -B -O`: exit 0; PASS 9/9 declared checks, 88648 ms, errors/skips empty. This is a successful inherited replay, not a new theorem.
