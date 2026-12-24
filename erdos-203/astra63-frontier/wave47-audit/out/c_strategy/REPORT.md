# Council F — applicability of the local geometry to the pure arithmetic cover

## Verdict

The q=29 classification is an exact **local finite theorem** about unrestricted affine lines in four prescribed distinct directions. It is not automatically an arithmetic noncoverage theorem. The q=31 experiment (174/175 selected exclusions, 1 direct witness, 446 other H-blind profiles unresolved) supports portability of the method, but not asymptotic universality. A proof bridge is necessary and would be a stronger use of the geometry than classifying larger and larger fields in isolation.

## Necessary arithmetic bridge

For a prime p with nonempty hit class choose a cyclic generator of H_p=⟨2,3⟩ and write the hit class as u_p k+v_p ℓ=t_p mod e_p, where e_p=|H_p| and gcd(u_p,v_p,e_p)=1. Fix a proposed pure finite period L containing all e_p. For q prime dividing L, let a=v_q(L). Fix all other primary coordinates, and fix k,ℓ mod q^(a−1). The remaining q² lifts form a fibre F_q².

* For a row with v_q(e_p)<a, its truth value is constant on the fibre; if any such row hits the fibre it is already covered, so the four-direction test is irrelevant.
* For a row with v_q(e_p)=a, check the fixed non-q coordinates and lower q-adic digits against its offset. If the conditions fail, the row is inactive. If they pass, the top two coordinates (x,y) satisfy an affine line with normal (u_p,v_p) mod q, nonzero because of gcd=1. Compute the direction without full logs: (2^(e_p/q),3^(e_p/q)) in the order-q subgroup; if the first is nonidentity, compare second to its q powers, otherwise direction (0,1).
* Any surviving fibre (not hit by lower rows) must therefore be covered by active top rows. Count **distinct lines** per direction, not primes: coincident lines are duplicates. Bounding rows instead of lines is conservative as a capacity upper bound. Directions and activation are linked to the same fixed fibre and offsets; assuming arbitrary independent activations under BBMST or after conditioning is not valid.
* If exactly four directions occur, each with positive count ≤q−1, and sum=2q−2, their profile is classified by q29 (or tested q31 slice). A forbidden profile precludes this fibre cover. If fewer lines occur, extend in the same directions up to total 2q−2 without ever using q parallel lines. Noncoverage of **every** permitted completion is sufficient by monotonicity. A feasible completion is not a real witness. Fewer directions may be augmented hypothetically, provided all completions are treated. If more than four directions or a complete parallel class is possible, the four-direction result alone cannot reject the fibre.
* To imply arithmetic impossibility, show for EVERY allowed offset assignment there exists at least one surviving fibre with only forbidden profiles. A single fibre computed for arbitrary offsets, or a histogram of all possible top directions, is insufficient. Conditional use of dummy rows is safe only when enlarging the cover and counting them explicitly.

The bridge needs both a lower-row noncoverage certificate and a simultaneous top-row profile bound on at least one uncovered fibre. A factorization-free pool must bound unknown residual primes and their directions/capacities too; a small known-prime table is not a complete pool. A geometric COVER witness is not automatically realizable by arithmetic prime rows, and cannot prove YES. No transfer of pure claims to hybrid perfect-power cases without redoing algebraic cells/conditional measure.

## Immediate arithmetic pilot — known rows only

Ran known_slope.py on 1,143 supplied W46 5M–6M certificates. For q=29, 58 periods divisible by q: known top-direction histogram {0:1,3:9,4:30,5:18}, at most 5 known top rows; 1,696 residual top-order entries in total. For q=31, 46 such periods: histogram {2:31,3:15}, at most 3 known top rows; 1,413 residual top-order entries. Every such period still has residual top-order records. Thus there is real four-direction structure in known rows, but no basis to infer a four-direction *complete* active pool, much less exact multiplicity 56/60. These are already-excluded periods and a plumbing diagnostic only, not new exclusions.

## Ranked next four experiments

Scores are project-relative design judgments (1–5), equally weight theoretical impact, reproducibility, feasibility, and generalization. No bibliometric or solved-problem implications.

| Rank | Direction | Impact | Repro | Feasibility | Generalization | Score |
|---|---|---:|---:|---:|---:|---:|
| 1 | Arithmetic top-fibre direction-capacity certificate using local profile registry | 5 | 5 | 4 | 5 | 19 |
| 2 | Extend exact factorization-free Stage-A wheel + anchor and close residual caps | 4 | 5 | 5 | 4 | 18 |
| 3 | Generalize moment obstructions to arbitrary direction count / lower line budgets | 5 | 4 | 3 | 5 | 17 |
| 4 | Finish q31 full local classification, then sample q37 to derive symbolic families | 3 | 5 | 4 | 3 | 15 |

1. **Arithmetic certificate first (GO pilot).** Implement exact CRT active-fibre solver on at least ten unresolved periods with q=29/31 and full known pools where feasible, plus a deliberately manufactured counterexample with a fifth direction. Check that q-lift line incidence matches direct modular exponentiation for all q² points in at least 100 fibres. Lock an offset-independent residual capacity envelope before any exclusion. Continue only if at least one real previously unresolved period is newly excluded with all residuals accounted, or a general family gets a strict exact capacity condition; otherwise classify as bottleneck diagnostic. No four-direction inference from known-only data.
2. **Factorization-free period pipeline (GO).** Independent integer verifier of every admissible prime-bucket and exact rounding step in improved Stage-A; compare all ≤7M rows against original and retain unresolved-set inclusion, then target 7M–10M. Reproduce previous 38,581 additional exclusions and certify that every improved period is real and no omitted candidate could invalidate its bound. Move to structured infinite families only if a symbolic capacity/decay proof replaces the cutoff.
3. **General moments (GO theory).** For r distinct forms L_j and rectangle A×B, product P of remaining line factors. If d=deg P exceeds α+β−2 by t, the interpolation equations acquire extra terms (at w=0 already t excess degree), and if d is smaller, central moment alone zero is vacuous: multiply by appropriate monomials before selecting nontrivial leading terms. Derive exact graded degree equations instead of blindly reusing the critical line identity. Include 3/5 directions, total ≤2q−2, positive controls from known parity rectangles plus deliberate valid covers with >4 directions. Validate with exhaustive small fields q=5,7 against direct enumeration, then require a strict improvement in real pool capacity from rank 1.
4. **q31 census (GO only within fixed budget).** Complete remaining 446 H-blind labels with explicit HOLD/TIMEOUT; independently rebuild all root witnesses and replay exclusions. Compare pattern of slopes and multiplicities across q=29/31, then predeclare a candidate symbolic obstruction/witness family and test q=37 out-of-sample. Stop if no arithmetic use or structural trend emerges; a larger table alone has diminishing returns.

A valid next manuscript addition is the local q29 theorem and proof, with precise finite scope and direct certificates. Do not present these exploratory directions as global progress until an actual arithmetic obstruction is established.
