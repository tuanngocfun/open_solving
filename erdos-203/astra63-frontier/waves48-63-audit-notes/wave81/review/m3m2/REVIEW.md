# Independent Wave 81 T03/T04 audit

**PASS for canonical local mathematics; HOLD default merge and Issue #4.** Input checkout pinned d8b90c1ecadac036fc0fdc9e2e0626ac85fd5b8e.

## Live replays

- T03 source executed under Python `-B -O` exit 0, source elapsed 4026 ms under concurrent load. 61 shapes, 67 legal irreducible strata, five generic rank drops, 57 nonunit residuals, 92 distinct primes. All 112 finite roots eliminated; 102 nongeneric (93 W6, four W8/W9, one nonsquarefree-A, four complement-C), ten additional a=3 roots. Zero survivors.
- T04 source executed under `-B -O` exit 0, source elapsed 951 ms. 586 shape/prime pairs, 526 legal roots, 467 verified rank-three nonzero kernels; zero centering exceptions. 75 finite rank drops, four generic m=-1 shapes, 56 distinct resultant primes, 77-bit maximum resultant, largest prime 25120079551667. Exact W76 ledger match.

## Independent verification

The Wave80 reciprocal corrections are now in the actual T03 source: center all sets, suppose v2=0, and use homogeneous normalization of the one-dimensional v3 kernel. For reciprocal A, h6=h3² when a<6; h8=h4² when a<8 after h5=0; h9=2 h3 h6−h3³ for a<9 once h4=h5=0. B has degree 11 so no counterpart through W9; C/D direct coefficients vanish above degree. W6 and W8 are consistent only if their forced inhomogeneous RHS belongs to the active column space. A nonzero v4 in its one-dimensional kernel would imply a nonzero square scale on the W8 quadratic RHS, so inconsistency forces v4=0. W9 then has only weight triples 3+3+3 and 3+6 besides linear terms. Current finite outcomes agree with W80 corrected replay.

`independent_t03.py` independently parses certificate trees with strict key sets and decreasing recursive integers; verifies 57 exact products, 92 distinct root primes and 117 recursive nodes including four roots above 64 bits. It replaces the actual lookup with verified certificate data, enforces exact coverage of all 57 residual IDs, and checks all quotient-resultant denominator primes are <=11. The instrumented T03 run exited 0. No unsound denominator found. Three separate a=3 generic residuals are still factored live (3893=17*229, 126619=127*997, 6531666539 prime) rather than drawn from the 57 supplied records; independent wrapper verifies their products and deterministic primality. Therefore "certificate-only" precisely refers to the 57 nonunit nongeneric residuals, not every call in T03. Recommend explicit product check in source for these three small generic residuals.

`independent_t04.py` independently constructs the direct-binomial K and cubic P2, factors all integer resultants, checks prime products, intersects exact finite-field polynomials and compares the W76 key set. Exit 0 and exact 75/75. Separate check of m=-1: if P2(-1)≠0, its possible prime divisors are <= max(shape). If P2(-1)=0 and K(-1)≠0, all factors of K(-1) are <= max(shape) in the canonical table; no omitted proper-prime m=-1 specialization. Independent `direct_rank.py` directly evaluates matrices at every 75 finite M2 key, obtaining rank exactly two for all; checks all 112 unique M3 finite roots of K with active-column nullity exactly one. No false local rank classifications observed.

M2 rank equivalence requires legal K0 root, proper prime q>max(a+1,b+1,c,d), a,b>=3,c,d>=2 and the invertible scalings; canonical 61 shapes satisfy these hypotheses. W80 edge examples remain exclusion witnesses to overgeneralizing the claim; rank 3 only supplies a one-dimensional formal moment kernel, not absence of nonzero moments or covers.

## Replay

Set `ERDOS_REPO_DIR` to the clean pinned input checkout and `W81_SOURCE` to the Wave81 source directory. From this directory run:

```sh
python3 -B -O "$W81_SOURCE/w81_t03_patched_v2zero_v3nonzero_closure.py" > t03.json
python3 -B -O "$W81_SOURCE/w81_t04_m2_cubic_77bit_and_kernel_scope.py" > t04.json
python3 -B -O independent_t03.py > independent_t03.jsonl
python3 -B -O independent_t04.py > independent_t04.json
python3 -B -O direct_rank.py > direct_rank.json
```

All five commands completed exit 0. T04 emitted a SymPy deprecation warning on stderr (not a failed calculation). No private queue used. Neither this scoped proof nor these exact rank classifications resolve v2≠0, arbitrary lifts, other beta/shape families or the global covering problem. Recommend retain PR #2 draft/HOLD and Issue #4 OPEN.

## Peer W5/W6 and deeper W17 result

W4/W5/W6 reciprocal A formulas in T02 correct: h4=h2² when a<4; h5=2h2h3 when a<5; h6=2h2h4+h3²−h2³ when a<6. Centering h1=0 makes these the complete inverse-series terms, and B degree11 is unrestricted up to W6. T02 uses full M3 including unavailable direct columns (zero columns for degree<3); introducing a dummy kernel coordinate for those columns is a relaxation, not an obstruction to a real cover. Peer examined independent char-0 W56 agent's W7/W8 extension: weighted scaling to t=1 uses square root in the algebraic closure (not an unqualified normalization over the original finite field). Exact consistency constraints in s, gcd and unique active solution support the scoped eliminations at W7/W8.

For the surviving (8,11,13,4), slope −1, extended the peer implementation through W17, explicitly reconstructing **both A and B reciprocal tails** above their degrees. Every W4..17 active system has full column rank and no consistency constraint. Recovered four rational monic polynomials, all squarefree. `verify_char0_cover.py` independently confirms exact zero remainder of P_C(X+Y)P_D(X−Y) modulo P_A(X),P_B(Y), so this really is a cover over the algebraic closure of characteristic zero, not just low-moment consistency.

Factoring the four polynomials reveals a common scaling sqrt(12/5). Divide by this nonzero scaling to obtain the following simpler integer cover:
- A={−4,−3,−2,−1,1,2,3,4}
- B={−5,−4,−3,−2,−1,0,1,2,3,4,5}
- C={−8,−6,−4,−3,−2,−1,0,1,2,3,4,6,8}
- D={−3,−1,1,3}.

`integer_cover.py` checks every 88 ordered pairs directly over Z: either a+b in C or a−b in D; no missed pair. Since all four sets are subsets of [−8,8], reducing modulo any prime q>13 (therefore q≥17) retains distinct elements, centering, and the local cover. Sum of squares of A=60 is nonzero modulo every such prime, so centered v2 is nonzero. This gives an exact infinite local-cover family for this particular surviving rank-three stratum. The explicit structural witness is stronger than further moment-order experiments: no local-cover elimination for the whole stratum is possible. Rank-three normalized representatives at t=1 were also found to split directly in fields q=17,43,53,59,61; the rescaled integer construction avoids needing the splitting constraint. This remains a local construction, not an actual-prime CRT bridge or a global counterexample to Erdős #203.

Replay with `ERDOS_REPO_DIR` and `W81_SOURCE` as above:
```sh
python3 -B -O w11_extension.py "$W81_SOURCE/w81_t02_w4_7strata_and_w5w6_attack.py" > w11_extension.json
python3 -B -O w17_extension.py "$W81_SOURCE/w81_t02_w4_7strata_and_w5w6_attack.py" > w17_extension.json
python3 -B -O verify_char0_cover.py > verify_char0_cover.json
python3 -B -O finite_cover_examples.py > finite_cover_examples.json
python3 -B -O integer_cover.py > integer_cover.json
```
All five commands executed exit 0.

Direct hand proof: a+b ranges from −9 to 9; the only sums missing from C are ±5, ±7, ±9. By symmetry it suffices to check positive sums. For 5 the possible (a,b) are (1,4),(2,3),(3,2),(4,1), with differences −3,−1,1,3. For 7 they are (2,5),(3,4),(4,3), and for 9 only (4,5); all differences belong to D. This avoids relying on the CAS to verify the integer cover theorem.
