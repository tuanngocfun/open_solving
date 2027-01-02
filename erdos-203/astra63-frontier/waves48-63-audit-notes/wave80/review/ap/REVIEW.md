# Independent T04 review

**Verdict:** PASS scoped fixed-singleton theorem, duplicate-slot relaxation through two extra slots, and pure-C replacement witness. Clarify the single-new-residue experiment's logical contract. B1–B5 remain OPEN.

- Pinned checkout 44bd926ac607c66503de672eedaa36e86324b3a2. Actual `ERDOS_REPO_DIR=/tmp/repo_w80 python3 -B -O /tmp/w80/source/w80_t04_ap_rigidity_and_bridge_boundary.py`: exit 0, 10.862 seconds, 28 finite base slopes PASS, output in t04_live.json.
- For q>41 the cells (5,5),(5,4) cannot be covered by C. Let u=5(m+1) in [-k,k], v=4(m+1) in [-k-1,k-1] (representatives mod q). Then 5v-4u=0 mod q, |5v-4u|<=41<q, so 5v=4u in integers and u is divisible by 5, hence u=0 for k<=4. Conversely |a+b|+|a-b|<=10 implies cover at m=-1.
- The four-row certificate combines two strict C and two strict D incidences, yielding (m+1)(B_high-B_low)=0 in Z/(q^r). Differences 7 or 9 are units. For q>=19 the D residues are 1, strict because alternative C sums +/-9 are outside C even mod q (q>=19); C sums are zero, strict because differences +/-9 outside D even mod q. q13 and q17 special certificates checked. No induction on depth needed.
- Pure C=[-10,10], D empty covers all 121 pairs at every slope mod q^r (r>=2 for these primes); valid local counterexample to unrestricted replacement rigidity, not joint-order realizability.

## New independent disjunctive verification

independent.py is a stdlib sparse modular elimination and exact branch solver, independent of T04 dense RREF. Every grid cell chooses at least one legal C/D incidence. Unit propagation removes inconsistent choices; when multiple equations remain possible it branches exhaustively. Rows whose equation is implied by current basis are satisfied permanently. No affine variable value is guessed; any final basis would back-substitute and directly verify all 121 pairs.

**T04 caveat:** for a new C residue, source converts every newly ambiguous D/C row to a forced C equation. UNSAT of this stronger system is not by itself a necessary obstruction for the original disjunction. At q17,k2,z=8,9 and q19,k1,z=9,10, the genuinely necessary strict-row system is consistent for every nonzero t. These cases are absent from source's stricter forced-C SAT output; this is a scope gap, not a counterexample cover.

We independently enumerated all nonzero t and every single new residue in either C or D across eight proper (q,k) cases at q=13,17,19. 92 consistent mandatory-only systems (24 q13, 32 q17, 36 q19) survived initial pruning; exhaustive disjunction search returned **zero full covers** for all of them. Thus no single new projected residue in either retained C or retained D permits a nontrivial slope lift m=-1+tq mod q^2, with A/B fixed projections and one lift per original slot. This strengthens the conclusion without incorrectly forcing C. All candidates, including every D addition, are enumerated by the script; JSON lists surviving necessary systems only. Not a statement for arbitrary projection changes or duplicate A/B.

Independent deletion-relaxation sweep for 0,1,2,3 dropped C/D labels: none consistent through 2, reproducing W80. Through 3, seven of eight cases still NONE. q19,k1 alone has one consistent triple: all D labels (-1,0,1). This is necessary-only; not a cover construction. For unmodified projections strict-row carries vanish by integer cover identity, hence RHS scales with t and t=1 feasibility equivalence holds for all nonzero t. All 8*1351 subsets (1+20+190+1140) checked.

Run `python3 -B -O independent.py > independent.json`; exit 0, 9.197 seconds on this machine.

## Council cross-check T05 q17

Read q17 review and independent explicit mixed witness; verified all 99 pairs, 23 output slots, unique inputs and output slots. The fixed-projection deletion lower bound assumes singleton A/B and retaining all C/D residues, and only certifies necessary extra C multiplicity. The replacement witness removes C/D projection obligations; its 23 slots are an upper bound, comparing only against searched pure lifts of size 24, not optimality. Neither proves arithmetic realizability or any global impossibility. Agree with q17 reviewer: HOLD PR#2, Issue #4 OPEN.
