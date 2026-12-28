# Wave 78 T03/T04 local-cover and lift review

Pinned input: repository commit `4a97a66621d605f61afe2227a24a47e0d104b03d`, Wave 78 source checksum-manifest verified by parent. Local finite-field results only; no global Erdős #203 proof or B1–B5 discharge.

## T04: PASS, with supplementary proof repair

Actual command: `ERDOS_REPO_DIR=/tmp/repo_w78 python3 -B -O w78_t04_projection_necessity_q13.py` produced `T04.json`, PASS, 14/14 checks, empty stderr.

The supplied claim that the per-family bound on projected cardinalities uniquely selects the canonical footprint is imprecise: the **unique inclusion-minimal** cover with both projected cardinalities at most 7 has sizes 7 and 6. The projection pair itself may have one additional second-family residue (7 choices). Hence original T04 does not check all eligible footprints; this is a proof coverage gap rather than a numerical counterexample. The direct supplementary check with the submitted solver and the independent standalone solver both prove all 840 omitted cases UNSAT.

The independent solver (`python3 -B -O independent_q13.py`) enumerates minimal vertex covers by choosing the D-side subset first, and solves each possible lifted-cover assignment via forward-pivot modular elimination, including arbitrary slope digits. It does not import the submitted implementation. Outcomes:

- 399 inclusion-minimal projected covers; histogram by size: 13:3, 14:7, 15:35, 16:54, 17:157, 18:138, 19:5. Matches supplied T04.
- Unrestricted replacement: 3 patterns at K=13, 85 at K=14 all UNSAT. Source K=15 witness covers all 44 pairs.
- Retaining both canonical projected sets allows extras from all 26 labeled projection slots: 1, 26, 351, 3276 patterns for K=13,14,15,16 respectively, total 3654 UNSAT. Source K=17 witness checked directly.
- Restricted footprints: K=13..16 on canonical gives 560 UNSAT; each of the seven D supercovers gives 1+14+105 UNSAT at K=14..16. Total 1400 UNSAT. This establishes the numerical conclusion of both separating conditions.
- Pure-C K=15 and pure-D K=16 witnesses (full A/B and outputs) independently obtained. They show that footprint total <=13, or mod-13 irredundancy alone, is insufficient. Pure-C with D empty also shows that D-projection disjointness from A alone is insufficient.

For arbitrary enlarged A/B lifts with the same projected A/B, choose one representative per residue; preserving cover under restriction justifies reducing to the singleton A/B instance for lower bounds. The claim is scoped to the specified canonical A/B and slope congruence 2 mod 13, not other local covers.

## T03: algebraic extension and caveats

The repair of missing coefficient index 2 is correct (explicit zero at weight 2; preserve subsequent indices). Repaired code checks polynomial lengths, distinct splitting, centering and direct membership. Matching all expected hashes supplements, but does not replace, the prior W77 independent exhaustive enumeration.

For any integer x,y in [-5,5], |x+y|+|x-y|=2 max(|x|,|y|)<=10. If |x-y|>k then |x+y|<=9-k. Thus the four integer families are actual covers at slope -1. Reduction modulo **every** proper prime power q^r preserves cardinality and the covers, not just q=19 squared. Any unit dilation and compatible translation preserve the cover as well. The independent `independent_ap.py` tests 60 such configurations (4 values of k, 5 moduli, 3 transformations), all zero escapes.

Do not read this as a theorem for an arbitrary lift of slope -1 mod q: at q=19, replacing exact -1 by -1+q while keeping the same lifted sets leaves 6, 12, 20, 30 escapes respectively. This does not prove impossibility for other representative choices. The Hensel strict-system rank in T03 fixes slope -1; its homogeneous RHS represents perturbations around an existing integer lift, not generic lifted slopes. It lacks the free slope digit needed to characterize arbitrary slope lifts. No bridge obligation closed.

A targeted real replay (`python3 -B -O check_t03_zero_and_ap.py REPO`) completed all 22 repaired zero-weight-2 branches and the complete AP and lift checks, finding zero normalized covers in the zero-weight branch. Fixed-slope strict ranks are 39,39,39,37 and nullities 3,3,3,5. Full T03 live enumeration was stopped after the time cap (exit 130, no JSON emitted); it is NOT an independently completed replay. Prior W77 digests are pinned historical evidence, and this audit verified only the repaired zero branch and AP live.

### NEW: a fixed AP singleton lift actually forces the exact slope digit

Let q be any prime >=19, m=-1+q*t modulo q², and write one representative from each projected residue as a+q*alpha_a, b+q*beta_b, c+q*gamma_c, d+q*delta_d using the centered integer AP coordinates. Since |a±b|<=10 and the largest output radius is 8, q>=19 ensures no alternate wraparound membership. Each pair covered by exactly one family modulo q **forces** the corresponding lift equation:
- C: alpha_a + beta_b - gamma_(a+b)=0;
- D: alpha_a - beta_b - delta_(a-b)=-t*b.

Exact rational elimination (`slope_digit_certificate.py`) produces short integer linear combinations of these mandatory rows with identically zero left side and right side -9*t (k=1), or -t (k=2,3,4). For example k=1, use coefficients -1,+1,-1,+1 on the pairs/families (-4,-5,D),(-4,4,C),(5,-5,C),(5,4,D). The other three use 6 equations each, all listed in `slope_digit_certificate.json`. The code directly verifies coefficient cancellation. Thus t=0 for any prime q>=19 for all four canonical singleton AP lifts, regardless of representative choice. At t=0 an actual integer lift exists, so this is an exact iff for the slope digit under the stated fixed-projection singleton regime. The separate modular matrix solver (`independent_slope_digit.py`) confirms 24/24 inconsistent t=1 cases over q=19,23,29,31,37,101. It does not rule out expanded/replaced projections or extra lifts, and is not a global obstruction.

**Stronger exact form.** The same sparse certificates do not require any first-order lifting. Let actual singleton lifts be denoted A_a,B_b,C_c,D_d modulo q^r. For a strict C pair the exact equation is A_a+B_b-C_(a+b)=0; for a strict D pair it is A_a+m B_b-D_(a-b)=0. The 4-row combination above gives (m+1)(B_4-B_-5)=0 modulo q^r. For k=2,3,4 take z=k-3 and the six rows -D(-5,-5)+C(-5,z)+D(-4,-4)-C(-4,z)-C(z,-5)+C(z,-4); this gives (m+1)(B_-4-B_-5)=0 modulo q^r. These differences are units, reducing to 9 and 1 modulo q respectively, hence m=-1 modulo q^r. The strict membership condition holds uniformly for q>=19, and this proof applies to **every r>=1**. The verifier `verify_ap_exact_identity.py` checks exact symbolic coefficient cancellation for all four cases using only integer arithmetic. Conversely the AP construction yields an actual cover at m=-1 modulo q^r. This establishes exact slope iff for this fixed projected family with singleton lifts, not for arbitrary projection replacement, extra lifts, or the global problem.
