# Erdős #203 — Independent Waves 39–46 audit and Wave 47 frontier

25 December 2026 (Vietnam time). **Erdős #203 remains OPEN.** All period exclusions concern finite pure periodic covers; the geometric results concern prescribed affine-plane profiles, not a global prime covering system or hybrid theorem. No external submission or GitHub push was made.

## Executive result

| Item | Result | Scope / status |
|---|---:|---|
| Source archive integrity | 8/8 ZIPs, 377/377 SHA-256 entries | PASS, integrity only |
| Independent integer Stage A | 6,458,798 / 7,000,000 excluded | PASS for specified subset |
| Eight-way refined progression | 6,462,086 excluded (+3,288) | PASS |
| Mod-8 wheel + exact anchor union | 6,497,379 excluded | PASS |
| Combined wheel + refined progression + p5 star | **6,516,721 excluded**, 483,279 unresolved | PASS; +57,923 vs initial integer stage |
| q=29, four directions, 56 lines | **562 H-blind profiles = 359 NO COVER + 203 COVER** | PASS, complete local H-blind census |
| q=31, four directions, 60 lines | **734 H-blind profiles = 499 NO COVER + 235 COVER** | PASS, complete local H-blind census |
| q=37 pilot | 1,244 H-blind profiles; 162 parity covers; 20 other profiles: 19 NO COVER + 1 COVER | Partial; 1,062 non-parity profiles untested |
| Arithmetic-to-geometry projection | 432 fibres, 13,328 row-fibre tests, 11,904,848 exact cell comparisons | PASS identity; no global exclusion |
| Dual-base coupled capacity | 94 extra periods at N=1M, P=2M | PASS pilot, separate from 7M ledger |
| W46 contiguous L<=6M claim | HOLD for independent certification | Missing decisions, GCD equality not fully verified, floating log bounds |
| G720 C11 champion | 50 reconciled W46 cells; wins all ten matched groups in stored arithmetic; 450/450 independent finite-grid queries per tested v4/v5 engine | PASS arithmetic and bounded tests; full giant-period replay HOLD |

The swarm hit an agent-thread limit while requesting additional independent identities. Eight distinct research agents completed 30 role assignments across replay, deepening, exploration and ten council reviews, with additional work by the coordinator. Six workers ran concurrently at most. This is **not** a claim of 40 distinct agents.

## 1. Audit Waves 39–46

All eight archives were extracted without changing original source bytes. Manifest counts by wave: 39=5, 40=9, 41=21, 42=58, 43=56, 44=40, 45=88, 46=100. The supplied master verifiers can pass without establishing complete proof semantics. A SHA digest detects a change to bytes, not a false theorem in already-hashed bytes.

- Waves 39–40: bounded verifiers PASS; independent exact finite q11/q17/q19 exceptions and 3x3 infinite local-family proof. Large period, contiguous interval and stagewise BBMST floor claims not independently reconstructed by the small bundles.
- Waves 41–46: independent integer threshold censuses reproduce high-mass target sets; no ambiguous threshold classifications in reconstructed runs. Exact numerical accounting, selected GCDs, residual blocks and known-row edges pass. But verifying that G divides both powers does **not** prove G is the entire gcd. A proper divisor can omit eligible prime rows. Missing low-density Stage B decision lists and uncertified floating log/lgamma cap thresholds prevent representing complete 6M closure as independently proved.
- Portable direct/dyadic GMP checker: four distinct full-size W46 rows checked; eight negative mutation types rejected in both modes. Pin the complete 1,143-target registry independently: omitting a key from both submitted and expected lists must not be allowed. 1,139 full GCD equalities remain if counting the four spot rows. Missing Stage-B decision lists also require recovery.
- Replacement semantic gate rejects 7/7 rehashed adversarial mutations, including dropped/duplicate/false witnesses, duplicate matrix cells, forged matrix/census totals, dropped census rows. This is not a proof of GCD equality or inherited bounds.
- W45 60 saved benchmark cells include 30 timeouts, not 60 computed. W46 50 completed rows reconcile (40 common, 30 recovered timeouts; ten common completed cells match all stored rational fields). C11 wins 10/10 groups by stored arithmetic; timing improvement is not universal. The 26 added GCD subproblem rows include only six nontrivial common-divisor rows. Large split factorizations remain incomplete.

Reports: out/r39_40, r41_42, r43_44, r45, r46d1, r46d23, r_matrix, r_mutation, d_gcd_cert, c_gcd.

## 2. New result A — integer-only period pipeline

Use exact order of 2, a cyclotomic factor budget, admissible progression of potential primes, integer logarithm lower bound, upward fixed-point sum. Eight-way subdivision strengthens AP charge. The modulo-8 quadratic-residue wheel filters possible primes using Euler's criterion. Known-prime correction is the maximum of a four-anchor union saving and a guaranteed star of intersections with the p=5 row, never their sum.

| Period range | Excluded | Not excluded by this bound |
|---|---:|---:|
| 1–1M | 949,972 | 50,028 |
| 1M+1–2M | 935,569 | 64,431 |
| 2M+1–3M | 930,792 | 69,208 |
| 3M+1–4M | 927,889 | 72,111 |
| 4M+1–5M | 925,676 | 74,324 |
| 5M+1–6M | 924,040 | 75,960 |
| 6M+1–7M | 922,783 | 77,217 |
| **Total** | **6,516,721** | **483,279** |

Cutoff P=14M, scale 10^12, no floating-point tolerance. Council audited the star surjectivity, integer inequalities, all-offset small checks and pointwise containment. The last interval has a 92.2783% certified subset, **not** contiguous closure. The independent dual-base layer-cake pilot combines minimum cumulative order capacities, not per-order minima: 94 extra exclusions at its own N=1M/P=2M setup. Do not add 94 to the combined 7M ledger.

Reports: out/exact_stageA, d_refinedap, d_wheel, combined, c_combined, x_dualbase, c_dualbase.

## 3. New result B — local q29 and q31 classifications

Fix four distinct affine directions on F_q^2, positive line counts a,b,c,d<q and exactly 2q−2 distinct lines. Normalize the forms to X,Y,X+Y,X+mY, with m distinct from 0 and 1. A,B are complements of first two line-offset sets. H is the necessary top coefficient (nonzero in a transformed basis rules out a cover). Profiles are canonical under S4-equivalent directions. COVER means some explicit offset assignment covers all points, not all assignments.

**q=29:** the 57 previously open profiles are resolved by full exact Lagrange moment recursion (52 contradictions and five actual witnesses). A separate small-rectangle DFS excludes all 39 profiles with a=26, overlapping the 52, not additive. All 307 earlier eliminations (266+12+29) reran through the complete coefficient-depth method and returned ELIM. Council independently reconstructed all 562 H-blind keys and directly checked all 203 witnesses against 841 points. No timeout counted as exclusion.

**q=31:** exact census 734. Regenerated 113 parity witnesses. Among 175 small-size nonparity profiles, 174 ELIM and one COVER. Full continuation of remaining 446: 325 ELIM, 114 LIVE concrete witnesses, seven TIMEOUT all rescued by explicit cycle witnesses. A subsequent 55-row run is a duplicate verification of the open mid-run snapshot, **not** 55 additional exclusions. Council pinned its input list, independently repeated all 55 exact node vectors, and checked all 235 covering profiles against 961 points. Thus 499 exclusions and 235 covers are disjoint and exhaust the H-blind census.

Root MILP feasibility pilot contributed one direct verified witness; solver infeasible labels and timeouts were not used to certify exclusions. Both complete registries store explicit offsets for covers.

**q=37:** 1,244 H-blind profiles, 162 distinct parity witnesses, 20/1,082 nonparity tested: 19 exact exclusions, one direct witness, 1,062 untested. A constructive infinite local family for even r>=2 and prime q>=4r+3 uses A={±1,...,±r}, B=[−r−1,r+1], C=[−2r−1,2r+1] except odd sums of magnitude >=r+1, D odd differences of magnitude <=r−1, slope m=−1. The elementary proof yields exactly 2q−2 lines and is accompanied by 127 supplementary finite checks. Genuine local covers exist, illustrating why this classification alone cannot solve the arithmetic problem.

Reports: out/d_m3, c_moment_a, c_moment_b, d_smallrect, q29_prior, c_q29full, x_q31, x_q31_full, x_q31_finals, c_q31full, x_q37pilot.

## 4. General moment identity and arithmetic bridge

The Lagrange identity extends to any fixed number of remaining directions and degree D. Let Delta=D−(alpha+beta−2) for residual rectangle sizes alpha,beta; weight w=Delta+u+v governs elementary and complete homogeneous coefficients. At positive w the constraint is affine-linear in weight-w coefficients once lower weights are fixed. At Delta<0 earlier moments are vacuous; at Delta>0 lower coefficients cannot be assumed zero. All 240 direct-vs-expanded identities passed. Council exhibits a direct centered supra-critical cover with nonzero lower coefficients, preventing invalid transfer of the critical-degree proof.

Top-fibre projection passed 11,904,848 exact cell comparisons. **Important counterexample:** real primes can realize all q+1 directions and cover one local fibre by concurrent lines. Forty-four sampled fibres used more than four directions. To turn local classification into an arithmetic theorem, for every allowed offset assignment show at least one surviving lower-depth fibre has a complete active top-direction capacity envelope, including unknown residual primes, forcing only forbidden profiles. Count distinct lines, not merely prime rows. A local COVER is not a global YES construction.

Reports: out/general_moments, c_general, x_bridge, c_strategy.

## 5. Recommended Wave 47 priorities

Project-relative impact, certificate quality, feasibility and generalization; not bibliometric impact factors or probabilities of solving #203.

1. **GO — arithmetic top-fibre capacity bridge (19/20)**. Bound all residual prime directions; for every offset assignment prove a surviving fibre has only forbidden profiles. Require an actual new arithmetic exclusion before global credit.
2. **GO — repair exact certificate pipeline (18/20)**. Recover complete exact A/A2 and roughly 2,965 Stage-B keys, replay 1,143 GCDs in independent shards, validate entire partition, integrate dual-base capacity. Close residual interval before blindly increasing cutoff.
3. **GO — generalized moments (17/20)**. Explore >=3 directions and varying budgets, retain lower variables supra-critical. Validate against constructive witnesses and exact small fields.
4. **GO selectively — q37 symbolic families (15/20)**. q29/q31 locally complete; use q37 to test structural patterns relevant to arithmetic rather than only expand a table.
5. **Conditional — C12 G720**. Exact saved arithmetic encouraging; giant-period GCD/unknown prime certificate must be completed first. No universal performance claim.
6. **STOP — repeated scalar BBMST triple-cap and naive escalation** until a genuinely new structural bound is established. A budget still above 2 does not approach 1.

## Reproduction

Extract preserving src/ and out/. src/ contains original uploaded W39–46 files and their manifest hashes. out/ contains independent scripts, reports, replay evidence. A few replay-only relocated scripts have cloud-path prefixes replaced with paths relative to the archive root; original src bytes unchanged. Compiled executables and redundant regenerated caches are omitted. SHA256SUMS.txt records this release. Core geometry requires Python stdlib; optional SciPy for noncertifying MILP pilot, SymPy for symbolic replays, GMP for exact GCD.

Suggested checks from archive root:

- python3 -B -O out/r_q29/verify_q29.py
- python3 -B -O out/d_m3/moment_full.py; python3 -B -O out/d_m3/verify_new_witnesses.py
- python3 -B -O out/q29_prior/recheck.py; python3 -B -O out/c_q29full/registry.py
- python3 -B -O out/c_q31full/check.py; python3 -B -O out/c_q31full/replay55.py
- cd out/combined; g++ -O3 -std=c++17 combined.cpp -o combined; ./combined 7000000
- python3 -B -O out/general_moments/check.py (from archive root)

Reports identify remaining dependencies, replay instructions and limitations. Some original author scripts are not standalone and remain HOLD. Publish only precisely scoped new subset and local results after independent review. The original problem remains open.
