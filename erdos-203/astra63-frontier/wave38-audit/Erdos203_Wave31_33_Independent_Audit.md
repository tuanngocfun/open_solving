# Erdős #203: independent Wave 31–33 audit and frontier continuation
23 December 2026. **Erdős #203 remains OPEN.** All numerical budgets refer to the pinned finite periodic covering model and the inherited Model B/B0b measure; none excludes all finite covers, much less proves primality for an arbitrary m.

## 1. Executive result
The supplied Wave31–32 ZIP has twelve entries (eleven manifest members), SHA-256 `11668333f0f3ac896dc9bb474e024fd7186606a37a719b14987a50cef3d16c5d`. Manifest and normal and optimized smoke checks pass. But the archive contains toy/skeleton verifiers, not most of the full claimed producer data. Several scripts use bare asserts, removed by Python -O. Passing a smoke test is different from proving the mathematical inequalities or regenerating a certificate.

The new work separates (i) fully regenerated exact local computations, (ii) conditional replacements using unchanged inherited assumptions, (iii) missing or invalid source claims. No old number is silently promoted to a theorem. No GitHub push or external submission occurred.

## 2. Replays and corrections
| Track | Result |
|---|---|
| ledger | all tier arithmetic matches, seven mutations accepted by stock -O; four still accepted with assertions enabled |
| variable δ | unrestricted local Euler identity correct; ratio is not pointwise on filtered pairs; supplied verifier does not compute global stage/suffix |
| q11 tail | independently enumerated all five q11–23 censuses; exact q11 raw tail ceiling 145782311345274226337/S (43 units below reported) |
| q11 LP | freshly rebuilt six-row exact rational dual; independent council verified all 64 columns and all-offset moments |
| q23 LP | original reported savings are HOLD absent actual dual (see experimental extension below) |
| q29/31/37/41 four-divisor sieve | fresh 40/40 partners, same exact total 76705683524501379841/S; subtract prior 5449350720198247656/S only once |
| mid q101–199 | fresh 21/21 stage geometry, census and off-diagonal parity; independent census hashes 75,846 rows; exact 10,902 coefficient checks |
| affine peeling | confirmed Jamison, strengthened by homogeneous polynomial; new synthetic contraction |
| u256 kernel | original smoke passes, fresh 220 exact fixtures 13,703 pairs; stock accepts 22/26 malformed payloads (14 value-changing), wrapper rejects 26/26 |
| pin gate | V3 58 reported checks include one false positive CLI path; directory-swap race not prevented; V4 corrects scoped snapshot and passes 58 regression +19 independent checks; no theorem claim |

S=10^24 throughout. Original release baselines remain separate (16,652, 10,169, 8,841, 2.839099), not newly independently established by this package.

## 3. Mathematical changes
### 3.1 Varying δ: use positive absolute increment, not average ratio
At predecessor r the unrestricted pair factor is $F(r,D)=1+D(3r-1)/(r-1)^2$. For genuine pair concentrated on nonzero r support the ratio is $D_{\mathrm{new}}/D_{\mathrm{old}}$, larger than $F_{\mathrm{new}}/F_{\mathrm{old}}$. Witness q223 with p470531 (e470530=2·5·211·223) and p2677 (e2676=12·223): ratio 17/15 > 573019/571755. A second genuine q2011 witness violates corresponding naive ratio. This does not disprove the reported final numeric global inequality, but it disqualifies the proposed justification without a separate dominating inequality.

For a fixed nonnegative static pair envelope, write K_D(s,t)=a(s,t) times ∏D_r over predecessor union support. If all new D increase, an upper on the increment of the *unfiltered* positive kernel also upper-bounds the increase of the filtered reduced kernel. With a fixed unchanged prefix wheel, add C_eff w (P_new−P_old)/(q−1)^2 to the old moment cap, then apply new local stage coefficient. Do not multiply a previously reduced stage by the raw Euler ratio. Recompute the suffix; for δ_suf≤1/4 use $F(r,4/3)\le(1-1/r)^{-4}$, fixed wheel and the inherited Rosser–Schoenfeld remainder.

Independent arithmetic:
- suffix-only δ=1/4 from q15187: global 2298018205745398294564576/S.
- δ=.30 from q2003 through finite table, δ_suf=.25: global 2225124212847545104154200/S.
- δ=.25 from q211 through infinity: 2135217166051384231484426/S.
- optimized 1,331-point exact grid (bands 211–499, 503–1999, 2003–15173; δ=9/40,11/40,13/40; suffix=1/4): 2114178560256033532000756/S after fresh 50M sieve.
These require the inherited static nonnegative moment envelopes and wheel caps. The grid is the best tested point, not globally optimal.

### 3.2 q11 actual dual and independent tail
Core p={23,67,89,199,397,3169}. Rebuilt 32 activation states, 64 variables and exact all-offset maxima on F11². All 15 equality, 49 upper inequality moment constraints and dual multipliers were independently checked with direct finite group maps. Upper objective 281604154870303/10368000000000000, ceiled to 27160894566965952932099/S. Residual+infinite tail using inherited bucket-rho and Lipschitz factor: 64309290674620496574554/S. New q11 stage 91470185241586449506653/S vs old 107376917705474691759246/S. Conditional saving 15906732463888242252593/S. The producer's reported stronger q11 number is withheld; this one is independently constructed.

### 3.3 Finite geometry: new substantive mathematical route
For N affine lines with normals (u_j,v_j) and offsets c_j in F_q², coverage would force $P=\prod_j(u_jX+v_jY-c_j)$ to vanish on the whole grid. Reduce modulo $(X^q-X,Y^q-Y)$. If the highest homogeneous polynomial $H=\prod_j(u_jX+v_jY)$ has nonzero coefficient of $X^iY^{N-i}$ with both exponents <q, the coefficient survives, so coverage impossible for all offsets. Works for multisets and arbitrary active subsets; repeatedly delete maximal-q-depth rows only when lower-depth rows are constant in the fresh fibre.

Fresh genuine census:
| pool | rows | count core | direction core | Jamison | polynomial |
|---|---:|---:|---:|---:|---:|
| p≤200k,index≤2 | 16,294 | 3,833 | 3,830 | 2,809 | 2,667 |
| p≤1M,index≤2 | 70,959 | 15,885 | 15,649 | 12,790 | 12,140 |

Independent witness recalculation q31,163,167 coefficients 10,91,122; 650 new rows removed (not 653 since 3 overlap). 8,625,736 exact small affine line subsets checked, no false exclusions. Jamison rule uses affine blocking theorem [Brouwer–Schrijver](https://doi.org/10.1016/0097-3165(78)90013-4), [Jamison](https://doi.org/10.1016/0097-3165(77)90001-2). [Blokhuis](https://research.tue.nl/en/publications/on-the-size-of-a-blocking-set-in-pg2p/) requires absence of complete pencil as a subset, not merely a family that isn't exactly a pencil: pencil plus one extra line is a counterexample to the broader statement.

Further projection contraction: exactly q rows necessary in a maximal-depth fibre implies all active and a covering family of parallel distinct lines. Enlarge the possible full-fibre event to intersection of lower-depth projections; use synthetic set only as relaxation. At p≤1M, two q=2 contractions give 12,137 genuine +1 synthetic (12,138 sets). The final synthetic system (p,d)=(114689,57344),(163841,40960),(557057,139264) has nonempty coset density exactly 1/19,964,887,040 (CRT independently verified; empty coset density zero). Multiple possible pencil/parallel alternatives require a union of intersections, not intersection of all rows. This is not a prime-count lower bound or a global budget deduction.

### 3.4 Exact local rank-one cap
For uniform fibre target line A and union bad B of j distinct disjoint parallels and k transverse lines, 1≤k≤q, sharp worst configuration concurrent on A, U*=jq+k(q−1−j)+1. K(A)/(1/q) ≤ (1−d q/U*)/(1−d), d=min(δ,U*/q²). Full transverse pencil gives 729/629 at q11, δ=3/20. If no transverse row guaranteed, parallel deletions can attain 20/17; no universal saving. Exhaustive integer/Fraction cases q2=32, q3=2048, q5=1,094,496 all pass.

### 3.5 Other contributions
Four-divisor sieve net 71256332804303132185/S; mid geometry deduction 123752761078808164616/S only conditional on inherited stage envelope. Their price regions lie below 211, hence unchanged by the new schedule. None directly adds to finite pool structural obstruction.

## 4. A path beyond bounded index: GCD-direction capacities
The new factorization-free method is especially interesting because it uses no prime-size or index cap. Fix an order e. Set $G_e=\gcd(2^e-1,3^e-1)$. Repeatedly strip from G_e every prime sharing G_{e/r}, r prime dividing e; the remaining P_e has exactly the prime support of joint order e. For prime q|e, and a projective normal σ, choose a nonzero annihilator (a,b) modulo q. The primes of order e and this direction divide the integer

```math
R=\left|2^{(e/q)a_+}3^{(e/q)b_+}-2^{(e/q)a_-}3^{(e/q)b_-}\right|>0.
```

Thus gcd(P_e,R) isolates the direction's prime support. The count of distinct primes is bounded by floor log_{e+1} of this positive gcd, evaluated with integer powers. Sum over e=q^M s, q∤s, s≤B. Feed that enlarged direction multiset into the affine polynomial obstruction. No enumeration of the prime factors is needed.

**Exact consequence:** if an inclusion-minimal finite pure cover has a given q occurring in its lcm, maximal q-adic depth M=1, then some maximal row e=qs must have cofactor s greater than B in the table:

| q | Certified B | coefficient witness / improvement |
|---:|---:|---|
|11|88|[X^8Y^10]=8 mod 11; polynomial-only|
|13|116|[X^12Y^12]=4 mod 13; polynomial-only|
|17|149|previous count/direction/Jamison B125|
|19|179|no extra threshold gain|
|23|223|previous B194|
|29|293|no extra threshold gain|
|31|335|previous B285|

Independent GCD strip using all proper divisors and direct modular-power direction reconstruction matches every listed histogram/coefficient. Do not read this as excluding all rows at those primes, because M≥2 and s>B are allowed. First B not certified is not a positive cover witness. This is a targeted application of known polynomial and blocking methods, not a literature novelty claim.

Extended finite-pool scaling also matches prior Jamison counts: p≤2M,index≤2: 23,344→22,431 (913 additional); p≤500k,index≤3: 6,979→6,750 (229 additional). Independent checks on 11 new layers. The index-free direction method, rather than more cutoff increases, should be the strategic focus.

## 5. Fresh q23 core + residual LP
Actual enumeration of e/23|144 gives six genuine p={47,139,277,829,1657,3313}. A new all-offset dual with threshold λ=57/100 (best tested grid only) gives core ceiling 5414428324408564814815/S. Residual first moment 44629616321601498109725/S and M2=15672479576225692903782/S. Independent Python integer council repriced all 384,126 ordered-independent unordered residual pairs, plus first moment and all 64 dual columns. Residual charge 42861604591189474893753/S. Total 48276032915598039708568/S, replacing old 52950476108273832068330/S: net conditional saving 4674443192675792359762/S. No credit for the previous proposed q23 dual. Validity depends on inherited static generic tail and rho/affine envelope; not an unconditional theorem.

## 6. Reconciled global conditional ledger
The q11 and q23 LP only change the bound on the charge under the same clipping law, leaving downstream distortion caps unchanged. The four-divisor sieve modifies q29/31/37/41, with net old credit removed, and the five-category geometry modifies q101–199. The schedule changes q≥211. These improvements are region-disjoint and independently audited.

| Component | Exact scaled amount |
|---|---:|
| Wave30 baseline | 2323833265210098180870209 |
| optimized δ schedule replacement | −209654704954064648869453 |
| q11 replacement | −15906732463888242252593 |
| q23 replacement | −4674443192675792359762 |
| net 4-ell sieve | −71256332804303132185 |
| midrange geometry | −123752761078808164616 |
| **Combined conditional** | **2093402375505586386091600** |
| prefix q≤97 | 967822535909296480365373 |
| q≥101 residual | 1125579839596289905726227 |

So the updated *conditional* budget is **2.093402375505586386091600**, down about 9.92% from 2.323833265210098180870209. Still far above the required <1. If one freezes the prefix, more than 97.14% of the remaining upper budget at q≥101 would need to vanish, a diagnostic statement about this envelope and not a lower bound on actual coverage or a method-independent impossibility theorem.

A byte-pinned ledger verifier and council independently reconciled the exact quantities; arithmetic cannot certify inherited DFT producers or assumptions. Highest priorities before any public release: regenerate all inherited W24 DFT producers and relevant W30 correction tables, ensure a single consistent law for every component, run all local proof checks under -O without bare asserts, maintain exact per-stage provenance, and distinguish conditional research arithmetic from a formal theorem.

## 7. Final late-stage independent refinement: q={5,7}
A fresh same-law state objective uses a mixed-depth Hunter spanning tree inside each pure coordinate. For a mixed rectangle $C=L_5\times L_7$, if its occupancy count exceeds the available nontransverse pure rows at depth h, one transverse active row is guaranteed. Its conditional mass in Lq is q^-h. Therefore the mixed part surviving the pure unions is bounded by $(1/35)(1-b_5)(1-b_7)$, pointwise for each state; take largest c residual caps and min with the old mixed Hunter upper bound. Independence is used only for the uniform fresh CRT product coordinates, not the prior activations. The new objective tightens 4,670/8,064 exact states. Independent council regenerated all five genuine core groups and all state bounds with Prim rather than Kruskal, checked 195 dual multipliers and all 16,128 exact columns (minimum slack zero).

Old block 492946469420970724022189/S; new 485627270384987044179557/S; debit 7319199035983679842631/S. This replaces—not adds to—the prior q5/7 block charge under the same clipping kernel and unchanged moment constraints. Its scope is conditional on inherited B0b moment right-hand sides and the extra-tail envelope. With this independent late addition the final reconciled conditional budget is

**2086083176469602706248969/S = 2.086083176469602706248969**,

prefix q≤97 **960503336873312800522742/S**, residual q≥101 unchanged 1125579839596289905726227/S. The total drops 10.23% vs W30. With the prefix fixed the remaining tail would still require >96.49% removal. No global closure.

The previous section's 2.093402375505586... is retained as the pre-q5/7 snapshot and source-bound reproducible ledger. The new final-ledger extension verifies the one independent block replacement explicitly.

## 8. Exact fixed-period universe pilot, no index cap
For L fixed, compute primitive-order supports and direction capacities for every divisor e|L; delete no-cover maximal layers iteratively. For L=60,060 and 90,090, count alone stalls at 36 and 31 order types; new geometry gives zero. Independent full proper-divisor GCD and direct modular-power bucket replays match all six deletion steps in both cases. **Important novelty correction**: both universes already have maximum genuine order 30,030, below the prior independently reviewed 35,000 bound (vcmt52). The value here is new direct *method*, not stronger numerical period exclusions. The same scan does not exclude larger L=120,120; 180,180; 360,360; 720,720. No extrapolation.

## 9. Council ranking and next actions
1. **Highest conceptual priority**: index-free GCD-direction capacity + polynomial / projection contractions. Seek a uniform sparse-divisor inequality or eliminate a family not covered by the earlier 35k order cutoff, not just larger L. Require explicit finite or all-index scope. Stop if all remaining maximal layers exceed 2q−2 and no new structural lemma applies.
2. **Highest head gain opportunity**: true all-offset q13/17/19 core/residual LP and q5/7 stronger conditional activation constraints. New q11,23 and q5/7 are actual exact geometry/LP improvements, but aggregate head still nearly one. Continue only with strictly positive net gain in certified same-law replacement; do not count statewise improvements alone.
3. **Largest numerical debit, lower strategic priority**: further schedule optimization and complete W24/W30 inherited producer regeneration. The safe absolute positive difference repaired the old Euler ratio. Require exact stage and suffix reprice, no new assumptions. Do not claim closure from grid-search success.
4. **Low ROI**: more cutoff/sieve/mixed-stage iterations alone. New 40-partner and 21-stage respective gains are ~0.0000713 and 0.0001238. These are useful verified artifacts, not a path to the missing >1.086 budget on their own.
5. **Critical distinction:** even a proof excluding every finite periodic pure cover does not settle the original Erdős #203 question, which asks existence of m such that all $2^k3^l m+1$ are composite. A general NO would need an additional arithmetic mechanism and handle hybrid/nonperiodic possibilities.

## 10. Actual swarm participation
33 distinct subagents were launched sequentially in batches of up to six workers plus coordinator, performing specialist replays, deeper work, exploration, and adversarial council reviews. This is not 40 simultaneously or ten distinct agents in each of the requested four categories. Agent assignments are recorded in SWARM_ROSTER.md; results are identified by source, not by vote count. No external submission and no GitHub push. This is a research audit package, not a new preprint release. 
