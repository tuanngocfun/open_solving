# Erdős #203 — Independent Wave 18–21 audit and next-stage certificate

**Date:** 22 December 2026. **Status:** OPEN. Scope: finite periodic pure/index-bounded model and the separate cube hybrid model from the pinned v9 work; no solution to the original question about composite values. No external submission, push, or change to the supplied ZIPs was made.

## Execution scope

18 distinct subagents (6 initial specialists, 2 additional exploration specialists and 10 independent council reviewers) plus root execution; at most 7 active including root. The requested 40+ distinct workers were not all launched. Source reproduction, fresh mathematical checks and ledger verification are labeled separately below.

## Executive result

The strongest improvement in this audit is a new survivor–complement LP at the **unchanged** 5–7 distortion schedule, together with direction-specific finite first-moment savings. Two independently reviewed, **conditional on the inherited DFT pair-moment and suffix bounds and reference-law assumptions**, budget syntheses are:

| Model | Exact upper numerator (scale 10^24) | Decimal ceiling (6 places) |
|---|---:|---:|
| W20 Model A, supplied | 2839098056212535176474457 | 2.839099 |
| Model A, new joint head only | 2768997499022973359713095 | 2.768998 |
| Model A, stratified + directional finite rows + new joint head | 2703575968196257434658833 | **2.703576** |
| Model B, exact reported [11,97] + conservative unchanged rest + new joint head + new suffix transfer | 2716192230234441876565133 | **2.716193** |

The Model A result is the tighter of these two compatible syntheses, about 4.77% below 2.8390980562, but still needs a further **63.01% reduction** to reach 1. No claim of global DFT regeneration is made. Do not stack Model A directional/stratified corrections onto Model B without recalculating them under the same weight. The reported W21T03 2.527714 and 2.566358 are diagnostic only. W21's projected 2.770675 is not an accepted global bound.

## 1. Verified input identity and release gate

All four supplied ZIPs passed ZIP CRC checks, independently computed SHA-256 exactly matched:
- Wave18 (20 files): ee7fc882d00e94a7fd1fbfdf1db8eb0c95a90541a43d90e71eebfd5a4cf1eda4
- Wave19 (25 files): e459c7c2745ce80b43ef50d6774a0cba3c80c09b77a199b7c2c376a4c396f84a
- Wave20 (22 files): ae95008917e02e1dc97647bb77ff7916a9db2ed13b5d676d42d56b082a134c3a
- Wave21 (20 files): 869202c378a35557268fd6a117cdb29ed9b874cf89594f9390333f30860d812b

Original manifest verifier ran under python -O and checked 32 pinned files across five release artifacts; this is an integrity gate only. Five adversarial mutations nevertheless passed: remove four artifacts; remove Path I file list; mark problem SOLVED; repeat Path I; rehash a corrupted binding score and refer to absolute path. New hardened wrapper pins the expected original manifest and verifier, checks all 5 unique expected IDs and all 32 contained canonical paths, rejects duplicate/nonfinite JSON, and verifies scores/splits/horizons. **19/19 negative cases rejected** (6 manifest pins, 10 direct numerical ledger mutations, 3 path checks).

Corrected Path I outputs: 576/576 phase records, 1,152 adjacent conservative branch horizon checks, reported binding phase358, N=16,651; score=999994555673900416/10^18; N+1 score=1000001538673900416/10^18, min gap=516. Independently derived conditional denominators (35,1210,4352,6348,6816) from actual lock schedule; physical orders remain (35,1331,5891,7979,8003). 1,068 lock groups, 2,970 retained locks, 36 freed. Path G 576/576 likewise passes structural gate. **Neither 576-phase score producer was independently regenerated here.** Existing reported LBs 16,652 and 10,169 remain separate.

## 2. Joint head: new exact conditional survivor–complement LP

Original W20A08 five-group LP independently rebuilt at nine deltas; nine exact matches across 8,064 states each. Original JSON lacked full dual vectors; this audit preserves them plus constraints. At δ=.15 original LP is ~.664923, worse than old .563918 Scarf.

New proof: let uniform base distribution p_s describe 5-group counts on 144² grid. For survivor S, μ(S)≥η=2257/5184. Define u_s=η·μ(T=s|S) and v_s=p_s−u_s≥0. Their sum u+v=p obeys the old uniform moment constraints; u also obeys valid conditional affine moment bounds scaled by η. Each moment is bounded by homogeneous-kernel density times exact surviving affine fraction and 1/η. No probabilistic independence of S and counts.

Objective (A(s)−δ)_+/(1−δ)/η on alive states, 0 on dead ones. A(s) uses pointwise Hunter within pure q groups, independent uniform q5/q7 pure blocks, then union bound for mixed block. All 16,128 columns per dual certified via exact Fraction; six settings, **96,768** column checks. Remaining 201 true rows + infinite shape tail use affine-only first-moment bound 290773518482846745258036851/4536893791335937500000000000. This avoids the earlier .4929836 value dependent on inherited rho. New exact local cap:
```
487510572404618631002368736981 / 987228088994700000000000000000
= 0.493817566415734210439764...
```
Relative improvement **12.43%** from 0.563918123605296; same δ=3/20, D=20/17, so no tighter/larger actual reference measure is assumed. Other local δ values .25/.30/.40/.50/.60 verified, but not interchangeable with the .15 global schedule.
See work/lp/PROOF.md, constraints, actual dual vectors and independent verifier. Council independently rechecked all six.

## 3. Rho geometry & Model A finite-row extension

Fresh W18 exact integer C++ replay: 248,832 base anchor orbits, all 15 rho buckets match; minimum survivors 9028, max rho=756/383, C_eff=11770945995591419762/420616723037386655. Independent Python with no producer imports reproduced all 44 exact first-moment generic numerators and bad-order deductions, plus all 44 Scarf charge ceilings; no independent DFT M2 replay.

W21 stratified improvement exact 48077122359533832837823/10^24. New finite directional majorant rho_p=min(rho bucket, D0·alpha of its projected affine directional kernel). Genuine physical rows alone replace their old majorants; tail and old pair moment M2 unchanged. Across 66,879 genuine rows, 41,287 tighter. Old published subtotal 796290442098975676946436; new 778946033631793584729997; saving **17344408467182092216439/10^24**, deliberately uses published old subtotal instead of slightly larger internally rounded difference. Council exact-recomputed all 44 charges plus independently reran four directional cases q29/31/71/241. New combined Model A numerator is exact conservative ceil combination in executive table. This remains conditional on inherited pair envelopes and global coupling.

## 4. Model B: safe suffix transfer

The uniform 5644/5819 multiplier is false pointwise (when one of 5/7 is absent, weight ratio=1). For corrected/filtered sums with signed deductions, direct reprice is necessary. For **positive uncorrected** W19 suffix only, group exact old pair mass by fixed residual residues modulo 385. New pair mass = old mass −3/20 times old 'both active' portion. Exact finite convolution of 5,7 local geometric distributions, then minimum both/total over 69,696 residual pairs (includes divisible by 11) gives uniform ratio ≤.988287116648. Include exact local 11 factor before conditioning => 57,600 unit-pair check, uniform ratio:
```
1700544250009601808535929289507735377530934642848018843574751505131 /
1726207104121829035978029298918159537654372180562819544805529615884
≈ .9851333863411.
```
Suffix ceil decreases from .099984806355 to .098498370867160318527441. Independent council rebuilt all local factor distributions and checked source/logic. This is only valid under the same positive old suffix envelope and actual joint 5/7 density cap, not signed finite corrections. 46 supplied A01/A02 Scarf arithmetic checks and 8 relevant JSON hashes pass; full integer-ball DFT generators not replayed. q11 uses M35, q13–23 M385. Synthesis in table remains conditional.

## 5. Reject inter-stage Poisson collision shortcut

Independent proxy from 86 supplied rows has λ≈1.0044865, independent Bernoulli surrogate P(Z≥2)≈.265882, head+ proxy≈.996494. It is not the true fixed-m distribution. Weighted first moments are not Bernoulli marginals on a common measure; first-hit disjointness does not improve a union; negative association implies P(no hit)≤product, not ≥. With marginals alone the sharp upper collision bound can reach λ/2≈.502243 (circular arc construction).

**Exact counterexample** q29: 30 genuine full-order primes, one for each projective slope incl infinity. All meet baseline B0b non-anchor stage/wheel filters; common CRT residue m≡−1 modulo these primes, m≡1 on eight anchors. Prior lattice L=392352256296000 divisible by 144, not q. q29 alone covers 841/841 points of one anchor-surviving CRT fibre. Independent stdlib under -O and separate council rerun pass. This refutes the universal pointwise premise that two separate q stages must participate. It neither exhibits a global covering nor refutes an averaged genuine moment bound.

## 6. New weighted within-stage factorial lemma and genuine pilot

Instead of cross-stage Poisson, use real, physical q-row multiplicity. For valid conditional row cap q^{-v}*I, set w_i=q^{1-v_i}I_i∈[0,1], α≤min(1,Σ w_i/q). With a=qδ, k=floor(a)+1, 2≤t≤k,
```
hδ(α) ≤ C_t e_t(w),
C_t = (n*−a)/(q(1−δ) binom(n*,t)),
n* = max(k, floor(t a/(t−1))).
```
Here e_t is the exact elementary symmetric polynomial, not an independent Poisson approximation. Proof by fractional mass packing and ratio maximization. 24,576 rational vector tests, separate council proof PASS. q29 δ=.15 C2=73/13804, C3=33/9860. Fixed-stage t-way convergence for index≤K follows from joint prior congruence kernel density ≤ product r^{−max v_r} and order multiplicity ≤K; analytic product bound stated in follow-up note, very loose. No unrestricted index theorem.

Genuine five-row q29 pilot P={59,233,349,523,929}: fixed offsets, 38,700 surviving base points, occupancy histogram (15296,20848,1644,648,246,18); exact charge 297/30738550, third/second moment ratio ≈.061885 vs .3 threshold. All offsets for these *five rows only*: 4 lines cannot exceed δ, 5 transverse line union ≤141/841, five-fold prior activation intersection ≤24/82944, conditional via η. Exact local charge ≤891/64536658. It is **not** a cap for the whole q29 stage: remaining rows need threshold-split first/second moments or exact joint charge. See work/occupancy. A practical next step is t-way rank/valuation SNF on the prior CRT to bound triple intersections and use finite weighted occupancy + residual, with all-offset uniformity.

## 7. Adaptive schedule and higher moments: corrected interpretation

W21T03's transfer of generic Euler ratios to filtered, subtracted moments is unsafe. A factor r may occur in every selected row, or none; generic unconditional expectation is not a uniform ratio. Exact safe common-factor DP (pointwise positive envelope only): over 1,763 primes q≥29 through 15187, δ=k/200 with k=1..100, original δ=.15 wins at every coordinate, for both conservative multiplicity variants. No improvement claimed under a true freshly repriced DFT; not a universal optimality theorem.

W21T01's reported no-go is confined to its loose third-moment scenarios. Two-point extremizers for Scarf are feasible on [0,1] for all 16 audited stages. A genuine tighter third moment must satisfy M3 < M2²/m*, m*=min(μ_hi,M2/(2δ)), to improve this two-moment worst-case model. Exact targets q29/31/37 ~M3/M2<.3; q59 <.392759; q97 <.363209. This is a meaningful numerical go/no-go before wasting full DFT reruns. Use actual t-way geometry; not pair-probability multiplication.

## 8. Cube census: independently closed low and newest exception delta

Fresh exact check of 6,443 distinct physical primes through order 40,000: exact primality + minimal joint order. GMP primitive gcd cofactor **40,000/40,000 PASS**, both input hashes match W19 (1–35000 and 35001–40000); no missing residual or square-order. Fresh newest 225k exceptional delta 12,568/12,568 PASS, prime_square_orders=0. Prior **70,700/70,700 PASS**; disjoint exact union 83,268 orders produces exactly the 12,546 published prime rows. Thus **123,268/123,268** distinct checked orders (including all 40,000 low orders) now pass fresh cofactor checks. Final independent council reconstructed the exact 225k exception set again and verified all 18,989 distinct physical prime rows (6,443+12,546) by exact primality/minimal order. Both upper exception/tail partitions were also checked in the earlier Wave17 audit. See companion audit, no reliance on a label alone. Even a fully verified census is distinct from regenerating 64 canonical orbit scores. Retain reported Cube LB 8841 (zero anchor debit, rather than conditional 8847) at producer scope, not a newly independently proven global result from these cofactor checks alone.

## 9. Priorities for next wave

1. **Highest potential:** within-stage weighted factorial moments, starting with q29/q31/q37. Compute exact finite-head conditional t-way intersections, use threshold split and rigorous residual. Require actual all-offset bound on entire stage before saying reduction; stop if triple-envelope effective M3 threshold not met.
2. **Reliable incremental:** use survivor-complement LP and directional rho under same schedule and reprice Model B finite midband with actual joint kernels; do not scale signed differences. Even if every q≥101 disappeared, the combined q≤97 head still exceeds 1. Use this as a sanity budget, not a global impossibility theorem.
3. **Publication integrity:** use pinned fail-closed gate, full phase score producers, full dependency bundles. Keep finite cardinality results distinct from unrestricted original #203.
4. **Do not pursue now:** interstage Poisson or coordinate-descent with generic Euler rescaling; higher δ in q57 without repricing later stages. Any improvement derived by relaxing the proof gate is rejected.

The next decisive scientific milestone is not another 0.01 shaving of an inherited scalar but a certified all-offset stage reduction using weighted intersections. All numbers here are intermediate upper-bound diagnostics, not solution probability or global lower bound on what's achievable.


### Additional analytic suffix no-go

The weighted factorial envelope converges globally for bounded index and bounded distortion, using exact local Eulerian-polynomial factors and explicit logarithmic prime-product estimates. However, integer lower estimates on the **envelope itself** for q in [15187,30000] already exceed .172047476681 (t2), 1.152044810884 (t3), and 5142.276327960384 (t4). Not lower bounds on actual charges. The generic higher-moment Euler product is therefore unsuitable as a drop-in improvement to the current .10 suffix. Retain the wheel suffix and target higher intersections at small stages. See weighted_collision/PROOF.md and majorant_floor.py.

## Portable consumer gate

The packaged quick replay succeeded from an extracted-style directory with SHA checks, exact original and survivor LP dual checks, q29 pencil and five-row occupancy, weighted vector regressions, exact synthesis, release gate and 19 negative cases. Log: quick_replay.log. Full DFT regeneration and full phase scores are not included in the quick gate.
