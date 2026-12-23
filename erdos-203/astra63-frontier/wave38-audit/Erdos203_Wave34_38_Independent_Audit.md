# Erdős #203 — Wave 34–38 independent research audit
23 Dec 2026. **OPEN.** All period obstructions below concern finite pure periodic covering systems with joint-order lcm dividing a specified integer L, not existence/nonexistence of a multiplier m making every $2^k3^l m+1$ composite. The BBMST global budget remains conditional on inherited laws and static positive envelopes. This report records the audit performed before publication of this research snapshot. No external submission or claim of full resolution.

## Tóm tắt
- **57 giá trị L cụ thể được chứng nhận**, không áp trần prime p hay chỉ số i_p. Gồm 6 chứng chỉ ghép thớ đã sửa, 3 GCD-direction peel, 3 chặn mật độ, 10 chặn overlap và 35 chu kỳ lớn hơn 1 triệu. 6 chu kỳ Wave36 không có tên/chứng chỉ nguồn không được tính.
- **35/35 chu kỳ lớn được chọn** trong khoảng 1,108,800–9,369,360 đã loại bằng phương pháp GCD không phân tích thừa số dư. L=7,207,200 từ HOLD thành 803581/858000<1. Không có nghĩa mọi chu kỳ trong khoảng đó đều bị loại.
- Cận BBMST có điều kiện mới **2.067856491475767130314978**, thay thế lịch và khối q5/7 đã kiểm độc lập. Không dùng [A]/[B] chưa tái lập hoặc phép thay D theo trung bình alpha.
- Phát hiện 2 vấn đề nền tảng: dùng 2q−1 như cận phủ mọi đường affine là sai; mật độ trung bình alpha_r không phải cận trên theo từng thớ. Cả hai có phản ví dụ cụ thể.
- Có cả định lý họ vô hạn thưa, không chặn chỉ số, và phản ví dụ q11 cho tính đầy đủ của phép thử đa thức H. Đây là tiến bộ cấu trúc, không tuyên bố tính mới tuyệt đối trước toàn bộ văn liệu.

## 1. What is actually in the inputs
Three small archives W34–35, W36 and W37:
- SHA256 6f8f2fd6764fb426bf4b864c802702bb37d03c32199ab128a1e42f43b245a488
- fd8c1fd02c9d22baa309fcf7fd95a851f6f1585c82a667119a432c8b05cfea4d
- 907b30b523169821c635295130274212b8c35dac356e7311cc5fc79226014e78
All 17 listed internal members match hashes, and 9/9 supplied verifier scripts complete under -B -O. This does not imply mathematical soundness. In particular the W34/35 scripts check arithmetic constants but contain neither actual q57 LP dual nor 1726-stage schedule; W36's five selected coupled claims rely on an invalid universal line count. W37 correctly recognizes this in the q5 case, but the earlier applications must also be repaired. W37 uses floating point for modeling/ranking diagnostics; their PASS is not directed rational verification of the claimed global limit. Six additional unnamed W36 exclusions and the full original 24-period identity list absent. Do not infer 24/24 closure from reconstructed named objects. The 57-value registry explicitly names each actual certificate and distinguishes proof-derived torus gap from a directly computed union upper.

## 2. Six corrected all-offset coupled-fibre proofs
The [Brouwer–Schrijver affine blocking theorem](https://doi.org/10.1016/0097-3165(78)90013-4) concerns *points meeting every line*, not arbitrary line covers. q parallel lines cover $\mathbb F_q^2$; q+1 pencil lines also cover all points. Duality with a missing direction gives $N\ge q-1+D$ when $D\le q$, not universal $N\ge2q-1$.

Fix a lower CRT fibre avoiding c00 by its exact density <1. For each subset S of mixed rows, augment by all c01 candidate lines, screen actual direction multiplicities using area, direction-count, valid Jamison and surviving homogeneous polynomial coefficients. If screened impossible, S cannot be active over an uncovered first-fibre point. For each transverse mixed pair in the first plane allocate rational weight w≥0 so every eligible S contains at least weight 1. Every transverse pair meets at most one point, including arbitrary parallel coincidences elsewhere. Thus uncovered U has $|U|\le\left\lfloor\sum w\right\rfloor$. Add |U| hypothetical parallel lines in a chosen direction and test the *actual* enlarged c10 histogram for no-cover. This is a positive incidence upper, not an assumption that any eligible S covers the second plane. Discovery LP floating point is followed by exact rational column/constraint replay.

Fresh complete census and independent council direct CRT powers confirmed 141,312 total subsets, all six:
| L | min eligible mixed count | certified uncovered | first-plane contradiction |
|---:|---:|---:|---|
|120120|11|1|Jamison N16,D9|
|180180|6|4|Jamison N18,D9|
|240240|7|2|Jamison N19,D10|
|288288|9|1|Jamison N15,D11|
|432432|8|3|central polynomial coefficient 2 mod11|
|576576|7|4|Jamison N20,D11|
All original six advertised *conclusions* recovered, but original proof invalid as written. See out/fibre/PROOF.md and council.

## 3. Exact GCD support and polynomial geometries
Three named all-index period universes independently excluded without the false count rule: 72072 (max genuine order36036), 330330 (330330), 510510 (102102). All 13 reported cofactor thresholds verified, including first-failure boundary (failure of tested criterion, not proof of cover):
- M1: q11=91,q13=119,q37=419,q41=438,q43=491,q47=571.
- M2: q5=41,q7=59,q11=111,q13=131,q17=183,q19 and23 ≥260.
These are necessary cofactor statements in inclusion-minimal pure covers, conditional on actual q appearing at the stated maximal depth. No extrapolation of M2>M1 to arbitrary primes or depths.

q3 contraction: actual five genuine rows p131221,183709,209953,328051,459271; projected moduli 43740,61236,34992,109350,153090. Direct $4^5=1024$ patterns: 36 covers, none with an absent row. Two contractions leave 6743 genuine+2 synthetic sets (6745 relaxed sets). Independent CRT local indices 64,4782969,125,49 give determinant **1874923848000**, HNF ((1530900,0),(0,1224720)), SNF (306180,6123600), nonempty density reciprocal determinant, 306180× improvement vs lcm estimate. Synthetic rows are not prime counts.

Further H test: complete finite experiments q2,3,5 N≤9, and q7 N≤12 (125970 histograms; 110125 excluded by polynomial, all 15845 others have independently checked cover). For ≥4 directions no universal completeness:
q11, $H=X^7Y^5(X+Y)^5(X+8Y)^3$, N20; sole central $[X^{10}Y^{10}]=7161\equiv0\pmod{11}$, but no cover for any offsets. Independent C++ enumeration 4,989,600 exact normalized cases, zero covers. Thus H nonzero remains sufficient for no-cover, zero is not a cover certificate. Completeness for at most three directions and N≤2q−2 follows from binomial coefficient/Cauchy–Davenport over prime fields; see out/h_theory.

## 4. All five former survivors: exact overlap
A nonempty row is affine kernel coset of surjective characteristic e_p. Add arbitrary nonempty cosets for omitted/empty rows (enlargement). If pair normals differ mod every shared prime dividing gcd(e,f), their joint map is surjective by prime-power lifting and CRT; intersection exactly 1/(ef) for every pair of offsets. Start with a small exact all-offset anchor union, attach an independent forest, counting one guaranteed overlap per new vertex. This is Hunter union bound with no double debit. Full GCD census, trial primality and minimal order checked. Two independent producer/council implementations agree.

| L | exact coverage upper (simple core + forest) | positive deficit |
|---:|---:|---:|
|166320|235643/249480|13837/249480|
|277200|2372/2475|103/2475|
|360360|195799/216216|20417/216216|
|720720|194497/196560|2063/196560|
|1081080|4629943/4989600|359657/4989600|

Five W37 overlap exclusions 480480,540540,600600,864864,960960 also independently verified; all ten named Wave37 periods are excluded. Additional larger core strengthened 720720 to deficit84275/1729728. No reliance on false Jamison bound. All 27 additional explicit periods in out/scan_larger (1,108,800–3,991,680) also independently fully factored and certified by exact core/forest (each raw density >1); sophisticated cofactor-free method below covers the same periods. They are not counted twice.

## 5. Factorization-free residual direction capacities — major forward method
Fix L, compute $G_L=\gcd(2^L-1,3^L-1)$. Recover G_e for every divisor $e\mid L$ using modular powers modulo G_L, then strip prime support of every smaller $G_{e/r}$. The resulting primitive integer P_e has exactly support of primes with order e; retain unknown prime powers. Trial list only through C=1000 extracts known rows. Crucially C is a computational cutoff for explicit known rows, not a prime-size restriction on the theorem.

For anchor order f and shared $q\mid\gcd(e,f)$, take q-torsion pair $a=2^{e/q},\ b=3^{e/q}$; unknown prime is direction-dependent on anchor (c,d) iff $a^d\equiv b^c\pmod p$. GCD with residual support identifies that prime support without factoring. Repeated stripping saturates all valuations, disjointly partitioning residual prime supports by first independent anchor (or none). Unknown distinct primes all p>C, $p\equiv1\pmod{\operatorname{lcm}(2,e)}$. For each integer group B, product of N smallest permissible distinct progression candidates ≤ B is necessary; gives integer capacity upper N(B), even if candidates composite. Each unknown row assigned anchor contributes at most (1−1/f)/e outside known union. Take min with raw capacity/e; no negative mass or overlapping support count. Known union exact upper via core and forest. Direct exact G_L computed with GMP and independently reproduced; no residual factorization. This is a structural reusable bound, stronger than merely expanding cutoff.

27/27 explicit larger periods and seven of eight additional L=720720j for j=6..13 excluded by this method; last is repaired next. Representative council direct GCDs, alternate support strips, 1465 prime-power fixtures verify correct saturation. 
Original L7207200 residual cap 201871/5148000; old known cap 41598793/43243200 makes total 216472547/216216000>1. **New target-specific core**: coset A_p (order e) projects to uniform coset of primitive normal modulo gcd(e,M) on anchor modulus M. Translate target to origin; restrict anchor masks to this subgroup; discard nonsurjective anchor (possible empty), normalize surjective offsets by translation, enumerate minimum union. Combine coprime CRT component complements multiplicatively. Exact guaranteed overlap b/e with full core forms a single edge to contracted core; attach each other row once by forest. Each target minimum is universal, does not require common minimizing offsets.

New known 54-row upper 6461/7200; same residual cap (bounds each row outside actual known union, independent of its numeric bound) gives **803581/858000<1** (deficit54419/858000), no more factorization. Independent target-core consumer and residual council verified. Same method strengthens L720720 and L3603600 to upper11758177/13213200 and6304619/6860700 respectively. Thus **35/35 explicit selected larger periods** certified, largest L9369360, not a contiguous range.

Registry includes 57 distinct explicit periods: 6 coupled+3 GCD peel+3 density+10 overlap+35 larger. Density-only 144144,648648,840840 fresh full census gaps391/36036,6767/81081,3343/840840. Six unnamed W36 claimed exclusions not counted. Structural no-cover witnesses imply torus gap≥1/L²; registry labels these separately from direct density upper. No literature-priority claim. All periods/divisors contained in earlier results may be redundant.

## 6. Infinite sparse-period family
If L0 already excluded, odd prime q∤L0 and $q^2\ge3\cdot2^{L_0-1}$, then qL0 excluded. If ≥q q-active candidates existed, distinct $p\equiv1\pmod{2q}$ give product $>(2q)^qq!>(2q^2/3)^q\ge2^{qL_0}$; impossible since their product divides $G(qL_0)<2^{qL_0}$. So fewer than q rows at maximal q depth; area peel reduces to L0. (No assumption that zero active rows exist.)
Strengthened threshold via modulo15 admissible integer sequence: q≥1000 prime, $q^2\ge(33/40)\cdot2^{L_0}$. The first q admissible $p=1+2qh$ satisfy $h_j\ge j$ and $h_j\ge15(j-8)/8$ for j>8, hence $\prod_j h_j\ge q!(15/8)^{q-8}/\binom{q}{8}$. Exact factorial and induction bounds give $\prod_j p_j>((40/33)q^2)^q$. This lowers sufficient threshold on q ~25.84%, is an elementary all-index sparse family. Independent council confirms. Do NOT use gcd of both cyclotomic quotients: a prime's q factor may come only from one of 2,3. Correct optional finite certificate strips lower-order entire support from joint GCD. Still exponential in prior L0, not arbitrary squarefree/smooth family, not solving original.

## 7. BBMST: invalid alpha_r premise, sound replacement local direction
Wave36/37 suggested unconditional $\alpha=\sum_{\text{largest factor }r}1/e$ as uniform conditional activation mass. Even exact infinite bound cannot fix this: q23 six actual rows active at lower zero, distinct concurrent lines have local 133/529>.15. Under actual CRT m, anchors empty at this fibre and a future genuine rank-two pair p4003,p22679 selects (1,0) outside union. BBMST pointwise multiplier exactly20/17. Independent direct 529-point trial confirms. Thus using $1/(1-\alpha_r)$ as pointwise upper fails. Invalid raw Euler ratio on filtered sums also remains rejected.

Nonetheless exact index≤2 unconditional infinite first moments obtained for 38 stages 23–199: finite genuine p≤5M upper539338263364051820133961/S; generic tail upper91164377128146840179792/S; combined630502640492198660313753/S. Geometric residue series with mod24 branches and wheel385, directed nonnegative rounding, generic finite subtraction; independent higher precision check. Not unrestricted all indices, not a conditional cap.

Safe alternative: with E preceding pair event, b mass of fresh target intersection, $d=\min(\delta,\alpha),\ D=1/(1-\delta)$. Secant gives $K(A)\le\min(Db,b(1+D\alpha))$. Integrate:

```math
\mu(E\times A)\le\min\left(Db\,\mu(E),\ b\,\mu(E)+Db\sum_i a_i\mu(E\cap I_i)\right)
```

where a_i fresh bad-row mass and I_i predecessor activation. Triple constraints have Haar mass either 0 or 1/J, J group image size from determinant minors of diagonal modulus matrix plus two coefficient columns. Use absolute positive upper caps, not ratios of upper probability bounds. Actual index2 pair p49727,p53753807 has no lower support <23, so E=whole; weighted moment M23≤114776859189961052841211/S under inherited rho/pooled law; old→new cap ratio 964776859189961052841211/S (3.5223% tighter). Other pair with lower rare support saturates, consistent. No global deduction; requires stagewise exact repricing and tail. Rank-two saturation cannot be removed by unconditional first moments.

## 8. Exact new conditional global ledger
W33 baseline 2086083176469602706248969/S. W35 per-prime schedule independently rediscovered, 1726 rows and full 50M sieve. k=5 suffix δ=37/100, $R_{\mathrm{RS}}=(579/577)^5$ using existing [Rosser–Schoenfeld Theorem 7](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf) Mertens product bound and binomial inequality. Exact direct result2100755294792011574053623/S vs old schedule2114178560256033532000756/S; debit13423265464021957947133/S. Normalize rounding difference 164 units from prior claimed diagnostic, direct exact matches. Positive absolute increment applies only to inherited static positive pair envelopes, fixed wheel and same law.

W34/35 q57 A/B dual missing. Rather than assume them, reconstructed better safe all-offset q5/7 coupled profile: shallow line-union masks include coincident parallels; exact deep residual caps and mixed rectangle residual on uniform CRT fresh block; independent Pareto/Prim profile replay all8064 states (6492 improve), exact16128 columns min slack0. New ceiling480823850855173426192699/S vs W33 485627270384987044179557/S. Debit4803419529813617986858/S. Replaces W33; do not add W35 A/B. No q13,17,19 NO-GO charges or alpha_r credit.

| Quantity | Scaled integer S=10^24 |
|---|---:|
| W33 baseline | 2086083176469602706248969 |
| Schedule replacement | −13423265464021957947133 |
| q5/7 profile replacement | −4803419529813617986858 |
| **New conditional global** | **2067856491475767130314978** |
| Prefix q≤97 | 955699917343499182535884 |
| Remaining tail q≥101 | 1112156574132267947779094 |

The total is 2.067856491475767130314978, still >2 and >1. All numerical credit source pinned; 10/10 mutation tests reject. Independent exact proof checking of local components does not reprove inherited global W24 DFT/affine/rho/B0b etc. Older RELEASE baselines unchanged, not independently regenerated here. No unconditional global improvement claim.

## 9. Council priorities
1. **Index-free factorization-free signature partitions + target-specific core.** Highest structural opportunity. Prove a parameter-uniform inequality for residual capacities and sparse-divisor maximal layers, rather than merely expand L. Use explicit all-index sparse-prime theorem as starting point, improve the exponential barrier. GO only for rigorously general family or new parameter-uniform lemma.
2. **Geometry beyond homogeneous H.** Rectangular residual set-cover tests for q11 counterexample and weighted incidence LP on mixed higher-coordinate activation subsets. Pair intersection capacities can bridge adjacent q families, but finite certificate does not extend automatically to infinite period.
3. **BBMST target-specific integrated positive triple cap.** Mandatory saturation controls, per-support absolute proof, full same-law tail and stage repricing. Stop uniform alpha/ratio substitution, untargeted δ tweaking, or cutoff inflation. Current conditional cost ~2.07 not near threshold1; cannot promise solution.
Even eliminating all finite pure periodic covers does not settle the original primality question; hybrid and infinite nonperiodic possibilities remain. The unrestricted unconditional first-moment sum over all primes at least $\sum1/(p-1)$ diverges, so naive extension cannot produce a globally summable bound.

## 10. Actual collaboration
31 distinct subagents across replays, specialist deeper/exploration, and independent councils, in batches of up to six workers plus coordinator. This is not 40 agents or 10+10+10+10 distinct roles as requested. See SWARM_ROSTER.md. All results remain private.
