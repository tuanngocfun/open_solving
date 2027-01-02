# Wave 85 research priorities after Wave 84 independent audit

**Scope:** pure fixed-period exclusions and restricted projected arithmetic/local models. The global Erdős #203 question is open. The submitted archive certified 23 GE100 periods; independent W84 work additionally ran complete full-GCD, prime-order and matching proofs for two previously screened-only candidates, giving 25/557 **subject to the final independent council's successful replication**. No historical count may be decremented without an exact period-ID join.

## Ranked paths

Scores are qualitative decision aids, not measured probabilities of solving the problem. Criteria: proof relevance (35%), expected marginal verified progress (30%), independent replay/checkability (20%), and tractability at current CPU/storage budget (15%), each on 1–5. The council should prefer a decisive negative test to an unbounded parameter sweep.

| Rank | Workstream | Relevance | Marginal progress | Checkability | Tractability | Weighted score |
|---:|---|---:|---:|---:|---:|---:|
| 1 | GE100 exact remaining positive-margin batches | 5 | 5 | 5 | 4 | **4.85** |
| 2 | Stronger exact matching/disjoint block overlap on hard GE100 | 5 | 4 | 5 | 4 | **4.55** |
| 3 | Mixed-order arithmetic/CRT generalization; break unrestricted-offset symmetry or bound background | 5 | 4 | 4 | 3 | **4.20** |
| 4 | Recover historical census/provenance, or explicit numerical replacement certificates | 5 | 3 | 5 | 2 | **3.95** |
| 5 | Extend all-depth AP to output multiplicity and other projections | 4 | 3 | 5 | 3 | **3.75** |
| 6 | Restricted K expansion only; no global bridge | 2 | 3 | 5 | 4 | **3.20** |
| 7 | Further moment exclusions of already witnessed local covers | 1 | 1 | 3 | 3 | **1.70** |

## 1. Exact finite-period GE100 campaign

The independent W84 ledger proves the two newly promoted IDs 10805760 and 10783080 (residual 1; exact bounds 2700221/2701440 and 474374611/474455520, respectively). After the ten W84 source rows and these two additional rows, 532 public periods remain outside the verified pilot. Of these, 286 are already strictly positive in the known-only greedy screen, and 246 remain nonpositive after the top-16 exact matching screen. A positive known-only margin is only a ranking feature, not an exclusion certificate.

Next ten original greedy ranks 21–30 (not excluded yet):

- 10726560
- 10680120
- 10698480
- 10433280
- 10756800
- 10999800
- 10522512
- 10846800
- 10555776
- 10832400

Recommended: a bounded 10-case batch, then scale to 20–30 only when elapsed time, RAM and output size are measured. Full direct GMP GCD and independent archive replay are expensive under concurrent cloud CPU load; partition expensive tasks rather than launch duplicate heavy sweeps simultaneously. For each completed period require:

1. exact complete G = gcd(2^L−1,3^L−1) and its digest;
2. complete known-prime support, exact joint orders, maximal valuations and multiplication equality;
3. exact residual product/order bins; certified primality or conservative AP pack caps, never charge an uncertified probable prime as one prime;
4. disjoint matching witnesses bound to actual eligible prime/order pairs, exact compatibility and exact Fraction total;
5. strict full upper bound <1, not merely a positive known-only margin;
6. a canonical period/shard ID join, with original source rows preserved, new rows marked independently verified, and timeouts explicitly reported.

Do not extrapolate 25/557 to the remaining set. Old 13, ten source W84, and two promoted independent results are distinct cohorts, not repeated progress. If L ever exceeds the sieve threshold, revisit the omitted-prime LTE/p>L assumption in residual order binning.

## 2. Exact overlap graph expansion, then disjoint blocks

The two promotion certificates show that exact disjoint matching genuinely improves the bound beyond greedy matching. For the 246 still-nonpositive periods, expand the overlap graph from top-16 to selected top-24/top-32 (and wider only if it changes the decision). Edge validity must independently certify that the two-prime multiplicative map has full Cartesian image, and the debit is exactly 1/(e_p e_s). Use rational weights scaled to integer LCM denominators (or rational exact comparison); verify every selected pair, graph vertex disjointness, and final exact arithmetic. **Optimality is unnecessary to certify an exclusion**: any valid disjoint matching giving a strict bound suffices. Only claim an exact optimum or complete no-promotion census if the optimization itself is exact and independently verified. Rank by margin improvement per CPU-second.

Next try bounded disjoint groups of 3 or 4 primes. For a block B with a full Cartesian joint image, uniform targets are jointly independent and the union mass is at most 1−prod_{p in B}(1−1/e_p), with equality when all targets are nonempty. Disjoint blocks plus singleton primes give a rigorous sum of upper bounds; do not reuse a prime across blocks and do not simply subtract every pairwise exclusion. For a non-surjective block, a safe tighter bound needs an exact maximum over feasible target offsets or a proved uniform inequality. Small groups of the smallest-order primes offer a tractable pilot. This may improve the hard known-only margin, but full residual proof is still separately required. No assumed new closures.

## 3. General arithmetic bridge: what is proved, what is not

The arbitrary-modulus fiber law is a good reusable theorem: with e=e_p, g=gcd(Q,e), conditional mass of one nonempty coset is g/e exactly on its projected support and zero elsewhere. Its support is an affine coset of index g. In a fixed four-family projected model, mandatory exclusive cells give per-line charges. When Q=q1 q2 and both divide e, line×line supports are valid only when both directions and offsets are compatible. If only one divides e then the projected support is line×whole (or whole×line); if neither divides e, full product. Treat all four categories, with separate prime budgets and no double counting.

The background result is about the **entire union** of selected q∤e primes, whose mass U is uniform on q-fibers by CRT. The conditional deficit on an exclusive cell is 1−U; it is not legitimate to set U=0 without a proof. When U<1 and every contributing q-divisible order e satisfies gcd(e,L0)=1, where L0 is the lcm of background orders, exact product independence preserves the original per-line bound. The noncoprime example disproves dropping that condition. Thus study how to certify U≤U0<1 or coprime factorization for actual selected primes; use conservative union bounds with disjoint overlap certificates where appropriate. Mixed noncoprime cases and arbitrary extra projected lines remain major gaps.

### No-go: why a naive unrestricted fractional dual cannot improve the additive bound

For a finite period L, enumerate eligible primes and choose Q from factors of L. Introduce one projected-offset assignment per allowed support of each prime. Conditional coverage in a cell requires sum of conditional prime masses ≥1; the single-prime contribution is g/e when that cell belongs to the selected support. This is an exact necessary condition, not sufficient for a true cover.

However, with **all offsets allowed and fractional assignments**, the relaxation has a uniform feasible assignment whenever the additive mass sum_p 1/e_p≥1: choose each of a prime's g offsets with weight 1/g. Every cell then gets 1/e_p. Equivalently, for nonnegative normalized cell weights w, the maximum over offsets of supported w-mass is at least 1/g, so the corresponding upper bound (g/e)*max_offset mass(w on support) is at least 1/e. Optimizing these weights cannot beat the additive bound by itself. The same translation symmetry caution applies to separately maximized offset blocks.

A genuinely stronger next computational proof should therefore exploit **integer one-offset-per-prime assignments**, coupling of overlapping supports, exact disjoint-group union bounds, or proved restrictions on actual admissible offsets/directions. A first finite L pilot can test the necessary per-cell integer assignment with exact rational coefficients and a checkable infeasibility certificate. No infeasibility or unrestricted obstruction has yet been established by this proposal. For unknown residual bins, permit a conservative count of all possible prime supports; an infeasibility result remains sound only if the relaxation contains every real prime. Keep this separate from the K-bound template.

### Why larger restricted counts do not establish a global obstruction

At K=1000 the verified restricted single-field lower bounds are 31926/35941/43990/55985 for q=17/19/23/29. The simultaneous line-pair model gives 577143/705399/793583 for q1×q2=17×19,17×23,19×23 under K=500. They are meaningful finite-cutoff consequences of exclusive cells, small-order prime capacities and a conservative tail. They assume fixed supports, q|e (or Q|e), one coset per distinct prime, and no other projected directions. The double-modulus result is not a bound for all actual-prime covers or a claim of attainment.

For any one such mandatory direction with L_m lines, exact capacities c_k and cutoff K give
N_m/(K+1) + sum_{k≤K} c_k(1/k−1/(K+1)) ≥ L_m
(or L_m(1−U0) in the permitted mixed-background setting). To turn this into a no-finite-cover theorem, a uniform rigorous bound sum_{k≥1} c_k/k < L_m (or another finite upper bound on N_m) would be needed under the stated model. Doubling K and observing nearly linear growth of the lower bound gives no mathematical control of the infinite tail. Even proving impossibility in this restricted model is only an intermediate result. Arbitrarily choosing a new q also does not tile a general finite cover into the fixed template: if no prime's order is divisible by q, the whole cover is in the background category, and U could equal one.

Stop widening K mechanically unless tied to a proved tail inequality, an explicit finite prime budget, or a newly justified global-to-local restriction. Prioritize the arbitrary-modulus law and mixed order structure rather than spectacular numerical lower bounds alone.

## 4. Historical release blockers

Issue #3 remains independent of these new public exclusions. Recover authenticated original 85 S19 records and 678 S18 delta rows, original S17/S18 raw shard/COUNT_E inputs, then map all retained Stage-B and residue claims to exact unique IDs. Separate numerical reconstruction from source provenance. Missing records cannot be replaced silently by counts: require explicit independently checkable replacement certificates and a stated replacement scope, plus full duplicate-resistant census and portable replay of all retained claims. Keep the old 748 historical unresolved count untouched absent exact join.

Issue #4 remains open on original full 48-row and all-k proof obligations (including r=1), actual-prime assignments, unrestricted lifting and CRT/B1–B5. A complete proof/audit of an individual scoped claim can be archived without implying those issues close.

## 5. AP and lifting frontier

The delayed-tilt unit argument is a valuable exact extension: the same 1,012 contradiction certificates eliminate all nontrivial delayed slopes at arbitrary depth in the retained AP projected singleton-output model for q≥23; four constructive families remain. Selecting one representative from each nonempty input projection also excludes arbitrary input multiplicities when C/D outputs remain singleton, but does not assert existence for every multiplied input arrangement. Next meaningful tests are simultaneous output multiplicities, replacement/additional projections, and cases breaking the unit relation. Derive a minimum output multiplicity lower bound as a separate theorem with explicit scope; never use extra necessary moments to exclude configurations already witnessed by genuine local covers.

**Decision:** HOLD draft PR #2 and retain Issues #3/#4 OPEN. Archive scoped new results and their independent proof artifacts, and make the next wave's success criteria exact finite exclusions, a genuinely stronger overlap witness, or a rigorously proved arithmetic generalization. No extrapolated global solution.
