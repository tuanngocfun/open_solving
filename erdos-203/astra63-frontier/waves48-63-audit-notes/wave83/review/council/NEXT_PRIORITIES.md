# Wave 84 research priorities — council decision support

**HOLD**: PR #2 stays draft; Issues #3/#4 remain open. The ranked paths below are incremental, scoped investigations, not a claim of a route to a complete solution.

## Scorecard

Ratings 1–5 (higher is better): proof relevance (35%), expected marginal verified progress (30%), independent checkability (20%), tractability/cost (15%). These are qualitative council judgments, not probabilities of solving Erdős #203.

| Rank | Work package | Relevance | Marginal | Checkability | Tractability | Weighted |
|---|---|---:|---:|---:|---:|---:|
| 1 | GE100 exact full-GCD + overlap continuation | 5 | 5 | 5 | 4 | 4.85 |
| 2 | Actual-prime compatibility: conditional fiber capacity + generalization | 5 | 4 | 4 | 3 | 4.20 |
| 3 | Historical provenance + complete disjoint finite census | 5 | 3 | 5 | 2 | 3.95 |
| 4 | Generalize AP/lifting to simultaneous input/output multiplicity | 4 | 3 | 4 | 3 | 3.55 |
| 5 | Improve restricted M6 width/capacity | 2 | 2 | 5 | 3 | 2.75 |
| 6 | More necessary local moments against genuine covers | 1 | 1 | 4 | 3 | 1.90 |

**Prerequisite on all paths:** retain pinned source separately from independent evidence, explicit model/scope fields, exact arithmetic, and fail-closed proof validation. Do not report a gate's execution success as a mathematical completeness theorem.

### 1. GE100 — immediate high-yield queue

13/557 public GE100 targets have strict exact pure finite-period exclusions; 544 are outside the pilot. Of these, 296 still have positive known-only disjoint-matching margins. The source ordering offers a bounded next batch of 10: 10879920, 10068480, 10044000, 10728900, 10350000, 10838880, 10174500, 10532160, 10592400, 10627200. These IDs are **candidates only**, not verified exclusions.

- Recompute each full GCD, verify all prime factors/orders or conservative exact AP packing of unfactored residuals, and independently verify disjoint CRT pair matching.
- Accept only if the bound including omitted tail is strictly less than one and the exact public ID and support match the ledger. Unknown primes/factors are never silently dropped; probable-prime status above deterministic range does not license charging a residual composite as one prime.
- Reconcile numerator/denominator arithmetic, exact GCD digest and order-bin residual product, pair uniqueness and membership; inspect a separate peer report and the actual proof data. Stop if any certificate fails.
- If the next ten succeed soundly, expand in bounded batches of 25–50, tracking failures and exact timing. The screen is not itself a proof; a failed margin is also not a cover. For the 248 remaining targets lacking positive known-only margin under the current greedy matching, test exact maximum-weight disjoint matching and stronger provable overlap structures before expensive residual computations. No double-counting.
- Maintain cumulative public exclusions by key set union, never subtraction of counts from the historical unresolved ledger without an exact ID join.

### 2. Arithmetic bridge — in parallel

Exact direction minima and the stronger finite-cutoff conditional-fiber mass inequality are significant for **fixed prescribed four-family projected lines, primes with q dividing their joint order, and a common period divisible by all orders**. They do not exclude covers with q not dividing the order, different slopes or additional lines and do not show existence at the restricted lower bound.

- Extend the exact slope-filtered primitive-GCD capacity ledger in bounded cutoff increments. At each increment verify that the complement is covered by a sound tail density bound, and report whether the count improves enough to merit more work.
- Seek a rigorous law for q-not-dividing-order contributions on exclusive fibers; such cosets need not obey the same projected-line argument. A general lower bound requires accounting for them, not treating them as absent.
- Next test simultaneous prime labels and offsets in two moduli via exact compatibility/order and CRT constraints, separating arithmetic feasibility from geometric local-cover feasibility. Start with one fixed template and a finite explicitly pinned prime set; an exhaustive finite obstruction must not be promoted to an all-primes statement.
- Research whether the bound generalizes to arbitrary projected line supports, not only the current C/D template. Any negative result must state the quantified model and prove all omitted cases are handled.

### 3. Provenance — closure-critical even if not glamorous

Missing original 85 S19 records (numerical replacement closure exists) and 678 historical S18 delta rows are distinct provenance gaps. Complete original obligations include historical 45,000/65,145 residual-pool rows and 10,163 Stage-B rows, portable raw inputs, duplicate-resistant/full disjoint census and exact all-row replay where claims are retained. Recover from authorized public/archive sources, or propose explicitly scoped independently regenerated certificates. Do not inspect private W62 queue or infer missing IDs from counts. Report exact provenance vs numerical replacement separately; if inaccessible, document the blocker and keep #3 open.

### 4. Local lifting/model broadening

New all-large-prime AP classification is valid for q≥23, fixed singleton projections, zero-to-two new distinct output labels and nonzero first lift digit for exclusions; four constructive families work across depths. Explore simultaneous input and output multiplicities and delayed nonzero slope digits. Start by pinning finite candidate sets and an exact model with all C-or-D disjunctions enforced; use certificates or explicit cover witnesses, plus independent checker. Never attempt to eliminate genuinely realized local covers using additional necessary moment identities alone.

### 5–6. Lower marginal value

M6 2136 and further narrow mass bounds are legitimate but subordinate to already stronger width1024 count and arithmetic compatibility. Spend only bounded time if a structural cofactor inequality translates to wider models. Continue work on the original all-k/48-row regression obligations as needed for Issue #4, but more local moments are not a substitute for global arithmetic lifting. 

## Governance

No default merge or issue closure until proof, replay and provenance obligations are discharged or explicitly narrowed with user agreement. Fresh live gate and benign negative-report checks should include malformed bound/schema/duplicate fixtures and a true mathematical reconstruction, not only syntactic checks. The original GE100 synthesis must state gcd(2^L−1, 3^L−1). Update the wrapper so every claimed result is reconciled to exact mathematical evidence. 
