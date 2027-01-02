# Council: evidence-based research ROI after W106

## Scope and votes

RELEASE (bounded only): nine extra split exclusions, 34/34 arithmetic roots checked; corrected two-direction local obstruction; exact joint-order census; named pivots. HOLD PR #2 and Issues #3/#4, no merge or frontier increment. The repository's prior order-35000 theorem and unrestricted-order pure **and Theorem-4 finite polynomial-coset hybrid** cardinality bound 1200 remain stronger than any current M=60 sweep. The 1427 result is a route improvement only. Prior proofs are repository certificates, not a claim of outside peer acceptance. Existing deletion schedule already accounts for transverse inflation at single anchors; avoid rebadging it as a novel effect. Gate toy tests are not production validation, and formal density lemmas are not yet a CRT/arithmetic proof. No evidence that the claimed cap4000 computation was executed.

## A small new analytic extension (needs independent council scrutiny)

The adjacent-zero argument in `council_balanced.md` does not need balanced cardinalities. Let q be an odd prime, A,B subsets of F_q with a,b≥2, C,D proper subsets of sizes c,d<q (possibly unequal), and slope m≠0,1. Suppose every (x,y) in A×B satisfies x+y∈C or x+m y∈D. Then a necessary condition is **c+d≥a+b−2**. This is a local theorem (no novelty claim in the literature; no global arithmetic transfer).

Proof. Set e=m⁻¹,T=c+d. If T<b no cover is possible for a single x, since each line hits at most one y. Otherwise r=T−b≥0. For contradiction a≥r+3. The vanishing product of all linear factors has degree T; the top coefficients of x^i y^(T−i) for i=r+1,r+2 are unchanged by reduction modulo the monic root polynomials of A,B and must vanish. They are nonzero multiples of U_i, coefficients of U(z)=(1+z)^c(1+ez)^d. Log-derivative polynomial identity gives

(n+1)U_(n+1)=(c+de−(1+e)n)U_n+e(T−n+1)U_(n−1).

With U_(r+1)=U_(r+2)=0 and T<q, descend n=r+1 to 1 to contradict U0=1. If T≥q, write s=T−q≥0. Here T≤2q−2, r≥s from b≤q. Descending n=r+1 to s+2 gives U_(s+1)=0 (automatic if r=s). All divisors e(T−n+1) are nonzero in these steps: 1≤T−n+1≤q−1 when T<q, and s+2≤n≤r+1 implies b≤T−n+1≤q−1 when T≥q. But direct expansion

U(z)=Σ_j binom(d,j)(e−1)^j z^j(1+z)^(T−j)

at degree s+1 leaves only j=s+1, because for j≤s the factor (1+z)^q is congruent to 1+z^q. Thus U_(s+1)=binom(d,s+1)(e−1)^(s+1)≠0, since c,d<q imply 1≤s+1≤d<q. Contradiction. This generalizes the stock r=1,2 resultant conclusions without fractional cardinalities but does not touch the sharp equality T=a+b−2, where only one top-coefficient row can be necessary. It cannot dispose of the 34 sharp balanced arithmetic cases without the separate moment/split proof. Newton/Vandermonde reconstruction needs bounded support and residue injectivity; the modular counterexamples preclude unconditional transfers.

## Ranked next efforts

Scores 0–5 per dimension, weights impact 35%, value 25%, tractability 25%, verifiability 15%; subjective prioritization, not success probability. Separate research from release engineering; stop on failure of stated gates.

| Rank | Path | Impact/value/tractability/verif. | Weighted | First bounded experiment and hard gate |
|---|---|---|---|---|
|1|Sharp H3 equality and arithmetic linkage|5/5/4/5|4.75|Exploit T=a+b−2 single top coefficient: classify sharp unequal families beyond singleton, then use actual W104/W105 row provenance to enumerate which arithmetic families excluded by the new adjacent-zero lemma and 34-root certificate. Require a pinned `(row,p,m,a,b,c,d)` map, no duplicate counting, produce remaining-case table. Independent graph/CRT verification of every claimed removal.|
|2|Production receipt/provenance hardening|4/5/4/5|4.40|Promote scoped strict-int repair only after actual CLI regression; build a mandatory trusted manifest with independent hash pin, propagate optimized flags, include native/Lean scopes, require full L/GCD/target/period proof metadata. Issue3 past provenance `UNKNOWN_UNSUBTRACTED` cannot be fixed by new hashes. No auto-closure.|
|3|Hybrid1200 improvement by local coordinate optimization|5/5/3/4|4.35|Reproduce prior hybrid 12 noncube/4 cube orbits and worst bounds at budget1199 first; compare candidate anchor schedules and mod36 weights with exact same tail envelope, then budget1200 (lower bound1201). Preserve saturation/dummy origin conditions for active algebraic moduli, upward rounding, independence for A+B+C−AB. Require worst over all orbits and budgets <1, for both cube and noncube. A positive margin at one orbit isn't proof.|
|4|Push pure order cap via mod36|3/4/4/5|3.80|Increment cap 35000→40000 (not 4000). Fresh full-GCD pool; verify exact prime support and recalc reverse peel on expanded pool. Re-optimize schedule then strict exact bound on all 12 orbits. Only bounded pure result.
|5|Formal arithmetic bridge|4/4/2/4|3.50|Lean existing repaired counting lemmas plus finite cyclic subgroup primitive projection and CRT conditional mass; check assumptions with small explicit q. No `sorryAx`, no external unverified oracle, no claim H3 proof.

Rank 2 and 3 nearly tied; on a release-focused sprint Gate/provenance takes precedence by its higher verifiability, while on research-focused sprint hybrid improvement precedes it. This ordering does not warrant speculative massive computations. W106 34/34 finite local exclusion has high scientific value but does not add new global period IDs. Lower pure cap 1427 extending to 1430 gives minimal opportunity cost return; stop. Reuse the fresh 5713 support set, but correct raw maximum gcd bit length to 410, not 50.

### Independent computational sanity checks (executed)

`council_roadmap.py`: direct binomial convolution, not stock recurrence and no imports from the other proof implementations. All odd primes through 31, all proper c,d and e≠0,1: 1,855,780 recurrence identities, 36,198 cross-characteristic coefficient checks, 1,224,154 admissible adjacent pairs. Also 48,279 actual proper cover configurations checked directly with complete enumeration of A,B and C on q=3,5, setting D to the necessary uncovered neighbors. `python3 -B` and `python3 -BO` outputs byte-identical. Tests corroborate the proof, not a substitute for it.
