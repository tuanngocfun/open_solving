# Wave 67 independent audit — HOLD; strong local H3 confirmation

**Scope:** Review of the supplied Wave 67 archive (SHA-256 `21a48fa85bb03c3fab071fa0e386fc749432335839a3acebc44c0a6a912d8e64`) anchored to PR #2 head `ff8729152f2726d63f3c2c8f11883721ecc629a4`. All 25/25 original manifest entries match, 26 physical text files preserved. This folder separates original reports from independently derived code and evidence. Six specialist subagents reviewed, with independent council cross-checks. Erdős #203 remains open.

## Release decisions

| Scope | Decision | Evidence |
|---|---|---|
| Ten residual local H3 cases | PASS, pinned scope | 511/511 K0/determinants recomputed; seven small-q cases enumerated directly, three larger-q cases excluded by independent polynomial remainders. 5 excluded, 5 surviving; 552 explicit covers; no v2=0 cover. |
| Complement pairs and half-slope construction | PASS, local theorem | Full-set bijection: q17 row13↔24, q19 row26↔39. Explicit all-odd-modulus family, 1,225 pairs and 1,210,300 grid incidence checks. No literature novelty or global lifting claim. |
| ECPP | PASS, maxima only | 23/23 links, 9/9 original regressions, 67,000 accepted operations independently matched; 18/18 distinct reported maximum primes certified. |
| Cache guard | HOLD original integration | Submitted guard rejects real historical schema. Corrected pinned standalone guard regenerates 48/511/218 cache, rejects 14 negative fixtures. Not yet integrated into actual consumer; historical status labels are not geometry proofs. |
| D1 and Stage B replay | HOLD generic gate | 20/20 shipped tests and 8/8 sampled actual exact replays. New countermodels: residual composite, unpinned known/saving, legacy status mismatch, sampled malformed row, duplicated track. Narrow D1 250-row pinned correction provided with 9/9 tests, 250/250 structural/primality preflight and 50/250 exact replay checkpoint plus separate two endpoint checks; its known/saving bound is inherited, not freshly proven. |
| Producer hardening | PASS scoped correction / HOLD release | Original 16/16 negative replay, but residual threads=0 and parsing gaps. Derived strict parser 46/46 malformed, 9 real rows (75 non-timing fields), 590/590 S18 unit checks. No claim all rows re-run. |
| Generic symbolic | PASS, finite generic scope | Step 4 10/10 exact, beta21 271/271, guarded generic rank 6,118 checks. Not an arbitrary finite-field proof. |
| W64 provenance | PARTIAL improvement | Original ZIP SHA and 392/392 member hashes independently pinned; 33 small original files restored, including S17 and S19 shards. Large census/complementary inputs and original eleven S18 shards not fully restored. |

## Mathematical implications

The five local survival counts (6,120,120,153,153) are reproduced independently. The four new parameter tuples are two complement-dual pairs, not four independent geometric mechanisms. Let q=2s+1 and 1≤t<s. With m=1/2, the symmetric sets
$$
A=\pm\{1,\ldots,s-t+1\},\quad B=\{-t,\ldots,t\},\quad
C=\{1-t,\ldots,t-1\}\cup\{\pm s\},\quad
D=\pm\{\lfloor t/2\rfloor+1,\ldots,s-\lceil t/2\rceil\}
$$
cover the local sharp grid: if x+y lies outside C, simultaneous negation gives t≤x+y≤s−1 and x≥1, so t+1≤2x+y≤2s−t; taking its half modulo q lands in D by parity. This works for odd q and gives field examples for every odd prime q≥5. t=5 recovers q17 and q19 representatives, their complement-duals recover the partner shapes. See [full proof](derived-symbolic/README.md) and [direct geometry](derived-h3/README.md). A blanket local elimination at m=1/2 is impossible. The next mathematical gate is global arithmetic realizability of these local configurations. This is not a global counterexample or solution.

## Replay defects requiring explicit attention

- At L=48, exact GCD 750295 admits composite grouping 1105=5·13·17; the original D1 verifier accepts it as a single prime, returning residual 5/24 instead of correct 7/12. A synthetic known term of 1/2 then passes 17/24 though the true expanded total would be 13/12. This is a verifier countermodel, not evidence of a covering system.
- At genuine L=2430234, changing pinned known/saving values to zero and updating dependent columns was accepted by the original verifier.
- Legacy D1_7 equality alone is not a full closure test. Sampling is not exhaustive replay. Corrected narrow verifier pins known/saving and period set, tests exact residual primality and rejects legacy/inconsistent rows.
- Original W67 cache parser expects `[row,q,m,...]` rather than actual historical schema `[row,shape,q,m,status,dets]`. The standalone derived loader accepts the actual pinned schema but is not yet wired into the consumer.
- GL with zero threads can return success/write a bogus default row. Strict derived parser rejects this and malformed inputs. Original producer outputs remain archived, not automatically certified.

## Governance and next steps

**PR #2 remains draft/HOLD; Issues #3 and #4 OPEN.** Default branch `erdos-203-binomial-hybrids` stays at `b4437020f3761252f5f7538008176fa3496f2009`. Do not merge an unconditional claim. No new closed periods counted: D1 27,750/32,031 (4,281 unresolved); S20 326,982/333,333 (6,351 unresolved). S18 remains 20/875 actual previously regenerated; 855 independent replays outstanding.

Prioritize:
1. Integrate narrow fail-closed gates, pin every inherited contribution/census/queue and complete or explicitly narrow S18 and other historical replay/provenance claims. The 33 small restored originals are a meaningful start but not the full archive.
2. Certify all nonmaximal candidate bad primes and establish completeness of the H3 census; use complement/coordinate equivalences to reduce work.
3. Instead of repeating local enumeration, analyze global lifting and arithmetic compatibility of the explicit half-slope family. Record counterexamples to any proposed blanket local exclusion.
4. Only then reassess whether either issue can be closed and whether a narrowly scoped result is appropriate for the default branch.

All original source remains separate; derived tests are historical scoped evidence, not a green CI release assertion.
