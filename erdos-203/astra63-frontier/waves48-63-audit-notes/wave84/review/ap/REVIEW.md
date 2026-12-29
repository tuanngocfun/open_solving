# Wave 84 T04 independent audit: delayed-tilt theorem

**Scoped PASS.** Independent Python checker `delayed_tilt_peer.py` reconstructs every active configuration and mandatory row directly from the W83 certificate shards, rather than importing the submitting validator. It validates all 1,016 distinct configurations, 1,012 contradiction certificates comprising 8,009 distinct eligible terms, and four constructive families. The absolute certificate RHS values are {1,2,7,8,9,10}. By number of added active labels, the contradiction counts are 4 (zero), 88 (one), and 920 (two). Independent q17 verification checks shape, distinct/ranged labels, all A×B projected pairs, strict C-only row counts, each certificate term, and cancellation/nonzero RHS: all 224 covers and 4,330 terms pass.

## New theorem: arbitrary delayed tilts

Let q>=23 be prime and r>=2. Fix projected AP labels A=B=[−5,5], C=[k−9,9−k], D=[−k,k], k=1,2,3,4. Assume all original projected labels remain, at most two **new distinct projected output labels** are added, and each projected output label has exactly one output lift in its own family. Start with singleton A,B lifts. Consider every slope m≡−1 mod q, but m not congruent to −1 mod q^r. Unlike the previous proof, there is **no nonzero first q-digit assumption**.

For q>=23, all signed sums/differences in [−10,10] have distinct residues. Thus only 22 added labels can affect coverage, and inactive labels can be removed without changing coverage. For each of the four k values the 1+22+C(22,2)=254 active subsets are exactly the certified partition above.

If a projected pair (a,b) is C-only, any full cover must satisfy the mandatory congruence A_a+B_b−C_{a+b}≡0 (mod q^r), where A_a is the actual lifted slot with residue a. If D-only, the mandatory congruence is A_a+mB_b−D_{a−b}≡0. Take the integer linear combination with the exact signed coefficients of an exclusion certificate. The certificate cancels the entire coefficient vector at m=−1 over Z, leaving

```text
(m+1) * U ≡ 0 (mod q^r),
U = sum_{D-only certificate rows i} c_i B_{b_i}.
```

Since B_{b_i}≡b_i mod q, the reduction of U equals −rhs modulo q, a unit. It follows that m+1≡0 mod q^r, contradicting the nontrivial tilt. This proves the 1,012 exclusions at **every depth**, including arbitrarily delayed first nonzero digits of m+1. No divisions by unknown high digits are needed; the argument is valid in the composite modulus ring because U is a unit. It also excludes input multiplicities when outputs remain singleton per projected label: choose one arbitrary representative of each nonempty projected input fiber. A full cover would restrict to a singleton-input cover and contradict this theorem. That extension is an impossibility statement, not proof that every arbitrary multiplied input set has a cover.

Exactly the four prior two-label families survive in existence, all at k=1 and both extras C: (−10,−9), (−10,9), (−9,10), (9,10). Their constructive proof is independent of depth and tilt: choose integer A=B=[−5,5] and C=[−8,8] plus the two extra labels. Each family leaves three integer pairs with sum outside C; assign D to the three lifted tilted differences a+m b modulo q^r. These have distinct projections −1,0,1 and hence remain three distinct singleton output slots. Every other pair is covered by C. The independent script checks 672 explicit construction samples (q=23,29,31,101, depths 2..5, all q-adic valuations of m+1 including trivial slope, sample unit factors), and 121,440 sample unit contradictions at all nontrivial valuations. These samples are supplementary; the unit proof and integer certificates establish the universal theorem.

For every q and depth r in this scope, counting projected output-family choices and slopes, not assignments of lift values, the nontrivial-tilt two-addition full-cover count is exactly 4(q^(r−1)−1). There is no zero- or one-addition cover under a nontrivial tilt. The slope m≡−1 mod q^r itself is excluded from that count: the base integer AP sets already cover, with arbitrary extra labels harmless. No general non-singleton output lift, replaced projected labels, other shape, actual-prime assignment or global Erdős #203 conclusion follows.

## M6 and source regressions

Fresh pinned independent width128 solver recomputes all 262,144 low-slot choices (2,395 evaluated after valid pruning), maximal safe atom family [7,13,19,25,47], exact upper offset 7932978877/13676562900 and deficit at 2,135 of 38921423/13676562900, hence K>=2,136. This remains the inherited fixed pure G1/G2 mass/cofactor model; no stronger unrestricted bound follows from comparing it with the width1024 capacity model. The source runs the previous W83 T05 regression and now includes direct q17 membership checks, closing the previously observed certificate-row eligibility gap (actual proof contracts remain scoped).

## Replay

From this review directory, with CHECKOUT pinned at Wave 83:

```sh
python3 -B -O ../../source/w84_t04_ap_allprime_and_q17_membership.py --repo CHECKOUT --out /tmp/w84_t04.json
python3 -B -O delayed_tilt_peer.py --repo CHECKOUT --out /tmp/w84_delayed_tilt.json
python3 -B -O CHECKOUT/erdos-203/astra63-frontier/waves48-63-audit-notes/wave83/review/m6_ap/m6_alternate.py CHECKOUT
```

Keep PR #2 HOLD and #4 OPEN; the all-depth AP theorem is a restricted local arithmetic result, not global compatibility or an all-k historical proof.

Coordinator follow-up: source T04 completed PASS 10/10 inside the standalone unified retry; included t04_live.json.
