# Wave 79 Track T03 — full replay PASS, stronger fixed-AP result

Input HEAD `70c6167b38ffe2e745abfa824d304f129e0824e9`. Executed original source with `ERDOS_REPO_DIR=/tmp/repo_w79 python3 -B -O w79_t03_fast_m2_1234_and_ap_rigidity.py`, using Bash `time` for wall and CPU accounting. Actual result `T03.json`: exit 0; 1234 covers, 22/22 exact historical sorted-cover SHA-256 digests, 22 repaired zero-weight2 branches with zero covers, 48 AP prime-power positive cases, 16 Hensel slope-digit inconsistency cases. Source elapsed 64.158 seconds, observed wall 64.560 seconds and user CPU 38.570 seconds under concurrent audit load. This closes the Wave 78 full enumeration replay blocker; no independent matched-machine 24x speedup measurement.

## Assessment of completeness and arithmetic

The first nonzero weight-2 coefficient vector lies on a nonzero line of the two-dimensional M2 kernel. Every nonzero scalar equals a square or a fixed nonsquare times a square in the odd prime field. Dilation of every root by c multiplies its weight-j elementary coefficient by c^j. Thus enumerating both classes per projective line, expanding all q−1 unit dilations, and separately enumerating the corrected explicit zero-weight2 branch is complete. Dilation preserves size, centering and pair coverage; source directly verifies each expanded set. Weighted homogeneity of the ordinary remainder implies that the weight-four obstruction is quadratic in weight-two coefficients, even when the weight-three system has free variables (weight-one coefficients all vanish). At later weights w≥3, the next-weight residual is affine in a weight-w parameter since 2w>w+1. These justify the pruning rules. The source explicitly rejects unexpected higher nullity ≥2 instead of silently truncating.

Independently implemented literal bivariate expansion/reduction and reverse-pivot modular elimination in `independent_differential.py`. Deterministic tests over all 22 keys: 729/729 direct-vs-packed remainder results, 729/729 solver consistency and basis checks, 396 projective-ray quadratic evaluations (including testing weight-three freedoms), and 313 affine lookahead evaluations. The individual packed factor coefficients are each ≤q−1, and a product digit receives at most min((c+1)(c+2)/2,(d+1)(d+2)/2) summands. The worst bound across all keys is 17424, strictly below 2^24, and y-degree is at most c+d < W=c+d+1, so no digit carries or bivariate-axis aliases. This is scoped to these keys and the centered-state domain; not a generic unbounded Kronecker engine.

T03 itself only hashes W77 T01 source; its ledger and reference digests rely on external preflight pins. The selected ledger entries should also be checked as an exact unique key-set equal to the independent digest reference, not only by length and per-status totals; this is true of this pinned checkout but not explicitly asserted by the standalone source. No observed numerical discrepancy.

## NEW — fixed-projection singleton AP slope theorem for every proper prime

Consider projected A=B=[−5,5], C=[−(9−k),9−k], D=[−k,k], k=1,2,3,4, with exactly one lifted label per projected slot, and q>max(11,19−2k,2k+1), prime. The cover condition modulo q^r is pairwise A_x+B_y in C or A_x+m B_y in D. The projected slope is necessarily −1, even if initially unspecified:

* For q>41 the pairs (5,5) and (5,4) are not C-covered, so 5+5m and 5+4m must be in D mod q. Let u be the unique representative of 5(m+1) in [−k,k] and v the representative of 4(m+1) in [−k−1,k−1]. Then q divides 5v−4u, and |5v−4u|≤5(k+1)+4k≤41<q. Hence 5v=4u over integers, so u is a multiple of 5, and |u|≤4 gives u=0. Thus slope m mod q is −1.
* For q≤41, tested every m=0..q−1 for every proper (q,k) (28 finite pairs; exact direct membership). Only q−1 covers in each case.

Now fix the projected slope −1, so each strict C-only or D-only incidence is mandatory in the lifted ring. For q≥19 the submitted exact integer certificate gives (m+1)(B_p−B_n)=0 with residue difference 9 or 1, a unit. The remaining proper cases are q=13,k=4 and q=17,k=2,3,4. Independently searched rational relations among all strict equations and cleared denominators: each new certificate is a four-row identity, recorded in `ap_small_primes.json`:

* q=13,k=4: subtract D(−3,−4), add C(−3,3), subtract C(4,−4), add D(4,3); both D equations use slot 1 and both C equations slot 0. Literal cancellation gives (m+1)(B_3−B_−4)=0; residue difference 7 is a unit.
* q=17,k=2,3,4: subtract D(−4,−5), add C(−4,4), subtract C(5,−5), add D(5,4), with shared slots 1 and 0 respectively. Obtain (m+1)(B_4−B_−5)=0; residue difference 9 is a unit.

These identities are exact in the ring Z/(q^r), no linearization required. Since the displayed differences are units, m≡−1 (mod q^r) for every r≥1. Conversely, integer sets satisfy |x+y|+|x−y|=2 max(|x|,|y|)≤10, so if |x−y|>k then |x+y|≤9−k. Their reduction modulo any proper prime power preserves all cardinalities and covers the product. This strengthens the previous uniform q≥19 result to *all proper primes and all depths*, with projected slope itself forced. It does not constrain arbitrary replacement, bigger fibres, or unrestricted CRT realizability; no B1–B5/global conclusion follows.

Reproduce additional audit:
```
ERDOS_REPO_DIR=/tmp/repo_w79 W79_SOURCE=/tmp/w79/source python3 -B -O independent_differential.py
python3 -B -O extend_ap_small_primes.py
```

Recommendation: T03 PASS for the exact pinned local enumeration and fixed singleton AP theorem. Preserve all other issue #4 global/branch HOLDs.
