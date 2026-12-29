# Wave 83 T05 independent audit and AP extension

**Scoped PASS.** Source T05 was executed under Python optimized mode at pinned W82 head: 15/15 checks, 98,356 ms, zero errors. Independent alternate width128 exact subset solver reproduced 262,144 low configurations, 2,395 after safe pruning, K>=2136, offset 7932978877/13676562900, deficit 38921423/13676562900 at K=2135. The multi-atom debit is safe only under inherited maximal cofactor prime-power law, verified pairwise coprime atom family and all-subsets inequalities, fixed pure depth>=2 G1/G2 mass model and pinned capacity table. This is not a global Erdős obstruction; width1024 unfiltered mass bound 12096 is already stronger numerically. Fresh source verified the 128 q13 rows. The independent alternate small-prime AP solver reproduced 2040/92/0 and 15564/1102/18 exactly.

## q17 certificate gap

T05 verifies contradiction coefficients and reported covers, but its original certificate row check does not explicitly prove every term is a mandatory C-only pair in the named cover. This is a verifier weakness, not an observed invalid result. Independent `q17_cert_membership.py` checked every term of every submitted certificate: 4,330 valid terms on all 224 covers, zero ineligible rows, duplicates or invalid contradictions. Source can strengthen this invariant directly. Orbit comparisons 8 strict drops, 9 ties and 3 upper-only remain scoped, not unrestricted optima.

## New all-large-prime AP theorem (fixed projections and singleton lifts)

For every prime q>=23, take projected A=B=[-5,5], C=[k-9,9-k], D=[-k,k], k=1..4, and keep singleton A,B,C,D slots with **zero, one, or two new distinct projected output labels**, retaining all original projected labels. At modulus q² and slope m=-1+qt with t nonzero mod q:

- No zero- or one-addition cover exists in any k.
- Exactly four two-addition projected families exist, all k=1 and both labels C: (-10,-9),(-10,9),(-9,10),(9,10), using signed representatives.
- Every one of these four families works for every nonzero slope digit. Thus per q the exact two-addition full-cover count over k=1..4 and nonzero t is 4(q-1), not counting the number of assignments of individual lifts.
- The exclusions persist at every depth r>=2 with first digit t nonzero, since any deeper singleton cover projects to q². The four explicit constructions work at all depths for all slopes m≡-1 mod q. No claim of exclusion for slopes with t=0 mod q but higher digits nonzero.

Proof. For q>=23, signed sums and differences in [-10,10] are injective mod q. Only 22 new labels can affect the A×B cover: each family has 21 possible signed values and the original combined C+D cardinality equals 20. Every other label is inactive, so removing inactive additions changes nothing. There are 1+22+C(22,2)=254 active subsets for each k. Since there is no carry with signed representatives, high-digit equations of C-only pairs have RHS 0 and D-only pairs RHS -t b. Multiply every unknown by t^{-1} in F_q to reduce all mandatory rows to t=1. For 1012 of 1016 subsets, exact rational elimination gives a nonzero **integer** linear combination of mandatory equations with all variable coefficients zero and RHS in ±{1,2,7,8,9,10}. This combination is a contradiction for every q>=23 (possible exceptional prime divisors only 2,3,5,7). The reproducible script directly checks integer zero left side, nonzero RHS and all four exceptional constructive cases. The full certificate shards provide the integer terms relative to the actual named mandatory pair and projection. The remaining four subsets are genuine covers: choose integer A=B=[-5,5], C=[-8,8] plus either listed pair; exactly three input pairs have sums outside C. Put D equal to their three a+m b values mod q^r. These have distinct mod-q projections -1,0,+1, and all other pairs have C-covered sums. A,B,C are singleton distinct mod q as claimed. Direct exact symbolic modular solver independently confirmed all counts at q=23,29,31,37,41,101, including inactive-label multiplicities.

This theorem is scoped to retaining the AP base projections, new distinct projected output labels, singleton fixed projections, and the nonzero first slope digit for lower bounds. It does not handle non-singleton input/output lifting, replacing projections, non-AP shapes or arithmetic-prime assignment/global CRT.

## Reproduction

From this folder, with CHECKOUT pinned at W82:

    python3 -B -O m6_alternate.py CHECKOUT > m6_alternate.json
    python3 -B -O ap_alternate.py > ap_alternate.log
    python3 -B -O q17_cert_membership.py CHECKOUT > q17_cert_membership.json
    python3 -B -O ap_large_prime.py > ap_large_prime.log
    python3 -B -O ap_all_large_prime.py > ap_all_large_prime.log

The last command generates the 212,914-byte full JSON file whose SHA-256 is pinned in ap_all_large_prime_summary.json; published k1..k4 shards preserve all 1016 rows in smaller files. No private data or external writes. Global issue #4 stays open.
