# W84 T03 local lifting council audit

**Scoped PASS; Issue #4 remains OPEN.** The W84 submitted T03 reported 11/11 checks in its fresh independent source replay. The known local lifting proof is independently recomputed in `cover_peer_w84.py` from integer sets, not inherited counters.

The relevant model has projected A = ±1,…,±4, B = −5,…,5, C = 0,±1,…,±4,±6,±8 and D = ±1,±3, with fixed projections, a common modulus q^r, q≥17 prime, r≥2, m≡−1 mod q but m not congruent to −1 modulo q^r. At q=17 the sums ±9 wrap to ∓8, so the C-only/D-only/both counts are 60/14/14 and the forcing rectangle count 16; for q≥19 the counts are 60/16/12 and 22. No wrap occurs for q≥19 because differences of a possible sum and C value are bounded by 17, and of a difference and D value by 12.

For a forcing rectangle with diagonally opposite mandatory singleton output labels from alternating C and D families, the sum/difference equalities imply (m+1)(B_b−B_b′)=0 mod q^r. The second factor is a unit since projected B labels differ. This contradicts nontrivial tilt. Thus every rectangle must touch an expanded output label. Exhaustive incidence checks of 17+136+680=833 choices of one, two or three labels leave an intact rectangle, and the unique four-label hitting set is all four D labels. These are label omissions, not single equation omissions.

The 60 mandatory C-only equations (same across q) have no carry when written in high-digit variables. A 29-column square minor using different free anchors B_-5, B_-4, C_-8 has exact determinant ±1. The affine parameter matrix annihilates all 60 rows, and its three-anchor minor is also unimodular. Therefore the entire kernel over every Z/q^(r−1) consists of affine lifts A_a=u a+qα, B_b=u b+qβ, C_c=u c+q(α+β), with u≡1 mod q a unit. The two wrapped q17 alternatives cannot equal their C singleton because the difference is ±17u, nonzero mod 17^r.

The sixteen remaining integer pairs have difference label multiplicities 3,5,5,3. Distinct B projections within each group differ by units and the resulting D lifts differ by u(m+1)(b−b′), nonzero mod q^r. Exactly 16 D slots are necessary and sufficient with fixed singleton ABC, hence sharp 29 family-labelled output slots. The integer A,B,C witnesses with all sixteen induced D values attain the bound, also when the first nonzero tilt is delayed.

A corollary with singleton A/B but C/D multiplicities allowed: at most 21 slots permits at most four expanded labels above the original 17. With no hitting set of size ≤3, the only possible four are all D, leaving C singleton. That forces 29 slots, contradiction. Hence ≥22 is necessary, not proved attainable. Replacing projections, adding new projected labels, input multiplicity, and global prime-label/CRT feasibility remain outside this local corollary. No global exclusion follows.

Replay:
```sh
python3 -B -O cover_peer_w84.py > cover_peer_w84.json
```
