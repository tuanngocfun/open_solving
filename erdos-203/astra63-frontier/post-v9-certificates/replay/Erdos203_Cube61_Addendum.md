# Cube-Branch Stage-61 Addendum: $P^+(e_p) \ge 67$ Witness and Simultaneous Multiplicity Lower Bounds for Erdős Problem #203

**Status:** Standalone post-`v9` addendum prepared for independent audit, kept strictly separate from the released `v9` preprint at commit [`a199917f681b88b694f44e266bd4d7fb02974ae7`](https://github.com/tuanngocfun/open_solving/commit/a199917f681b88b694f44e266bd4d7fb02974ae7) (pending Erdős Problem a Day submission `RRSNZQ`) and from the noncube Stage-7 addendum (`Erdos203_Stage7_Addendum.md` / `D9JRGD`). This note does **not** exclude the full index-$\le 2$ family and does **not** resolve Erdős Problem #203.

**Scope of this file:** historical Cube-61 ledger and original ranking. See [the new audit and strengthened ranks](FRONTIER_REPORT.md) for the joint-anchor certificate.

## 1. Main Statement

Let $\mathcal{P}$ be the finite set of fixed primes $p > 3$ in a finite cover in the specified polynomial-coset hybrid model of Definition 1.1 of the [`v9` preprint](https://github.com/tuanngocfun/open_solving/blob/a199917f681b88b694f44e266bd4d7fb02974ae7/erdos-203/preprint/Erdos203_Preprint_v9_ORCID.pdf), with **cube** $m$. Write $e_p = |\langle 2, 3 \rangle \le \mathbb{F}_p^\times|$, $i_p = (p - 1)/e_p$, and $P^+(e)$ for the largest prime factor of $e > 1$ (with $P^+(1) = 1$).

> **Theorem (Cube-branch stage-61 witness and simultaneous multiplicity bounds).**
>
> In every finite cover in the specified polynomial-coset hybrid model with **cube** $m$, if $i_p \le 2$ for every $p \in \mathcal{P}$, then $\mathcal{P}$ must **simultaneously** satisfy all eight lower bounds below on the number of distinct even-order index-two primes $p \in \mathcal{P}$ ($p \equiv 1 \pmod{24}$, $12 \mid e_p$) with $P^+(e_p) > Q$:
>
> | Threshold $Q$ | Required distinct even-order index-2 primes with $P^+(e_p) > Q$ | Rank-adaptive cutoff prime $p$ |
> | :---: | :---: | :---: |
> | $31$ | $\ge 163$ | $27{,}409$ |
> | $37$ | $\ge 122$ | $25{,}801$ |
> | $41$ | $\ge 74$ | $22{,}153$ |
> | $43$ | $\ge 45$ | $12{,}553$ |
> | $47$ | $\ge 33$ | $12{,}721$ |
> | $53$ | $\ge 16$ | $6{,}673$ |
> | $59$ | $\ge 7$ | $3{,}049$ |
> | $61$ | $\ge 2$ | $1{,}753$ |
>
> In particular, $\mathcal{P}$ must contain at least **$2$** distinct even-order index-two primes with $P^+(e_p) \ge 67$. These eight conditions hold simultaneously (they are nested necessary conditions, **not** disjoint counts to be added together), and there is no upper cap on $e_p$ or $|\mathcal{P}|$.

This strengthens the cube branch of the pinned `even-index-two` certificate (`check_cube40.py` at commit [6d9812ff5674e0a3b10381387673106a1f8aeaec](https://github.com/tuanngocfun/open_solving/blob/6d9812ff5674e0a3b10381387673106a1f8aeaec/erdos-203/astra63-frontier/even-index-two/check_cube40.py)) by extending exact finite-plus-analytic stage accounting through $q = 61$ on top of an upgraded 8-anchor cube base and an exact $q \ge 503$ old-family suffix credit.

## 2. Exact Rational Ledger and Base Construction

All ledger arithmetic is carried out in exact arbitrary-precision rationals (`fractions.Fraction`) anchored to the pinned repository states:

* `v9` preprint release: [`a199917f681b88b694f44e266bd4d7fb02974ae7`](https://github.com/tuanngocfun/open_solving/commit/a199917f681b88b694f44e266bd4d7fb02974ae7)
* `odd-index-two` baseline certificate: [13c5121640b8c70d084457a81f96539b05deb54c](https://github.com/tuanngocfun/open_solving/tree/13c5121640b8c70d084457a81f96539b05deb54c/erdos-203/astra63-frontier/odd-index-two)
* `even-index-two` (`check_cube40.py`): [6d9812ff5674e0a3b10381387673106a1f8aeaec](https://github.com/tuanngocfun/open_solving/blob/6d9812ff5674e0a3b10381387673106a1f8aeaec/erdos-203/astra63-frontier/even-index-two/check_cube40.py)

### 2.1 Starting budget, 8-anchor cube base, and $q \ge 503$ suffix credit

1. **Prior cube budget (`prior_budget`):** From the pinned cube certificate, the starting positive reserve before charging the new even-order index-two stages is

   ```math
   \mathrm{prior\_budget} = \frac{439249602288969640313}{4723920000000000000000} \approx 0.092984132.
   ```

2. **Eight-anchor cube base (`extra_base`):** On the $18{,}432$ cube-punctured cells of $(\mathbb{Z}/144\mathbb{Z})^2 \setminus 3\mathbb{Z}^2$, enlarging the 6-anchor union $`\{5, 7, 13, 17, 19, 37\}`$ ($M_6 = 8{,}760$) to the 8-anchor union $`\{5, 7, 13, 17, 19, 37, 73, 97\}`$ ($M_8 = 9{,}246$) yields a net base saving of $1/256$ in the worst-case budget, compared with charging the two new anchors separately after paying for the $`\{2, 3\}`$-smooth even-order index-two family (verified in `check_cube_anchors.py`: exactly $17$ genuine $`\{2, 3\}`$-smooth even-order index-two primes out of $122$ raw order shapes with $e \le 4 \times 10^6$, plus the exact $`\{2, 3\}`$-smooth tail). The resulting net `extra_base` charge is

   ```math
   \mathrm{extra\_base} = -\frac{28801619501}{743008370688} \approx -0.038763520.
   ```

3. **Old-family suffix credit (`old_suffix_savings.cpp`):** Re-maximizing the $q \ge 503$ old-family suffix over all $36{,}864$ unit shifts in `old_suffix_savings.cpp` (preserving full exactness against the `odd-index-two` schedule) recovers an exact positive credit of

   ```math
   \mathrm{credit}_{q \ge 503} = +\frac{280297286300883}{10^{16}} = +0.0280297286300883.
   ```

4. **Baseline stages $`q \in \{5, 7, 11, 13, 17, 19, 23, 29\}`$ (`baseline_q5_29.log`):** Regenerated deterministically inside `replay.sh` via `make_replays.py` at finite cutoff $D = 32 \times 10^6$, these eight stages consume a combined charge of

   ```math
   \sum_{q \in \{5, \dots, 29\}} C_q = \frac{50860568451233224}{10^{18}} \approx 0.050860568,
   ```

   leaving a reserve of $\frac{88969665708603649605427}{2834352000000000000000000} \approx 0.031389773$ entering stage $q = 31$.

### 2.2 Complete exact ledger ($q = 5$ through $q = 61$)

Across all stages $q = 5 \dots 61$, the total even-order index-two charge is $0.081274262$ ($0.041360569$ from finite genuine pairs plus $0.039913693$ from analytic exteriors). In the upper stages $q = 37 \dots 61$, finite genuine pairs account for only $0.002470603$ (**9.08%**), whereas the analytic exterior accounts for $0.024730264$ (**90.92%**, rising to 94.6%–95.7% at $q = 59, 61$).

| Stage $q$ | Stage Charge (Exact Rational) | Remaining Reserve (Exact Rational) | Reserve (Decimal) |
| :---: | :--- | :--- | :---: |
| $5$ | `4822633460939369 / 500000000000000000` | `205788338028932595708499 / 2834352000000000000000000` | `0.072605074` |
| $7$ | `704456790413247 / 50000000000000000` | `165854767772505246489619 / 2834352000000000000000000` | `0.058515939` |
| $11$ | `4234707158252337 / 1000000000000000000` | `30770423413819683721799 / 566870400000000000000000` | `0.054281232` |
| $13$ | `626741312767177 / 100000000000000000` | `27217612427171136393191 / 566870400000000000000000` | `0.048013818` |
| $17$ | `3879473263759969 / 1000000000000000000` | `125092269331771086310867 / 2834352000000000000000000` | `0.044134345` |
| $19$ | `4338488570654857 / 1000000000000000000` | `112795465574558351063203 / 2834352000000000000000000` | `0.039795857` |
| $23$ | `4307329203554499 / 1000000000000000000` | `20117395686361049942711 / 566870400000000000000000` | `0.035488527` |
| $29$ | `2049377198598057 / 500000000000000000` | `88969665708603649605427 / 2834352000000000000000000` | `0.031389773` |
| $31$ | `3212826543559853 / 1000000000000000000` | `79863384369211693135171 / 2834352000000000000000000` | `0.028176946` |
| $37$ | `4432036365603521 / 1000000000000000000` | `67301433232290622181779 / 2834352000000000000000000` | `0.023744910` |
| $41$ | `4498637812320227 / 1000000000000000000` | `436405681213321297151 / 22674816000000000000000` | `0.019246272` |
| $43$ | `2497340038159367 / 500000000000000000` | `40394028687991005793507 / 2834352000000000000000000` | `0.014251592` |
| $47$ | `3087048575421539 / 1000000000000000000` | `31644246384147815885779 / 2834352000000000000000000` | `0.011164544` |
| $53$ | `1696256290549089 / 500000000000000000` | `22028671564887032875123 / 2834352000000000000000000` | `0.007772031` |
| $59$ | `3283313008646291 / 1000000000000000000` | `12722606772204400686691 / 2834352000000000000000000` | `0.004488718` |
| $61$ | `439079882253683 / 125000000000000000` | `2766551232800473339363 / 2834352000000000000000000` | `0.000976079` |

## 3. Stage Verification ($q = 31 \dots 61$) and Analytical Controls

Each stage $`q \in \{31, 37, 41, 43, 47, 53, 59, 61\}`$ splits into an exact finite C++ census (`check_q31_finite.cpp`, `deep14_q{37..61}_*finite.cpp`, with $D = 64\text{M}$ at $q = 31$ and $D = 32\text{M}$ at $`q \in \{37, 41, 43\}`$ and $D = 128\text{M}$ at $`q \in \{47, 53, 59, 61\}`$) and an exact BigInt/directed-rounding analytic exterior script (`check_q31_analytic_exact.js`, `deep14_q{37..61}_*an.js`). Independent audit reported the following structural invariants:

1. **Max-depth $`\{2, 3\}`$ factor (`45/64`):** The combined anchor/cube-puncture factor $\frac{45}{64} = \frac{3}{4} \cdot \frac{15}{16}$ is applied strictly against the max-depth $`\{2, 3\}`$ denominator (never against a transverse $`\{2, 3\}`$ denominator), preserving soundness across all predecessor configurations.
2. **Conditional $p = 71$ trigger for $q > 7$:** For every stage $q > 7$, the conditional-$71$ factor inflates only the preceding $7$-support, leaving non-$7$ coordinates uninflated while remaining strictly conservative.
3. **Directed rounding and 64-bit safety:** All signed terms in the analytic exterior scripts use outward-directed rounding (`ceil`/`floor` on BigInt scaled integers). At $q = 31$, the typed census through $64\text{M}$ explicitly checks the overflow witness $e = 54{,}835{,}404$ ($p = 109{,}670{,}809$), handled cleanly without integer overflow.
4. **Thirteen-anchor cut (`3/4` replacing `15/16`) on rank-adaptive caps:** For $p = 1{,}129$ ($e = 564 = 2^2 \cdot 3 \cdot 47$, $P^+(e) = 47$), the sharper $13$-anchor cut replacing $15/16$ by $3/4$ is algebraically valid, exhaustively verified, and load-bearing for $`Q \in \{31, 37, 41, 43\}`$. The second branch coded for $p = 1{,}489$ ($e = 744 = 2^3 \cdot 3 \cdot 31$, $P^+(e) = 31$) is algebraically valid as well, but **inactive** for all $Q \ge 31$ (since $P^+(744) = 31 \le Q$).

## 4. Simultaneous Algebraic Punctures in Cube Hybrids

When $m$ is a cube, the cube algebraic cell $3\mathbb{Z}^2$ is removed from the base law, and $m$ may simultaneously be a higher power (such as a $4$-th power / $12$-th power, or an odd $q$-th power / $3q$-th power for one or more primes $q \ge 5$, e.g., $15$-th, $21$-st, or $105$-th powers):

1. **Fourth-power ($12$-th power $m$) puncture:** Already absorbed by the locked $p = 5$ anchor row in the $`\{2, 3\}`$-base construction.
2. **Odd $q \ge 5$ punctures (single or simultaneous):** Because every prime $p \in \mathcal{P}$ satisfies $i_p \le 2$, we have $q \nmid i_p$ for every odd prime $q \ge 5$. Hence every mod-$q$ hit equation is **saturated**, and its projected line in $\mathbb{F}_q^2$ passes through the origin $(0, 0) \bmod q$. By CRT independence across distinct prime coordinates in the product reference law:
   * Puncturing $`\mathbb{F}_q^2 \setminus \{(0, 0)\}`$ strictly decreases the measure of every active depth-$q^j$ ($j \ge 1$) row from $q^{-j}$ to $\frac{q^{1-j}}{q + 1} = \frac{q}{q+1} \cdot q^{-j} < q^{-j}$, and annihilates any pair of congruences forcing $(0, 0) \bmod q$.
   * At reference-deletion stages $`q \in \{7, 11, 23\}`$ (conditional only at $7$), the erased prime has $i_p \le 2$ ($q \nmid i_p$), so its erased mod-$q$ line already contains $(0, 0) \bmod q$; deleting the origin therefore leaves the triggered reference fibre law unchanged.
   * For the rank-adaptive $13$-anchor cut at $p = 1{,}129$, the cut operates on the 2- and 3-primary components of the mod-$144$ base (the prime $13$ has joint order $12$) and remains invariant under simultaneous $3\mathbb{Z}^2$ and $q\mathbb{Z}^2$ ($q \ge 5$) punctures.

For same-direction pairs the finite scorer uses a single maximum-depth row cap, not the exact pair mass. Exact deep intersections can increase on a puncture, as `check_puncture_control.py` demonstrates. The stage majorants, analytic exterior bounds, and rank-adaptive caps hold uniformly under any combination of simultaneous algebraic punctures compatible with cube $m$.

## 5. Rank-Adaptive Multiplicity Lower Bounds

Given the exact remaining reserve $R_Q$ after charging all stages up to $Q$, `check_combined_rank_adaptive.py` greedily accumulates the largest possible per-prime contributions from even-order index-two primes with $P^+(e_p) > Q$ until the reserve $R_Q$ is reached or exceeded, certifying the minimum number $K_Q$ of distinct primes required (exact outputs from `combined_rank_adaptive.log`):

| Threshold $Q$ | Min. Primes $K_Q$ | Exact Reserve $R_Q$ | Reserve Margin | Rank Cutoff $p$ | Rank-Cap Fraction |
| :---: | :---: | :--- | :---: | :---: | :---: |
| $31$ | $\ge 163$ | `79863384369211693135171 / 2834352000000000000000000` | `3.4437e-05` | $27{,}409$ | `15 / 255808` |
| $37$ | $\ge 122$ | `67301433232290622181779 / 2834352000000000000000000` | `7.4223e-06` | $25{,}801$ | `5 / 71552` |
| $41$ | $\ge 74$ | `436405681213321297151 / 22674816000000000000000` | `1.9772e-05` | $22{,}153$ | `3125 / 33493824` |
| $43$ | $\ge 45$ | `40394028687991005793507 / 2834352000000000000000000` | `9.9385e-07` | $12{,}553$ | `15 / 117152` |
| $47$ | $\ge 33$ | `31644246384147815885779 / 2834352000000000000000000` | `1.7686e-05` | $12{,}721$ | `375 / 2225152` |
| $53$ | $\ge 16$ | `22028671564887032875123 / 2834352000000000000000000` | `1.7311e-04` | $6{,}673$ | `125 / 462592` |
| $59$ | $\ge 7$ | `12722606772204400686691 / 2834352000000000000000000` | `1.3141e-04` | $3{,}049$ | `75 / 160528` |
| $61$ | $\ge 2$ | `2766551232800473339363 / 2834352000000000000000000` | `1.1234e-04` | $1{,}753$ | `25 / 31536` |

## 6. Deterministic Replay, Hygiene Audit, and SHA-256 Manifest

From the extracted review bundle `Erdos203_Cube_Swarm_21.zip` (archive SHA-256 `8254d15cdd3ab65579b84b7937ce051588fdb7460f8f142709176d9eaa5c2fc6`; requires `g++`, `node`, and Python 3.10+ standard library):

```sh
bash replay.sh
```

The original digest above is for the pre-patch archive. The separate `SHA256SUMS` in the patched bundle covers the current files. Run `bash replay.sh` from the extracted package; it regenerates and checks the logs in a temporary directory. This is computational verification, not a Lean certificate or a public review verdict.
