# Independent Council — additive variable-delta transfer

**Verdict:** The suffix-only schedule is conditionally sound and independently replays the entire numerical charge. The combined 2003 schedule is also a sound *transfer theorem* given the inherited W24 Model-B static pair-envelope bounds, which have not been independently regenerated end-to-end in this audit. Neither changes the scope of the pure/index<=2 model or proves a global budget <1. Neither is promoted to RELEASE.

## 1. Why the previous Euler-ratio argument does not suffice
A restricted pair moment after wheel/census/affine filtering is not necessarily a factored product. Multiplying the old reduced moment by the ratio of two unfettered Euler products can undercount. W33's explicit genuine-pair witnesses already establish failure of the pointwise inequality. This council examines a different additive argument and does not rehabilitate the original reported 2.134626.

## 2. Static envelope and positive increments
For a fixed stage q, the raw majorant is a positive sum over generic pairs of allowed (order, index) shapes with highest prime factor q. Its ordinary predecessor factors r<q, r>=5 are $r^{-\max(v_r(e_1),v_r(e_2))}D_r^{1_{r\mid\mathrm{lcm}(e_1,e_2)}}$. The 2,3 component is a fixed rho cap; the stage q itself contributes $q^{-v_q(e_1)-v_q(e_2)}$. Thus the q-series is $(q-1)^{-2}$. Apply the wheel restrictions to each pair. Model B multiplies the old generic weight by the fixed attenuation lambda57=17/20 when both 5 and 7 are active in the pair support and by 1 otherwise. For genuine head pairs the additional affine cap can be represented as the minimum of generic rho and a more precise static 2,3 lift bound. Invalid generic rows are removed, not negatively weighted.

The formula used by the inherited W24C03 audit is $Q_{\mathrm{surv}}^B=(Q_{w,\rho}-(3/20)Q_{w,\rho}^{(35)})-(C_\rho-(3/20)C_\rho^{(35)})-\mathrm{aff}^B$. Each deduction has a fixed positive support interpretation. Its validity as a bound on the static pair envelope is an inherited assumption. W19A04's affine savings inspect the same directions/2,3 lift geometry and old odd multiplicative weight; the underlying geometric gap is independent of changes to D_r for r>=2003. The W24C03 positive-state formula supports this interpretation, but no full W24 producer regeneration was performed.

Let w_old,w_new be unattenuated generic pair weights, and b in [0,1] the fixed restriction/cap attenuation (zero for inadmissible/invalid rows). For D_new>=D_old, w_new>=w_old; hence $\sum b w_{\mathrm{new}}\le\sum b w_{\mathrm{old}}+\sum(w_{\mathrm{new}}-w_{\mathrm{old}})$. This is an additive increment, not a ratio applied to a filtered sum. The increment can retain a fixed wheel multiplier: the distribution of valuations at small primes <=1009 and the base rho/branch weights are unchanged, and all factors from changed primes are units mod385. For each fixed higher-prime valuation pair, use the inherited max-unit-pair wheel bound before integrating the higher-prime positive increment. This gives $`C_{\mathrm{eff}}\,\mathrm{WHEEL}\,(P_{\mathrm{new}}-P_{\mathrm{old}})/(q-1)^2`$, where P is the unrestricted ordinary Euler product over 5<=r<q. The W19A08 code's weighted per-branch max-unit normalization fits this argument. No improvement from R is needed for the increment.

This establishes the transfer theorem if each old precharge m_q really bounds the static envelope, not merely the true moment via cancellation in the old probability law. The source supports that intended interpretation, and its separate old charge scaling by 100/51 is independently checked for all stages. The theoretical soundness of all archived W24 numerical rows is not newly established. If the static envelope assumption is withdrawn, hold the combined reduction; suffix-only remains the easier independent transfer.

## 3. Suffix transfer and analytic infinity
For q>=15187 the stages are fully recomputed, no dependence on previous finite restricted stage repricing. Model-B factor R was derived as a uniform bound over all 240^2=57,600 unit multipliers modulo385, after conditioning on the two low-prime base factors and branch indices. All remaining factors (at other primes) are units modulo385. For each fixed such pair of factors the exact low 5/7/11 factorization and R remain unchanged. Therefore multiplying the inherited WHEEL_1009 uniform Model-A bound by R is justified even with D changed at r>=15187 (or >=2003), conditional on original WHEEL/R certificates. For q in these ranges no candidate prime equals a removed wheel prime. The archived rho and branch base cap were independently recomputed from the 2/3 geometric buckets: 63/4 unweighted and 11770945995591419762/420616723037386655 weighted. This is arithmetic validation of the inherited rho, not a fresh all-offset rho proof.

Let x=1/r. For 0<=D<=4/3,

$$
F(r,D)(1-x)^4\le F(r,4/3)(1-x)^4=1-x^2(10-8x+x^2)/3<1.
$$

With delta_suffix=1/4, D=4/3 after the 50M cutoff, the product majorant thus fits the fourth power of a Mertens product. Rosser–Schoenfeld (1962), Theorem 7, equations (3.25) and (3.26), primary PDF https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf gives the ratio bound (579/577) log(t)/log(X) for t>=X=50,000,000, using ln X>17. The latter follows from e<11/4 and 11^17<X*4^17. Hence future Euler product <= P(X)*(579/577)^4*(ln(t)/ln(X))^4. Replace prime q>X by all integers, use 1/(q−1)^2 <= (X/(X−1))^2/q^2, and bound decreasing summand by integral from X. Exactly:

```math
\int_X^\infty\left(\frac{\ln t}{\ln X}\right)^4t^{-2}\,dt=\frac{1+4/L+12/L^2+24/L^3+24/L^4}{X},\quad L=\ln X>17.
```

Using 17 in denominators gives a strict rational upper bound. This is a tail of a full positive envelope, not an average multiplicative transfer on reduced rows.

## 4. Independent numerical replays, S=10^24
- Full-integer sieve (not producer odd sieve): 3,001,134 primes through 50M. Suffix-only schedule q>=15187 delta=1/4 gives product 4491333247633288510935531466/S, raw finite sum 3690606528024770897682/S, analytic remainder 116761746065995790815/S, suffix **67701929467963067176265/S**, savings **25815059464699886305633/S**, old conditional global minus suffix plus replacement **2298018205745398294564576/S**.
- Finite q=2003..15173, delta=3/10: independent rows exactly all 1469 stages, directed Fraction recurrences, old sum 256530600160071372519178/S, new sum 170512309582024302560838/S, additive raw increment 12399733967264014166113/S. The corresponding suffix with earlier predecessor changes is 80826227148156946724229/S, independently regenerated. Combined conditional global 2225124212847545104154200/S.
- Both exact totals match the proposed repair. Neither relies on a pointwise Euler *ratio*.

Run from the workspace with the archived W24 and rho files:
```sh
python3 -B -O verify_ceff.py
python3 -B -O finite_reprice.py
python3 -B -O combined_suffix.py
```
All scripts use integer/Fraction checks with explicit failure, not optimize-disabled assertions. The full-array sieve has ~50MB resident bytearray plus temporary slices.
