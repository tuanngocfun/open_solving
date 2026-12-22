# Weighted within-stage factorial collision lemma

Let a stage q use a uniform q-adic fibre (or a reference for which the stated per-row cap is separately certified). Each physical prime row j has local depth v_j >= 1 and lower-coordinate trigger I_j in {0,1}. If its conditional hit mass is at most q^{-v_j} I_j, put w_j=q^{1-v_j} I_j∈[0,1]. By the union bound, α≤min(1, (Σw_j)/q).

Write δ∈(0,1), a=qδ, k=floor(a)+1, and choose an integer t with 2≤t≤k. For a finite row set, let e_t(w) be the t-th elementary symmetric polynomial in its weights. Then
```
hδ(α) = (α−δ)_+/(1−δ) ≤ C_t e_t(w)
n* = max(k, floor(t a/(t−1)))
C_t = (n*−a)/(q(1−δ) binom(n*,t)).
```

Proof: for fixed s=Σ w_j, move any two fractional weights to the boundary of [0,1] preserving their sum. In e_t, their individual terms enter only via (w_i+w_j) e_{t−1}(remaining) and w_i w_j e_{t−2}(remaining), with nonnegative coefficients. The product decreases toward a boundary; hence a minimum occurs at floor(s) ones, one fractional residue and zeroes. Thus e_t ≥ binom(floor s,t)+(s−floor s)binom(floor s,t−1). If s≤a the target is zero. Otherwise consider the positive-part bound without the min(1,s/q) cap (dropping it can only enlarge the upper bound). On each interval between integers, the ratio of the linear numerator (s−a) to the linear packed lower bound is monotone or constant. In the first fractional interval where the denominator is zero at its left endpoint, the threshold a≥t−1 ensures the ratio is maximized at its right endpoint (constant in the equality case). At integer n≥k, the ratio increases through n+1 exactly when t a ≥ (t−1)(n+1). The displayed maximizing integer n* follows, including the integer tie case. Empty or fewer-than-t row sets cannot exceed the threshold. Taking expectations under the SAME prior law proves a weighted factorial-moment upper bound, with no Poisson assumption or independence. For finite covers the result is finite algebra; a cardinality-free envelope must still establish summability of the weighted intersections and explicit tail bounds. In a nonuniform q-reference use separately valid local caps, not automatically q^{-v_j}.

Example q=29, δ=3/20: C_2=73/13804, C_3=33/9860. The exact Fraction regression enumerates 24,576 fractional vectors. The pencil counterexample has enough participating rows to survive this test; the lemma does not assert that every fibre has a small collision rate.

For an omitted remainder, split δ=δ_H+δ_T and apply
(α_H+α_T−δ)_+≤(α_H−δ_H)_+ +(α_T−δ_T)_+;
both charges are divided by original 1−δ. Bound the finite part by the displayed lemma and the remainder by a separately certified moment estimate. Choosing caps or thresholds must not change the reference law or downstream distortion. No numerical new B0b bound from this lemma is yet claimed.

## Fixed-stage absolute convergence (bounded index)

For index≤K, each order n=q^a d has at most K physical primes. Given t rows, their prior hits imply for every prior prime r a coset at depth max_i v_r(d_i). Uniform density is at most r^{-max}; under a separately certified finite distortion cap H_q multiply by H_q. Thus
E e_t(w) ≤ H_q K^t/t! (q/(q−1))^t ∏_{r<q} Σ_{m≥0}((m+1)^t−m^t) r^{-m}.
The product is finite for fixed q; the q-depth tail contributes at most fraction 1−(1−q^{−A})^t of the analytic tuple envelope upon cutting each q-depth at A. For prior r, truncate the max-depth series exactly; subtract the retained rectangular product from the full envelope to avoid double counting. This demonstrates convergence, not a tight cap. Uniform control as q grows must use explicit prime-product estimates or calibrated finite wheel, not the fixed-q statement alone.

For one prior odd coordinate with a valid support-union cap D_r, replace the local moment factor L_t(r) by 1+D_r(L_t(r)−1). L_t(r) = A_t(1/r)/(1−1/r)^t, Eulerian numerator A_2=1+x, A_3=1+4x+x², A_4=1+11x+11x²+x³. Coefficientwise L_t≤(1−1/r)^{−(2^t−1)} for these t; 1+D(L−1)≤L^D for D≥1. With D≤20/17 integer exponents B_t=4,9,18 suffice. An elementary explicit estimate for the prime product at x≥3 is ∏(1−1/p)^{-1}≤e^4(1+ln x): compare s=1+1/ln x factors (log ratio ≤2∑ log p/p /ln x≤4, from factorial and θ(x)≤x ln x), and ζ(s)≤1+ln x. For q≥15187 and δ=.15, C_t ≤1/binom(k,t) ≤t!(2/δ)^t q^{-t}. Thus a convergent upper envelope for the whole suffix follows from the positive integral of (1+ln x)^B_t/x^t, times the explicit constants 2^t(2/δ)^t (Q/(Q−1))^t D0 e^{4B_t}. Since the envelope is decreasing there, use integral starting at Q−1; integration by parts terminates after B_t+1 terms. This is only a loose analytic fallback.

**Numerical falsification of usefulness:** exact lower bounds on this *upper-envelope formula*, even restricting 15187≤q≤30000, are .172047476681 (t=2), 1.152044810884 (t=3), 5142.276327960384 (t=4), at scale 10^12. majorant_floor.py replays the integer calculation. These are not lower bounds on true charges. All are too loose to improve the W19 suffix ~.10. Focus t-way geometry on finite head and use existing tighter suffix rather than replace it with the crude higher-moment product.
