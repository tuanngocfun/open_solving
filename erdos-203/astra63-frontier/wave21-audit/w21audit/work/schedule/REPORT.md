# W21T-01/T-03 independent audit (conditional mathematical scope)

## Replay and attribution

Relocated only absolute input/output paths in producer scripts; used shipped W19/W20 JSON. T01 replay JSON exactly matched. T03 replay reproduced advertised Model II 2.527714 and III 2.566358 at six decimals; 58 numerical fields differ in last binary64 digits (seen deltas shift ~9e-16), ignoring relocated path metadata. These are **diagnostic readbacks**, not new DFT calculation. T01 includes bare assertions and reports no dual vectors from its exact simplex, and its synthetic integer examples round via float before fraction arithmetic. It is not a certificate of a new theorem for the actual sieve.

## Robust causal transfer and exact grid DP

Let fixed-reference nonnegative weighted first/second moment envelopes at a later stage q be sums (or monotone limits) of nonnegative coefficients times monomials in earlier distortions D_r, with exponents 0 or 1 on r>=29. This is the support-union rule in W20A-02 `w_odd_bounds`: the prior bound for an intersection incurs the density cap once for each DISTINCT coordinate, not once per line. The same structure is needed of the analytic suffix. This argument is conditional on the old envelopes being valid, the fixed reference laws (anchors and deletion geometry) being unchanged, and the schedule not changing the populations or geometric coefficients.

For any monomial the ratio after a schedule change is at most
`H_q = product_{29<=r<q} max(1,D'_r/D_r)`.
Nonnegative sum and monotone limit preserve it. Thus old upper moments may both be uniformly multiplied by H_q. This also holds if the old bound was computed as a generic sum minus rigorously proven known-row corrections, provided it bounds the nonnegative underlying row/pair envelope that is rescaled. If a variant uses exponents up to two, replace each factor by max(1,(D'_r/D_r)^2).

The Wave21 Model II uses L1/L2 factors and Model III uses F ratios. These ratios do **not** uniformly transport a filtered sum: for a population whose weights all involve r, the ratio equals D'/D (or squared for a squared-cap model); while for a population where no term involves r it equals 1. Eg r=29, D0=20/17 and D'=40/33: true ratio 34/33 > F_r(D')/F_r(D0)=62288/62073. This is not repaired by calling the ratio conservative or causal. Similarly decreasing D need not shrink a filtered sum. Need explicit moment recomputation with changed weights, or proved control of support-conditional ratios. The same issue affects suffix.

Common-scale Scarf is homogeneous: with unknown truncated first moment m, E X1_{X>d}=m<=u and E X²<=v, C(d;u,v)=max_{0<=m<=u}(m-d*m²/v)/(1-d). For any positive H, C(d;Hu,Hv)=H C(d;u,v). If mu unavailable, BBMST v/(4d(1-d)) is homogeneous. With a fixed head q<=23, the suffix and all later contributions share the robust common factor. For a discrete grid, backwards recurrence
`V_q=min_d{c_q(d)+h_q(d)V_next}`,
where h=max(1,D'/D0), gives the minimum of this conservative envelope; upward rounding at each recurrence using 10^24 ensures safe representability. Since the downstream normalized cost is independent of prefix, no coordinate descent is needed. This is NOT an optimizer of the true DFT objective and NOT a lower bound on the true charge achievable with improved bounds. Unlike the producer Model II coordinate heuristic, there is no approximation of differing L1/L2 Scarf sensitivities.

Actual exact test (python -O robust_schedule.py): 1763/1763 primes [29,15187), checked against independent trial primality, grid d=k/200 for k=1..100, inherited head and suffix. Both power-1 and power-2 robust rescalings choose d=3/20 unchanged at every prime, rounded total 2.839099. This rules out cheap all-support drop-in reweighting as a route to the advertised improvements, not nonuniform schedules with exact moment recomputation.

## Corrected moment-theoretic question: M3 threshold

The producer's continuous no-go only examines an intentionally loose M3 cap 2*M2²/mu. With exact first moment mu and upper budgets v,w for E X²,E X³, Cauchy applied to X^0.5 and X^1.5 gives E X² <= sqrt(mu*w). If w<v²/mu, directed use of this stronger second moment bound improves the support-probability bound. Example mu=1/5, v=1/5, w=1/20 yields P(X>0)>=2/5, rather than mu²/v=1/5; it is attained by mass 2/5 at X=1/2 and 3/5 at X=0. If mu is only an upper bound, P(X>0)>=mu²/v is false (take X=0). Use the unknown actual or truncated m and maximize over its certified range. A second corner case: exact mean=1, exact second moment=1, exact third moment=2 cannot hold (zero variance), despite the scalar Hankel determinant checks in the producer. The approximate epsilon-mass construction is also not by itself an exact witness matching lower moments; when budgets are upper bounds and third budget is slack, the two-point witness suffices.

For the actual charge h(x)=(x-d)_+/(1-d) and truncated Y=X*1_{X>d}, E h(X)=(E Y-d P(Y>0))/(1-d), so the Scarf maximization is legitimate for unknown m. Let m*=min(u,v/(2d)), x*=v/m*. When 0<x*<=1, x*>d, and m*/x*<=1, the two-point law with mass m*/x* at x* and the rest at zero exactly attains Scarf while meeting upper first/second moments. Its third moment equals T=v²/m*=v*x*. A third cap >=T therefore cannot improve the two-moment optimum. Any claimed improvement requires a new rigorous M3 cap <T (necessary, not sufficient for global closure).

Independent exact test moment_gate.py uses conservative W20A02 uniform-mu data (not the formerly unverified stratified rho), and all 16/16 Heavy-16 rows have feasible two-point extremizers. Critical ratios M3/M2 for q=29,31,37 are .3; q=59 .3927589193; q=97 .3632089735. Detailed rational thresholds in moment_gate_results.json. Third moment of the ACTUAL union X in [0,1] has trivial upper M3<=M2 only, insufficient to beat these thresholds.

For a simple cubic envelope, (x-d)_+ <= [4/(27d²)] x³ (max ratio at x=3d/2), so a direct third-moment charge beats BBMST only if M3 < (27d/16) M2, i.e. 81/320≈.253125 at d=.15. A better combined polynomial can use the sharper threshold above.

Next decisive test: independently bound actual stage triple intersections with deterministic CRT rank/valuation and same reference measure; do not infer an M3 upper using independent-Poisson assumptions or equate the weighted first/second bounds with exact integer count moments. For large q, condition by prior valuation/orbit strata and test if triples can be bounded below the rowwise target; only then extend across all stages. No global cardinality-free proof has been obtained here.
