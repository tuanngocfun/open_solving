# Exact analytic bad-tail correction with a fixed genuine partner

**Scope:** conditional same-law Model B generic pair envelope (Wave 30); not a proof of Erdős #203 or the full global bound. The pilot is a reproducible, infinitude-covering alternative to adding finite smooth-order shells. The inherited `rho_table.json` is the only numerical law input.

Let q be a stage prime, f a genuine admitted head order, and $v_r(f)=b_r$. Let e be a generic candidate order, with largest prime factor q and exponents $a_r=v_r(e)$, and $`i\in\{1,2\}`$ an allowed index branch. The inherited generic pair kernel is

```math
\begin{aligned}
K(e,f)={}&\rho(\min(\max(a_2,b_2),4),\min(\max(a_3,b_3),2))\\
&\times 2^{-\max(a_2,b_2)}3^{-\max(a_3,b_3)}\\
&\times [5^{-\max(a_5,b_5)}7^{-\max(a_7,b_7)}D^{1[a_5+a_7+b_5+b_7>0]}]\\
&\times\prod_{\substack{11\le r<q\\r\ \mathrm{prime}}}D^{1[a_r+b_r>0]}r^{-\max(a_r,b_r)}\\
&\times q^{-(a_q+b_q)},\qquad D=20/17.
\end{aligned}
```

This is exactly the positive gcd-convolution kernel used in W30/S5: both e and f have q support; the q-coordinate weights multiply, unlike predecessor max-exponent weights. Pooled 5/7 distortion occurs exactly once even on exclusive supports. There is no DP1 or h57 shortcut.

Take trial prime ℓ distinct from 2,3,5,7,11,q; set M=385ℓ, U≥ℓ. Retain all e>U with $\gcd(ie+1,385)=1$ and $\ell\mid (ie+1)$. The latter condition proves compositeness because i e+1>ℓ. The condition is solely a residue test modulo M, so the total mass across **all** such exponents before the restriction e>U is an exact rational residue sum. Finite e≤U terms are then subtracted exactly (including possible prime ℓ itself). For each factor r, the local residue distribution is

```math
L_r(z)=\sum_{\substack{a\ \mathrm{in\ permitted\ range}\\r^a\equiv z\pmod M}} w_r(a),
```

with w_r from K. Split at max(1,b_r) and further branch/rho thresholds. Past the split the ratio $w_r(a+t)/w_r(a)=r^{-t}$. Since M is squarefree, the residue sequence is periodic past exponent zero for $r\nmid M$ and past exponent one for $r\mid M$. With residue period t, a residue class of exponents has exact mass $w_r(a)/(1-r^{-t})$. For M=5005, t divides lcm(4,6,10,12)=60. Thus each local distribution is finite and exact. Multiply distributions by modular residue convolution (a one-dimensional array, not the general 2D DFT). In the even-coordinate factors, use a2 bins 0,1,2,3,≥4 and a3 bins 0,1,≥2 so both branch eligibility and the clamped rho multiplier are constant inside each bin. If f lacks 5/7 support, apply the pooled D separately to rows with at least one factor; equivalently D times all mass minus (D−1) times rows with both exponents zero. If f already has either support, multiply all by D.

The admissible residue mask is exact, every local series is absolutely convergent (finite prime set, rational geometric tails), and all operations use integer/Fraction arithmetic without rounding until final floor. In particular the finite debit is not a lower estimate: its exact value is subtracted. For fixed f, ordered-pair deduction is twice the remaining mass, and charge deduction is $C_q q^2/2$ times the ordered-pair deduction, rounded downward. A collection of distinct genuine head primes/orders can be summed because pairs have exactly one tail and one genuine head endpoint. If several partners share the same joint order, count each genuine row once; it is the prime/index row, not order alone, that identifies an endpoint.

## No double-subtraction rule

Use U=400M after the existing 100M..200M and 200M..400M shell credits. The new pairs always touch an endpoint e>400M and a genuine partner f≤100M. Therefore they cannot overlap the old bad-head corrections with an invalid endpoint e≤100M, the finite shell deductions (both endpoints ≤400M), or genuine-head geometry corrections (both genuine head endpoints). The positive omitted terms have the old bad-head endpoint, so also do not overlap. This claim requires all previous credits to have those supports; any future credit touching the same endpoint sets invalidates simple addition. For several trial divisors ℓ, define disjoint first witness (all earlier trial divisors fail) or use exact inclusion–exclusion; alternatively take the maximum separately proven single-ℓ correction. Do not add overlapping trial masks.

## Reproducible pilot

From this directory or any working directory:

    python3 -B -O analytic_single_partner.py 29 59 58 13 400000000 2
    python3 -B -O analytic_single_partner.py 29 59 58 13 400000000

First invocation caps every exponent at 2, sets U to the complete finite product bound and compares the residue sum to direct shape enumeration. Exactly 920 selected candidate rows; full rational equality and zero tail. Second invocation removes exponent truncation: q=29, partner p=59 with joint order 58, ℓ=13, U=400M; 1637 admitted finite bad-mask rows; exact ordered moment deduction floor at scale 10^24 is 409220813383209855, corresponding charge floor 910000485222957209 (about 9.1×10^-7) for **one genuine partner**. This is small; the principal value is a rigorously infinite extension rather than enlarging a finite cutoff. It is not inserted into a global ledger. Before adding, regenerate/check same-law remaining stage budget, and verify full provenance of the inherited rho and generic envelope.

## Scaling and priority

For fixed ℓ=13 and q, local distribution tables depend on partner valuations. Cache tables indexed by r and partner valuation, prime-power branch bins, and residue. A full pass for all genuine partners presently has high cost (large exact denominators and repeated residue convolutions). Next pilot: group genuine partners by their valuation vectors and reuse shared prefix products across a trie; consider fixed-scale outward interval arithmetic with rigorously bounded finite subtraction only after proving exact reference parity. ℓ=17 increases M=6545 and λ(M)≤240; prioritize ℓ=13 or ℓ=19 only after measured mass-vs-compute evaluation. This approach does not solve the main gap: with the prefix near 1 and the remaining global upper budget >1.3, even flawless sieve improvements are secondary to stronger conditional stage geometry.
