# Independent audit of Wave 31–32 lambda split

## Status

The convex split, Scarf polynomial envelope, and independent exact first-moment tail are valid (conditional on the pinned Model-B reference law and inherited rho caps). The specific LP savings for q=11,23 remain **HOLD**: the supplied Wave31–32 ZIP contains only a toy inequality checker, not the state coefficient tables, LP dual multipliers, core IDs for q23 or producer. No numerical LP saving is deducted here.

The original verifier has bare asserts. Running it under `python3 -B -O` prints PASS but suppresses every mathematical guard. Running a second time with asserts enabled reproduces 720 convex-split checks and **5,000** random Scarf/clamp checks (4,716 and 284), not the 49,908 claimed in the pasted report. This is not a substitute for proof or actual LP verification. The q11 and q23 ledger differences are arithmetically consistent: 16,010,823,277,949,048,903,809 and 1,056,050,584,817,594,440,790 scaled units sum to 17,066,873,862,766,643,344,599.

## Exact algebra

For 0<delta<1, x,y>=0 and 0<=lambda<=1 set t=lambda*delta and u=(1-lambda)*delta. Since positive-part is subadditive, $(x+y-\delta)_+\le(x-t)_++(y-u)_+$. Divide by (1-delta). Endpoints lambda=0 and lambda=1 are allowed in this formulation (do not evaluate x/lambda at endpoints). Independence is unnecessary. The naive addition of two full-threshold hinge bounds is invalid: x=y=delta=3/20 gives H(x+y)=3/17 while H(x)+Scarf(y) using the claimed full-threshold second-moment clamp gives 3/68 (indeed the residual's own hinge expectation is zero in this deterministic example).

For threshold t>0 and v in [0,1/(2t)] the quadratic majorant

$$
(z-t)_+ \le tv^2z^2+(1-2tv)z
$$

holds pointwise for z>=0: below t the RHS is nonnegative; above t the difference is $t(vz-1)^2$. Both coefficients nonnegative, so substitute any upper first/second moments M1,M2 and optimize $v=\min(M_1/M_2,1/(2t))$ (M2=0 implies z=0 a.s.). Thus the upper bound is $M_1-tM_1^2/M_2$ on the lower branch, M2/(4t) on the clamped branch. For t=0 simply use M1. Divide by the *original* (1-delta) for the split charge. No assumption that moments are jointly attained is required. Conversely do not substitute an upper mean directly into an expression that is decreasing beyond the clamp.

## Independent tail e>5M: exact rational computation

Run `python3 -B -O w32audit/out/lambda/independent_tail.py /path/to/rho_table.json`. It uses only stdlib and no inherited producer import, no bare assert, no floats. For a prime q, represent every generic exponent with largest prime factor q as e=product(r^v), r<=q with v_q>=1. At each base index i=1,2, use exactly the necessary mod24 branch restrictions from the pinned model. Retain only gcd(ie+1,M)=1, M=35 at q11 and 385 at q13..23 (M's primes are all less than q so no genuine stage-q prime can equal a removed wheel prime). Weight

```math
W(e)=\left(\frac{20}{17}\right)^{[5\mid e\text{ or }7\mid e]}\frac{\displaystyle\prod_{11\le r<q,\,r\mid e}(20/17)}{e}.
```

This is the correct pooled support, not separate D factors on 5 and 7. In each coordinate, the state (r^v mod M,min(v,c)) has finite preperiod and period L. Its geometric mass is $r^{-v}$ for a preperiod state and $r^{-v}/(1-r^{-L})$ at the first occurrence of a periodic state. Enumerate these states explicitly until recurrence, convolve multiplicatively modulo M exactly, and apply the admissible i predicate using the clipped base exponents. For the 5/7 block, scale the convolution by D and restore 1-D at residue 1 to ensure weight one for v5=v7=0. This gives the entire infinite generic sum, no analytic cutoff remainder omitted. Re-enumerate the finite e<=5M set exactly once via a prime-coordinate recursion, trial-division primes through sqrt(10M+1), and test both 2^e=3^e=1 modulo p and minimal joint order by each prime divisor. Subtract the generic finite sum rather than genuine finite sum, leaving exactly the generic tail (genuine tail <= generic tail). Whole-line cap rho(min(v2,4),min(v3,2)) can be incorporated directly before summing, conditional on inherited rho table. This is more precise than multiplying by MAX_RHO=756/383 afterwards.

All five admissible/genuine censuses independently match W21A01; all wheel generic M1 upper ceilings <= archived integer-ceiled convolution values. q11 exact raw tail ceiling = **145782311345274226337/S**, which verifies and slightly tightens W32's reported 145782311345274226380/S. It is a *raw* tail, not the distorted first moment: after max-rho cap it is 287758296023570013343/S, or using the inherited bucket rho table it is 270480973186391610643/S. q11 residual finite set (excluding p={23,67,89,199,397,3169}) + infinite generic tail has conditional charge <=64309290674620496574554/S when paid linearly with 1/(1-delta). This gives a conservative **conditional candidate** total <=91470185241586715132685/S (~0.09147018524) if the Wave31 core upper bound 2194165706697799/80784000000000000 is independently validated. It is below pre-LP q11 107376917705474691759246/S but is NOT a new certified saving because the core certificate is absent. For q13, analogous residual linear charge 68968337556021846326676/S alone exceeds the pre-LP full-stage charge 65161066421517072831985/S, so q13 needs residual second-moment pricing rather than this linear debit.

The refined bucket-rho first moments in all five rows still exceed their respective repaired Scarf clamping thresholds M2/(2delta), hence this improvement alone **does not lower the old stage bounds**. Better tails are useful for split LPs, not a standalone ledger debit.

## Reproducibility needed for q11/q23 LP

Archive stage-specific core prime identities and exact predecessor congruence descriptions, all occupancy-state rows and exact coefficient-generation code, the moment constraints and normalization, exact rational dual column inequalities (including absent events and every offset), nonnegative inequality multipliers, the dual objective, residual first/second moment caps (including generic tail), and the exact threshold split and denominator. Re-verify that the charge replaces exactly one old stage and does not change the uniform clipping pointwise cap on downstream stages. Then run an independent dual verifier with explicit exceptions enabled under -O. The present report validates only algebra and first-moment inputs; no q11/q23 dual or claimed 64/64 replay is available from the ZIP. No global theorem / no Erdős #203 resolution.
