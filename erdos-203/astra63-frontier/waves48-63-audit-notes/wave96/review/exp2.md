# W96 Exp2 — exact rational Farkas gate

**PASS for arithmetic; HOLD for model equivalence and new frontier claims.** The routine checks the correct Farkas implication for the stated primal $Ax\le b,\ x\ge0$: if $y\ge0,\ y^TA\ge0,\ y^Tb<0$, then $0\le y^TAx\le y^Tb<0$, impossible. The nonnegative-variable restriction is essential. With unrestricted (x), e.g. (A=[1], b=[-1]), (x=-1) is feasible, although (y=1) meets this verifier's dual inequalities. The CLI accepts only a matrix/right-hand-side/multiplier/certificate identifier, and accurately labels `model_equivalence_certified: false`. It proves infeasibility of a supplied mathematical instance, not that the supplied instance represents the Erdős cover.

## Independent evidence

The checked-in proposed oracle `exp2_oracle96.py` checks candidate duals by independently clearing all denominators to integer rows, and determines primal feasibility via exact Fourier–Motzkin elimination (including original nonnegative-variable constraints). Executed via `python -BO exp2_oracle96.py /path/to/w96/input`:

| Cases | Count | Valid duals | Feasible primal instances (including repeated matrices) | Mismatches |
| --- | ---: | ---: | ---: | ---: |
| One variable / two rows, all coefficient and multiplier choices in {-2,-1/2,0,1/2,2} | 15,625 | 1,208 | 8,375 | 0 |
| Two variables / three rows, seed 96 | 6,000 | 163 | 3,088 | 0 |
| Total | 21,625 | 1,371 | 11,463 | 0 |

No accepted dual contradicted a feasible primal. All arithmetic is exact Fractions / integer elimination. Stock selftest 5/5 under both -B and -BO. Actual live CLI additionally accepted (A=[[1],[-1]], b=[0,-1], y=[1,1]) with yt_b=-1 and exit 0; rejected (b=[1,-1]) with yt_b=0 and exit 1. The ordinary strict ASCII rational/dimension/bounds checks remain active under optimization.

## Why this does not yet solve the next finite cases

For complete prime-order pools with $e_p=|\langle 2,3\rangle\bmod p|$, the basic target-choice LP has nonnegative variables $x_{p,c}$, exactly-one constraints `sum_c x[p,c]=1`, and coverage constraints for every grid point. Setting every $x_{p,c}=1/e_p$ satisfies every cover constraint whenever `sum_p 1/e_p >= 1`, since each point determines exactly one required target per prime. Therefore no valid Farkas certificate can prove infeasibility of that unstrengthened LP at periods 55,440 / 65,520 whose exact sums are respectively 21493/18480 and 4519/4095 (>1). The verifier itself has not proved the model equivalence or derived stronger inequalities. A proof of the restricted integer model must be separately tied to the complete exact prime/order census and its finite grid.

Ranked next directions:

1. **Highest near-term priority:** authenticated restricted-point integer SAT with exact full prime/order pool, an explicit incidence matrix generated from the definition, proof replay and independent point/prime membership verification. A valid UNSAT proof for a subset of necessary coverage constraints rules out the whole cover. W96's small L=12 method is a useful starting point, not proof for other periods.
2. **Next:** derive valid combinatorial capacity cuts from pairwise/block intersections and prove their validity under the one-target-per-prime constraint. Solve strengthened rational LP and check Farkas certificates only after exact binding to that derived model.
3. **Lower priority:** expand generic LP certificate parser/infrastructure. Arithmetic is already strong; more unauthenticated matrix checks cannot bridge the main mathematical gap.

No new finite exclusion; retain 160/557, do not treat arithmetic PASS as Issue #3/#4 closure or merge approval. All material here is finite mathematical verification only.
