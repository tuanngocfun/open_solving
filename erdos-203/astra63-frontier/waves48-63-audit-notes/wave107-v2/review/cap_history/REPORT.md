# W107 v2 historical certificate replay council

Both `-B` and `-BO` were run against each of five shipped certificate JSONs with the stock Track6 entry point. All 10 returned exit 0; corresponding logs were byte-identical. All use actual finite cap subsets of the pinned 60k pool. Checked all anchors independently for largest prime divisor of assigned order, and all satisfy triangular order condition.

| Certificate | Raw → residual | Anchor coordinates / primes | Exact worst (decimal) | Margin |
| --- | --- | --- | --- | --- |
| 50000 original | 7871 → 2200 | 20 / 266 | 0.984254565641 | 0.015745434359 |
| 52000 original | 8148 → 2247 | 20 / 262 | 0.986080612419 | 0.013919387581 |
| 55000 original | 8586 → 2333 | 20 / 258 | 0.989290223233 | 0.010709776767 |
| 60000 original | 9299 → 2538 | 21 / 286 | 0.998189985746 | 0.001810014254 |
| 60000 fresh LP | 9299 → 2538 | 21 / 286 | 0.998148451074 | 0.001851548926 |

Exact fractions for every orbit in individual logs. Importantly the older 60k certificate is ALREADY strict; the fresh LP merely improves the same-cap absolute bound by about 0.000041534672. The old optimizer is not a failed certificate. The 50k result in the shipped package differs from the prior informal 0.983567901293 claim; it still improves prior preflight 0.998403599736. No inference that the 60k cap is maximal.

## Numerics and reproducibility

The LP and greedy anchor search use numpy/scipy and floating-point scores as discovery heuristics. The verifier does not trust those scores: exact integer nonnegative weights sum to D; forbidden mass is zero; per-direction caps and A/B/C computed with Fraction; require A,B<=1; exact max checked against rational numerator/denominator strings. Fresh LP generation itself is not clean-room reproducible from this ZIP because optimize_mod36 import is missing (as is the corresponding prior optimizer dependency); exact certificate replay is self-contained and doesn't need the optimizer. Neither stock verification default nor this task recomputes complete gcd census; defer this independent completeness check to the census council. Generic CLI remains HOLD for known malformed scope/anchor acceptance; actual five certificates scoped RELEASE contingent on census completeness.
