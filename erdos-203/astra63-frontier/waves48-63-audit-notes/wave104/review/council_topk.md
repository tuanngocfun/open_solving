# Council vote: release conditional Track 1 arithmetic; HOLD global exclusion

- Independent finite receipt matches all four supplied rows in every reported threshold/fixed-list/count field. The three complete base supports have direct GMP GCD receipts and exact prime trial checks, with residual 1.
- Reviewed distinct cutoff-free implementation: groups use exact Python arbitrary-precision residues; singleton fibres are omitted for noncenter weights only, with nonempty-T baseline 1. Center choices preserve all nonempty fibres and add one empty option per prime. All 5005 center states cover the entire assignment space (including unattainable residues represented once by an empty set). Sparse histogram uses residual positive excess, separately for finite cap and complete heavy census; member/base and lower-cutoff exclusions are applied.
- All eight supplied curves K=0,...,100 have contiguous K and monotonically nondecreasing B. Full base thresholds and adjacent exact computed bound values:

| L | q_min | q ≤ 200000 K, B(K), B(K+1) | all q > q_min K, B(K), B(K+1) |
|---:|---:|---:|---:|
| 10004400 | 1000 | 46, 1996, 2001 | 46, 1996, 2001 |
| 10208880 | 1000 | 74, 1996, 2000 | 74, 1999, 2003 |
| 10462320 | 500 | 62, 1998, 2003 | 62, 1998, 2003 |
| 10462320 | 1000 | 75, 1997, 2001 | 74, 1996, 2000 |

For every center choice, define T=S\U, and w_p(T) as largest residual residue fibre. Actual cover union ≤ |U|+sum(base tail w_p(T))+sum(external w_q(T)). For nonempty T every prime outside the complete heavy census contributes exactly 1 because its whole-grid values are all distinct. Maximizing over any K distinct external primes thus gives K + sum of the K largest positive heavy excesses (pad by zeros). Infinitely many primes remain outside the finite census and base above q_min; at cutoff 200k enough singleton primes exist for K≤100. Empty T contributes zero, not K. Monotonicity is in K (nonnegative weights), not in center choices. This proof is conditional on the exact grid, admissible lower range, complete heavy census, complete base, and actual external count ≤ K; it does not imply any independent upper bound on K. B(K+1)≥n does not demonstrate a cover. A strict conditional bound rules out every cover under those conditions, not arbitrary periods globally. No canonical additional exclusions or issue closure.

An independent sorted-residue grouping replay of attaining witnesses, independent of the C++ sparse histogram and previous Python Counter replay, is supplied as council_topk_check.py/.json. It checks actual center residues, base-max sum and full residual top-K ranking; it verifies attaining objectives rather than independently proving the exhaustive upper maxima (those are supported by the 5005-state sweep).

Independent Eratosthenes check of finite candidate counts gave total/heavy/singleton = 17785/1686/16099, 17805/1697/16108, 17875/1767/16108, and 17806/1698/16108, in table order. Singleton padding is ample.

Executed `python3 -BO council_topk_check.py` successfully: 16/16 witnesses and 4/4 finite report rows matched.
