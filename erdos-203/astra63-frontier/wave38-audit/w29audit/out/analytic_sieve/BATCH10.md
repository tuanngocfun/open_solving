# Exact analytic tail pilot: 10 distinct genuine partners

Run `python3 -B -O analytic_partner_batch.py > pilot_q29_ell13_batch10.json` (the sibling `analytic_single_partner.py` and `../sieve/rho_table.json` are required). This extension uses ten distinct genuine q=29 head partners, all order ≤100M; the script verifies prime, exact joint order and permitted index/branch for each. The single fixed trial divisor is 13, and the unknown order must exceed 400M. Repeated runs use the same positive inherited Model B envelope and exact residue convolution; no new analytic assumption is made beyond the single-partner proof. Distinct head endpoints identify disjoint unordered pairs since the other endpoint is necessarily an invalid composite tail with order above 400M. Therefore their ordered contributions also partition. This *replaces* the prior p=59 pilot (which is included), not supplements it.

All 10 exact invocations passed. Three cap=2 tests (p=59,1103,1567) each give 920 selected finite rows and exact zero residual, agreeing with the internal direct finite enumeration.

- Sum of per-partner downward-rounded charge deductions `5449350720198247656 / 10^24` (~0.00000544935).
- Sum of ordered moment deductions `2450534664916736781 / 10^24`.
- Floor of exact combined charge `5449350720198247661 / 10^24` (use smaller per-partner sum for simple conservative binding).
- At q=29, the W30 residual after previous finite correction was `2695362382909747528484` moment-scale units. After the optional exact 200–400M repair (`325311826320411483819`) and the newly disjoint analytic deduction (`2450534664916736781`), residual is `2367600021924419307884` units, nonnegative.

This remains a conditional local proof of a positive correction and is not inserted into any global bound. Its small scale suggests structural geometry remains a stronger research priority. To scale, cache exact local residue tables by (prime, valuation, allowed exponent-bin range); share common partial convolution by valuation-prefix trie. Distinct trial divisors must be assigned disjoint first divisibility witness or deduplicated; naive sum across trials is invalid.
