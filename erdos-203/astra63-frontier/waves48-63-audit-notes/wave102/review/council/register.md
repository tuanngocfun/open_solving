# Register council verdict: finite arithmetic PASS, prior pure exclusions preserved

## Cross-check
- 16 distinct registered period IDs. The register specialist's two independent direct-GMP receipt streams cover all 16 exactly (19 raw successful receipts when replayed in both modes; duplicate IDs agree on GCD bit length).
- All expected 16 exact receipts available; each says equal=true and exit_code=0. N17 is 2,432 bits / 192 primes; N19 is 4,697 bits / 322 primes. Specialist deterministic trial-division, valuation and reciprocal-sum preflight checked 918 distinct primes and 4,064 incidences. 
- 0/16 records contain a completed fan optimizer run: every one says SKIPPED_MISSING_SOURCE. Thus the failure of width 2/3/4 claimed in the playbook is not a replayed numerical result. The missing fan certificate is a technique-specific status, not a claim that the period has no prior pure-cover exclusion.
- Independent council program register_check.py uses the verified W102 pools and calculates orders by reduction from L. For old 5–7–31 line bound it directly counts residues; for r-primary measure it enumerates all projected residue masses and checks distinct zero-intercept kernels intersect in one point for every deleted pair. No precomputed previous slope or weight values are used. Its exact outputs:

| Period | Previous line bound | Previous r-primary bound |
|---|---:|---:|
| 12,252,240 | 69,743/70,720 < 1 | 93,511/165,888 < 1 |
| 232,792,560 | 964,246,123/931,170,240 > 1 | 71,495,179/119,439,360 < 1 |

Previous source notes at the parent revision: erdos-203/period-12252240/period.tex, erdos-203/r-primary/paper.typ and README.md. Their mathematical arguments are finite pure-cover counting, not assertions that the uncovered integer is prime or a proof of the unrestricted problem. Numerical cross-check confirms their existing exact margins with the verified W102 inputs.

## Scope
The four register IDs dividing N19 are 6,846,840; 12,252,240; 116,396,280; 232,792,560. Their pure exclusions follow by divisor transfer from the previous N19 theorem. All register pools contain at most 322 primes, and thus are already excluded by the previously stated v9 minimum cardinality 1,200 theorem *if that theorem is accepted*. New factorizations and independent verifications remain useful; do not confuse absence of a new fan-bound certificate with mathematical openness. This is an arithmetic and prior-theorem comparison only, not a proof of any unrestricted or out-of-pool case.

**Vote:** accept 16/16 factorization verification, maintain prior finite pure-cover conclusions, and require actual executable fan evidence before asserting W102 fan search outcomes. Keep PR #2 draft/HOLD and Issues #3/#4 OPEN pending their own criteria.

Reproduce council comparison using Python -BO, passing the W102 register JSON and both specialist GCD receipt JSONL paths to register_check.py.
