# Council: finite cores and arithmetic scope

**Vote: RELEASE the scoped mathematical results; HOLD PR #2, Issues #3/#4 and Batch 1B.**

I independently recomputed the coverage masks from modular inverses and all reachable unions, checked each named core’s maximum coverage and each deletion’s gcd witness, then propagated attainable masks downward on the full 16-point window. All five results agree with the specialist's replay:

| L | distinct primes | core maximum coverage | cardinality minimum in 4×4 | number of minimum sets |
|---:|---:|---:|---:|---:|
| 6 | 1 | 1 | 2 | 106 |
| 12 | 3 | 3 | 4 | 64 |
| 24 | 3 | 3 | 4 | 64 |
| 36 | 6 | 8 | 9 | 32 |
| 48 | 5 | 7 | 8 | 197 |

All 27 single-deletion witnesses satisfy the modular coverage condition. Monotonicity of coverability then proves inclusion-minimality: every proper subset lies in some single deletion. The DP uses one residue (or no effective residue) per distinct prime; CRT realizes any independent choice of residues. Multiplicity in the joint GCD does not create extra selectable residues.

**Important scope precision:** with the complete pool of prime factors of G(L), an UNSAT subset of the torus also rules out covering that entire fixed torus under this model: a hypothetical cover of the torus must cover every point of the subset. The five small L values are therefore fixed-period obstructions (not new GE100 entries, not an infinite statement, and not results for 55440/65520). Minimum-cardinality is proved on the 4×4 window in all five cases, and globally within those fixed tori for L=6,12,24 by the lower bound k+1 for k distinct primes (each of ≤k points can be assigned its own prime and the corresponding residue). The full-torus global minimum for L=36 or 48 is not established. L=12 and 24 have identical complete prime pools and identical events, so their core results are not two independent mathematical mechanisms. A subset SAT witness does not imply that the rest of its torus is covered.

M1's exact arithmetic replay establishes 202 complete finite receipts (382 prime records, 89 empty pools). For L=55440 and 65520, the exact joint masses remain above one; the elementary union bound fails to separate these periods. A complete typed mathematical claim is different from a digest of unverified metadata. Binder's 858/858 finite tests are useful positive evidence; its accepted metadata inconsistencies need repair before general certificate acceptance, without implying failure of the genuine integer core statements.

Priority: (1) enforce canonical, exact typed receipt comparison and bind it to the actual mathematical instance; (2) strengthen overlap bounds on the complete large-period pool, then search for a certifiable finite obstruction; (3) continue independent arithmetic/provenance replay before advancing GE100. Do not infer either large-period exclusion, a new canonical frontier count, or the global Erdős theorem from these fixtures.
