# T01 independent rank-two council peer

**Scoped PASS; keep Issue #4 open.**

The two formerly undecided specialization keys in T01 match the two direct witnesses exactly. Independent verification uses a literal residue-set membership loop, binomial coefficient extraction, determinants of minors for matrix rank, and an independent scalar modular recurrence for the exceptional fourth-moment branches. It imports neither T01 nor the specialist's implementation.

| Shape | q | m | Sum-only | Difference-only | Both | Uncovered | Rank M2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| (4,11,8,5) | 19 | 2 | 28 | 12 | 4 | 0 | 2 |
| (4,11,7,6) | 17 | 9 | 22 | 20 | 2 | 0 | 2 |

Every residue is canonical, cardinalities are exact, and all four sets have zero first and third power sums. Their normalized second coefficients are [10,11,11,18] and [5,2,2,9] respectively, each a nonzero vector in the actual M2 kernel. These are true local covers independent of whether the search's centering/cubic-power-sum filter captures all solutions.

## Degenerate zero second moment

In addition to checking rowwise classifications, specifically checked the two rank-three specialization rows for which the h2=h3=0 branch has an M4 rank defect: (4,11,9,4), q=73,m=57 and (4,11,7,6), q=4859273,m=4178242. The active M4 nullity is exactly one in each. Independent scalar elimination confirms h4=0 forces all A/B reciprocal coefficients through their full degrees to vanish, contradicting distinct roots; h4 nonzero can be normalized to coefficient one by fourth-root dilation over the algebraic closure, and yields an inconsistent W8 system in both cases. All other elimination records report the zero second/third branches excluded or impossible; the specialist's separate dense polynomial replay supplies their exclusion certificates. In particular, the 9,11,16,2 row has degree >14 in C alone; the all-zero recurrence through W14 still determines the full A/B polynomial degrees and suffices for repeated-root contradiction.

Thus the 78-root ledger has 74 inconsistent and four explicit local covers, zero undecided, **under the inherited necessary centered moment identities**. The other eight W4/W6 exceptions retain four inconsistent, four witnessed covers, zero undecided. These ledgers are not additive with the entire 176 survivor ledger, and local existence does not imply actual prime assignments or global covering.

Replay from the published wave82/review/council directory:

```sh
python3 -B -O rank2_peer.py --roots ../roots --out /tmp/rank2_peer.json
```

Output `rank2_peer.json` records the exact matrices, pair counts, second coefficients, and both exceptional H4 branches. Independent command passed with exit 0.
