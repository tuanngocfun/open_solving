# Wave 99 independent junction-tree audit

## Mathematics: RELEASE (scoped)
For any set A of primes covering one point, the running-intersection property implies
\[
\sum_i |A\cap B_i|-\sum_{e}|A\cap S_e|=|A|.
\]
Indeed the nodes containing each p in A induce a nonempty tree, whose vertices minus edges is one. For R(X)=max(0,|X|-1), the corresponding redundancy expression is |A| minus the number of components of the forest formed by active bags and separator edges on which A has nonempty intersection. For nonempty A that component count is at least one. For empty A both sides vanish. This directly proves the inequality (even for a forest of valid decompositions).

The DP assigns each deficit to exactly one prime owner and adds bag redundancy, subtracting separator redundancy. RIP guarantees separator assignments are sufficient for globally consistent assignments. Grouping all absent residues into a single representative with zero coverage is exact. For the fan centered on {a,b}, one may independently compute the exact objective by enumerating center masks A,B and minimizing
\[
 H_a+H_b-|A\cup B|+\sum_{p\notin\{a,b\}}(H_p-\max_r |C_{p,r}\setminus(A\cup B)|).
\]
The formula was checked against the stock DP.

Independent direct bitmask enumeration: 72 seeded instances spanning six valid tree/forest templates, 360,360 assignments, all objectives matched; pointwise inequality also checked for every assignment. Independent exact GCD factor product and trial primality of each large-pool prime checked.

| period | points | H | lower redundancy+deficit | gap | excluded? |
|---|---:|---:|---:|---:|---|
| 55440 | 100 | 171 | 19 | 52 | no |
| 55440 | 400 | 538 | 88 | 50 | no |
| 65520 | 100 | 169 | 16 | 53 | no |
| 65520 | 400 | 519 | 78 | 41 | no |

Both periods local triple {5,7,13}: exact H=55, forest objective 7, triple 9. These are finite point-set calculations and not global exclusions.

## Receipt completeness: HOLD
The original L36 certificate H=n=9,min_cost=1 is mathematically valid and verifies. But the verifier does not compare H_minus_n, witness_r against recomputed values, permits null separators (optional argument), permits unknown keys, and accepts float values equal to the expected integers. These were confirmed by ordinary receipt consistency tests. While the checked strict inequality is recomputed correctly for canonical inputs, the claimed full-metadata contract is not established. Require exact key set, typed fields, canonical integer coordinates and edges, complete separator mapping, recomputed witness and H_minus_n and canonical equality of the full regenerated receipt. A cap for non-pinned expensive factorizations remains a separate usability concern.

Replay: `PYTHONPATH=<incoming> python -B jtree_independent.py`. All arithmetic integer/bitmask; no reliance on stock DP for the oracle. Input prime lists used for large fan cases are independently confirmed with exact factorization product and trial division. No claim on original H3/global theorem.
