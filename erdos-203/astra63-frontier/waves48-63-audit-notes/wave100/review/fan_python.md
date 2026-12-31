# Independent exact fan upper bound: all six candidates PASS

The replay imports no Wave 100 implementation. The complete GCD pools are independently reconstructed by direct arbitrary-precision powers and Euclidean GCD, deterministic sieve of all integers up to 332,641, exact repeated division, and quotient 1; every enumerated prime also satisfies the two period congruences. The periods have respectively 55 and 56 prime factors (489 and 506 bits for GCD). No primality assumption or residual tail is left in these two pools.

For each distinct indexed grid point, the residue bin uses the product of powers of the inverse bases rather than the stock inversion of the product. Each bin membership was independently checked using the defining congruence, and the bins partition every point. Zero is the representative empty bin, which includes every absent residue's possible coverage. Every center assignment is enumerated; for outside primes the maximum remaining uncovered bin size is independently found. The search skips only bins after their descending cardinality is no higher than the local maximum already found, so no potentially larger value is omitted. Each maximizing center assignment is independently verified again using all outside masks without pruning.

For any selected center residues with union U, the actual total covered union is no larger than the union cardinality plus the sum of independent maxima over each remaining prime. Maximization of this quantity over all center assignments is therefore a rigorous upper bound, independent of any joint constraints on actual residues.

| Period L | n | Centers | H | Max upper | Strict gap n−upper | Center assignments |
|---|---:|---|---:|---:|---:|---:|
| 65520 | 1200 | 5,7 | 1425 | 1173 | 27 | 35 |
| 65520 | 800 | 5,7,11 | 974 | 790 | 10 | 385 |
| 65520 | 600 | 5,7,11,13 | 736 | 591 | 9 | 5005 |
| 55440 | 1600 | 5,7 | 1961 | 1580 | 20 | 35 |
| 55440 | 1000 | 5,7,11 | 1248 | 995 | 5 | 385 |
| 55440 | 800 | 5,7,11,13 | 1009 | 784 | 16 | 5005 |

Replay in both modes produced byte-identical JSON. Total 10,850 center assignments and 111 prime-factor records across both distinct periods. Strict finite exclusions are valid for the model in which all participating covering primes divide the exact GCD and each contributes only a single multiplier residue. This is not an exclusion of a general nonperiodic cover or proof of Erdős #203. Do not increment the canonical GE100 ledger solely from this calculation; cohort membership and overlap must separately be checked.
