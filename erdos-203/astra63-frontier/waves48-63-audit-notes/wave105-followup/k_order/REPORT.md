# Exact extension of the cutoff-free external-order budget

**Disposition:** RELEASE the exact finite joint-order census and the enlarged conditional exclusion families. HOLD the unrestricted K premise and Erdős #203. This is a new calculation beyond Wave 105's order cap 300, not a re-run of the old package. No new canonical pure-period IDs are claimed.

## Deterministic completeness

For any prime $p\ge5$ set $e_p=\operatorname{lcm}(\operatorname{ord}_p(2),\operatorname{ord}_p(3))$. Then

$$
p\mid G(e):=\gcd(2^e-1,3^e-1)\quad\Longleftrightarrow\quad e_p\mid e.
$$

Consequently every prime with $e_p\le M$ appears in at least one exact $G(1),\ldots,G(M)$, and every prime appearing in that collection has joint order at most $M$. The first occurrence is precisely its joint order. This enumeration uses no bound on $p$ and no cutoff sieve. For each actual prime $p$, membership in the pure base $P_L$ is exactly $e_p\mid L$, so the set of allowed external primes under a strict cutoff $p>q$ and joint-order cap $M$ is exactly

$$
E(L,q,M)=\{p:\ p>q,\ e_p\le M,\ e_p\nmid L\}.
$$

`extend_joint_order.py` computes integer gcds for every $e=1,\ldots,1100$, factors them completely by trial division (no probabilistic primality), recomputes every exact factor product, directly trial-checks each distinct prime, checks $e_p\mid p-1$, checks simultaneous annihilation by modular power and minimality against each prime divisor of $e_p$, and separately strips every exact gcd by the discovered prime support according to order divisibility to ensure residual 1. Independent `verify_ledger.py` instead recomputes every gcd/factor product and finds each base order by direct repeated modular multiplication.

Results: **1100/1100 exact gcd factorizations**, **1100/1100 independent support-strip checks**, **262/262 primes** with minimal joint orders, largest prime **67033** (exact order 931). Both scripts return byte-identical output under `-B` and `-BO`. At M=300 the 82-prime support and 1/2/8/2 external counts match W105.

## Exact cardinality thresholds

The previous independent cutoff-free finite-grid audit proved exclusions for *at most* the four external-prime budgets (with their respective period/cutoff assumptions). Thus the enlarged finite family whose complete external set fits the budget is still excluded by the same conditional bounds. A strict budget exceedance merely removes this counting argument, not proof of a cover.

| Base period L | Strict q cutoff | Audited K budget | Largest M within K | External count there | First crossing M | External count there | Entering prime(s) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 10004400 | >1000 | 46 | **802** | 46 | 803 | 47 | 1607 |
| 10208880 | >1000 | 74 | **1030** | 74 | 1031 | 75 | 2063 |
| 10462320 | >500 | 62 | **647** | 61 | 648 | 64 | 1297, 2593, 3889 |
| 10462320 | >1000 | 74 | **1030** | 74 | 1031 | 75 | 2063 |

At cap 648 all three primes enter together (64, not 63). At cap 803 or 1031 each threshold crossing is exact. Since $E(L,q,M)$ increases with $M$, these are the first failing positive-integer caps for the **cardinality-only** method. This does not assert maximality of actual finite-grid exclusion; coupled fan calculation using the actual eligible set could extend it. Nor does it constrain an external prime with $e_p>M$ or $p\le q$.

| M | Complete global primes | Four external counts |
|---:|---:|---|
| 300 | 82 | 1 / 2 / 8 / 2 |
| 500 | 123 | 9 / 11 / 29 / 11 |
| 647 | 155 | 23 / 26 / 61 / 26 |
| 648 | 158 | 26 / 29 / 64 / 29 |
| 802 | 195 | 46 / 49 / 99 / 49 |
| 803 | 196 | 47 / 50 / 100 / 50 |
| 1000 | 238 | 68 / 70 / 139 / 70 |
| 1030 | 242 | 71 / 74 / 143 / 74 |
| 1031 | 243 | 72 / 75 / 144 / 75 |
| 1100 | 262 | 90 / 94 / 163 / 94 |

## Reproduction and negative controls

From this directory:

```bash
python3 -B extend_joint_order.py > replay_B.json
python3 -BO extend_joint_order.py > replay_BO.json
cmp replay_B.json replay_BO.json
cmp exact_joint_order.json replay_B.json
python3 -B verify_ledger.py exact_joint_order.json
python3 -BO verify_ledger.py exact_joint_order.json
python3 -B mutation_checks.py
python3 -BO mutation_checks.py
```

The stored ledger is compact JSON with `support` listing `[p,e]` in ascending `(e,p)` order, exact prime-power factor records for every `e`, each case's full admitted external set, crossing counts, and the entering primes. `--pretty` emits the same logical content with indentation. The eight live mutation controls reject omitted factors, omitted period, duplicate factors, wrong order, dropped prime, wrong threshold, falsified summary count, and boolean-as-int valuation; all reject in both Python flag modes, byte-identical receipts. Mutation tests verify the mathematical ledger consumer, not any external manifest/PR provenance.

The calculation is strictly finite but globally complete in joint-order space up to 1100; the extrapolation to unrestricted joint order remains open. This result does not close #3 or #4 or justify merging a global Erdős #203 solution.
