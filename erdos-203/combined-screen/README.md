# Erdős #203 screening and replay

- [Screening report](combined_screen_report.md): baseline tables and links to the separate exclusions.
- [`tools/`](tools/): bounded censuses, pilots, and independent replay commands.
- [`data/`](data/): saved census and replay inputs. The pinned [43-smooth certificate](smooth_43_certificate.json) and its [standalone verifier](verify_smooth_43_exclusion.py) stay at their existing paths for external reviews.
- [`notes/`](notes/): the [47-smooth candidate](notes/SMOOTH_47_CANDIDATE.md), [review history](notes/NEON_REAUDIT.md), and [53-smooth frontier](notes/SMOOTH_53_CENSUS.md), including a [swapped-fiber pilot](notes/SWAPPED_53_PILOT.md) and its [recursive split test](notes/RECURSIVE_53_SPLIT.md).

## Latest certificates for review

| Scope | Proof note | Worst cover upper bound (rounded) |
|---|---|---|
| Pure, 53-smooth orders at most 100,000 | [Bounded smooth pool](notes/SMOOTH_53_MOD36.md) | 0.982461579496 |
| Pure, all orders at most 35,000 | [Order cap and reverse peeling](notes/ORDER35000_MOD36.md) | 0.961318584788 on the core |
| Pure, at most 1,199 primes, unrestricted orders | [Cardinality](notes/MOD36_CARDINALITY1200.md) | 0.991265963770 |
| Theorem-4 hybrid, at most 1,199 primes, unrestricted orders | [Hybrid cardinality](notes/MOD36_HYBRID1200.md) | 0.991267629940 noncube; 0.948316868427 cube |

From this directory, run without third-party Python packages:

~~~sh
python3 -S -O tools/verify_mod36_smooth53.py --full
python3 -S -O tools/verify_mod36_order35000.py
python3 -S -O tools/verify_mod36_cardinality1200.py
python3 -S -O tools/verify_mod36_hybrid1200.py
~~~

The original existence question is open. These certificates have not
received a public verdict and are not Lean formalizations. See the
[updated manuscript](../binomial-hybrids/paper.pdf) and
[submission draft](../SUBMISSION_COVERING.md).

## Earlier replays

From this directory, the earlier standard-library replays are:

```sh
python3 verify_smooth_43_exclusion.py
python3 tools/replay_order_cap_15000.py
python3 tools/verify_overlap_pools.py
python3 tools/verify_smooth_47_candidate.py --full
python3 tools/screen_smooth_53.py --full
```

`combined_screen.py` remains the main pool-sweep entry point. It needs
`gmpy2` and `sympy` and writes data under `data/`. The
[manuscript](../binomial-hybrids/paper.pdf) and [Lean verification boundary](../binomial-hybrids/LEAN_BRIDGES.md)
are in the companion directory. The 47-smooth candidate is not part of the current submission package.

Independent hybrid replays: [65,520 line relaxation](notes/PERIOD_65520_HYBRID.md)
and [55,440 power signatures](notes/PERIOD_55440_HYBRID.md).
Both periods already fall under the manuscript's Corollary 4.

## After the mod-36 submission

[Full joint orders with at most one distinct prime factor outside 2 and 3](notes/PRIMITIVE_ONE_ODD_COORDINATE.md):
an infinite-family pure-cover obstruction, with exact proof replay.
It is separate from the submitted mod-36 package.
