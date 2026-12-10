# Erdős #203 screening and replay

- [Screening report](combined_screen_report.md): baseline tables and links to the separate exclusions.
- [`tools/`](tools/): bounded censuses, pilots, and independent replay commands.
- [`data/`](data/): saved census and replay inputs. The pinned [43-smooth certificate](smooth_43_certificate.json) and its [standalone verifier](verify_smooth_43_exclusion.py) stay at their existing paths for external reviews.
- [`notes/`](notes/): the [47-smooth candidate](notes/SMOOTH_47_CANDIDATE.md), [review history](notes/NEON_REAUDIT.md), and [53-smooth frontier](notes/SMOOTH_53_CENSUS.md), including a [swapped-fiber pilot](notes/SWAPPED_53_PILOT.md) and its [recursive split test](notes/RECURSIVE_53_SPLIT.md).

From this directory, the standard-library replays are:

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
are in the companion directory. Neither the 47-smooth candidate nor the
53-smooth experiments settle the original problem.

Independent hybrid replays: [65,520 line relaxation](notes/PERIOD_65520_HYBRID.md)
and [55,440 power signatures](notes/PERIOD_55440_HYBRID.md).
Both periods already fall under the manuscript's Corollary 4.

New proof candidate: [53-smooth pure-cover exclusion via mod 36 and multi-line deletions](notes/SMOOTH_53_MOD36.md). Exact replay and certificate; still within the 100,000 order cutoff.
