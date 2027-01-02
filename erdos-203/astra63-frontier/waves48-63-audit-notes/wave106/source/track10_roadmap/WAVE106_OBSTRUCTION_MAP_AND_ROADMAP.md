# Global Obstruction Map & Next-Wave Roadmap (Post-917b5fc / Wave 106)

## ROI-Ranked Priorities
1. **Mod-36 + Multi-Line Anchors (`k>=2`) + Transverse Single-Pivot (`k=1`) + `A+B+C-AB`** on `census_35000.json` (`5,713` primes), prioritizing `d36 in {12, 18, 36}` (~72% of tail mass) to push past pure-order `35,000` or tighten `|P| > 1,200`. Stop standalone `M=60` `1,350+` sweeps.
2. **H3 Interior & Remaining 9 Single-Pure-Branch Survivors**: Apply Hankel-rank / element-distinctness constraints over `F_p` to the 9 surviving roots (`c=5, 9, 13, 20`) and prove symbolic resultant non-vanishing at `w = c+1` for infinite `(c, p, e)` families.
3. **Production Receipt & Order Gate**: Patch `exact_order_gate.py:167-168` (`type(v) is int`), enforce canonical reduced fractions, and add large-`L` GMP verification to unblock PR #2.
4. **Lean 4.19 Arithmetic Bridge**: Compile `W106CRTAndH3Extensions.lean` in CI and connect `strict_density_avoids` to `ZMod P x ZMod P` cyclic subgroup fibers.
5. **Issue #3 Governance**: Keep `historical_748=UNKNOWN_UNSUBTRACTED` and `Batch_1B=NOT_EXECUTED` until primary archive bytes are authenticated or scope is formally amended.
