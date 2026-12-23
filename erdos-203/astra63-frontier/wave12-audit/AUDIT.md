# Erdős #203: Wave 12 replay audit

## Verified here

The supplied Wave 12 archive SHA-256 was
`31014947a18907b3fcd857b9b967f4d333942be221dde3e612c9a0f99af67b6a`.
ZIP CRC and all 21 original manifest hashes checked. The original wrapper
passed all 10 mutation tests and recomputed the following scores at **phase 552**
with exact exhaustive split parity. This is not a 576-phase ledger.

| Preset | Tested (N) | Exact numerator at (N), denominator (10^{18}) | Split | Tail horizon comparison from wrapper |
|---|---:|---:|---|---|
| Index ≤2 | 10668 | 999995354014921788 | 18, 910, 9740 | 2434 < 9746 |
| Index ≤3 | 7026 | 999983157370231022 | 17, 431, 6578 | 3140 < 14958 |
| Path D, index ≤2 | 11780 | 999997835104334199 | 19, 1053, 10708 | 2069 < 8213 |

The next budget at phase 552 exceeded one in all three presets. This is a
failure of the upper bound to exclude that budget, not a cover witness.

A separate anchor audit checked retained saturation for all 1068 odd-prime
groups. The 42 released physical primes are distinct and exactly the old-used
minus new-used set. Exact index splits these into 27 eligible and 15 ineligible
for $i_p\le2$. The staged runner adds explicit guards for the set and saturation.
An independent prime census through 100000 checked 9590 primes ≥5: all
indices 1–17 that occur pass the necessary branch filter. This tests the filter,
not the reported 2411 bound. Both powers equal to one prove divisibility of
the index by the branch index, not equality.

## Publication boundary

The supplied file has a real all-phase implementation for three presets, a
substantial improvement over the Wave 11 smoke-only wrapper. It does not
include the original complete 576-line ledgers. This directory does not assert
that we ran any of these complete sweeps. In the patched runner, successful
full mode also requires the advertised floor in every phase, exact phase-552
boundary agreement, and top-ten exhaustive parity on both sides of the boundary.

Index ≤17 (reported 2411), Path D at the 400k cutoff, Mod-35, and the new cube
claims have no runnable preset in this bundle. Mod-35 and new high-occupancy
figures remain pilot checks. A raw square-summable stage-mass estimate is not a
bound on distorted BBMST second moments; the latter needs shared-coordinate
and prime-power accounting, explicit constants, and a strict combined budget.

## Next steps

1. Recompute and archive all 576 Path D rows with strict horizon comparisons.
2. Reproduce the full integer-index ladder with the missing producer, including
   all non-smooth branches; report certificate crossover, not a true threshold.
3. Recompute Mod-35 deletion kernels on actual reachable fibers before any
   global sweep. Test a deliberately extra line deletion to detect invalid caps.
4. Keep all-count bounded-index BBMST as a separate structural investigation.

All figures concern fixed distinct primes in the pinned v9 pure/noncube
finite-periodic covering model unless otherwise stated. Erdős #203 remains open.
