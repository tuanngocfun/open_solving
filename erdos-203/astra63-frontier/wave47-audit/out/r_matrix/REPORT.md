# Wave45→46 benchmark matrix cross-audit

**PASS for exact cached matrix arithmetic; not an independent replay of the C++ optimizer.**

- Wave45 has 60 unique cells, 30 completed and 30 timeout. Wave46 has 50 unique cells, all completed. Both exactly match their declared Cartesian grids. Forty common cells: the ten C9 completed cells are retained, and all thirty C10/C11 timeouts become completed. Wave46 intentionally excludes twenty C8/C9_61 cells and adds ten C10_577 cells; no unexplained loss.
- Across the ten previously completed common cells, the nine exact rational fields (cv_min/max, residual old/core/min, known, gain, bound, margin) are bit-for-bit rational equal, and all forty common cells retain n_known and M_parts. This checks reported normalization, not reconstruction from raw anchor distributions.
- Every completed cell satisfies residual=min(old,core), known+residual=bound, and bound+margin=1. Every one of 50 reported improvement fractions versus W45 C9 recalculates exactly; all 40 winner-list deltas agree.
- C11_41_73_61_17_97 is strictly best in all ten benchmark/cut groups among five listed Wave46 cores. Improvement versus C9 ranges from 71555139577/11085591508992 to 3470560657/532756224000 (0.006454787687 to 0.006514350280 absolute coverage reduction, 0.6455–0.6514 percentage points). Exact per-cell deltas and gap to second place in audit.log.
- Performance is cached timing, not fresh measurement: hardest shared C9 cell total 93.426→3.841 s (24.32×), C++ 93.103→3.580 s (26.01×), equal 1,379 new queries. Across ten matched cells, aggregate 108.019→9.296 s (11.62×), but median per-cell speedup 0.972×, and five small cells slower. Thus no universal speedup claim. Largest new C11 cell is 135.716 s; prior timeout means no exact comparative speedup for that cell.
- Recommendation: publish as exact cross-checked *cached* matrix result only until C++ raw classes/core maximum and residual formulas independently replay. Timing claims must distinguish wall time and C++ time, cache/query parity and matched cells; no implications for general Erdős #203.

Reproduce: python audit.py; script reads extracted Wave45/46 archive JSON paths relative to this report.
