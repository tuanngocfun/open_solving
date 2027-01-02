# Earlier 1292 claim: support-assisted independent replay

**Scoped PASS**: earlier W107 summary described M=35000, 1068 coordinates and 3458 anchors but v2 omitted its schedule and executable parameterization. Recovered schedule (26,18) uniquely within integer 1..99 small percentage and 1..60 large count by calculating greedy counts with cached group projections. The official 5713-row pool matches the pinned combined-screen repo byte-identically (SHA256 ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e). 

With pinned combined-screen dependencies, adapted replay from current Track7 only changes CAP=35000, budget=1291, large count=18, expected pool size and filename. Both -B and -BO exit 0, logs byte-identical. All 12 pure, 12 hybrid noncube and 4 hybrid cube orbits pass:

* Pure 4999730412401273304777/5000000000000000000000 = 0.999946082480.
* Hybrid noncube 4999741335071273304777/5000000000000000000000 = 0.999948267014.
* Hybrid cube 957496226443581446869/1000000000000000000000 = 0.957496226444.

All three match the previous reported rounded numbers. This confirms the prior 1292 bound within the same finite pure/Thm4 hybrid models, not general Erdős #203; no standalone original 1292 command in candidate archive. No new mathematical proof or unconditional hybrid transfer established here. The stronger verified 1506 bound supersedes this result.

Replay with environment W107_TOOLS_DIR set to pinned repo's erdos-203/combined-screen/tools and W107_DATA_DIR set to archive's track7_cardinality1506/data. Run python -B and -BO replay1292.py.
