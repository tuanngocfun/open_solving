# T02 independent audit — arithmetic PASS, scope correction required

The new inclusion–exclusion bound is sound. For any three full-pair cyclic image factors of sizes $a,b,c$, each prime-primary component has two largest exponents $v_1,v_2$. Surjection onto those two factors implies independence of the two projected row characters modulo that prime; their matrix determinant is a unit. Hence the simultaneous kernel is zero modulo the smaller of the two exponents, so the third coordinate (whose exponent is at most $v_2$) is determined. The image cardinality is exactly $abc/\gcd(a,b,c)$. Each pair intersection has mass $1/(ab)$, $1/(ac)$ or $1/(bc)$, and the triple intersection has mass either zero or the reciprocal image cardinality. Inclusion–exclusion thus gives the offset-uniform upper bound. It attains equality for offsets in the image. The disjoint-block sum is an upper bound by union bound, without requiring independence between blocks.

Independent replay (Python -B -O, pinned census C++ producer, independent canonical character rays, alternating inclusion–exclusion terms, largest-bit exact integer packing recurrence rather than source smallest-bit recurrence):

- 23 full-pair triple image/all-offset exhaustive checks and 41 non-full-pair controls; all checked exact.
- 49,240 incidences; census SHA-256 matches expected. Baseline legacy 518 open IDs; 276 greedy-pair positives, 242 hard.
- 23,056 Cartesian triples, 20,595 non-Cartesian triples, 7,222 Cartesian quads.
- 98 Cartesian-only hard screens and 133 enhanced hard screens reproduce; 35 new flips have exact same IDs and rational net as official live output; 10/10 top gains match.

**Important accounting defect.** The source synthesis says enhanced screens are strictly disjoint from 51 certified exclusions, but T02 removes only the prior 39. All 12 T01 new promotion IDs are in both legacy Cartesian and enhanced hard-screen sets, confirmed by independent exact set joins. Accordingly, on the new candidate population of 506, there are **86 remaining Cartesian hard screens, 121 remaining enhanced hard screens (86 + 35 new non-Cartesian), and 397 known-only positive candidates from the union of 276 greedy and 121 enhanced hard screens.** Only 51 period exclusions after T01 are certified; the known-only screens remain candidates pending genuine full GCD and residual treatment. Do not subtract screens from 506 or add T02 and T03 counts.

The original synthesis is retained byte-for-byte and the correction belongs in separate review. Since T03 reports all 98 legacy Cartesian hard-screen IDs also pass its directional test, all 12 T01 promotions also intersect its 473 directional positives. This gives **461/506** residual known-only directional positives; the overlap with the 35 non-Cartesian-only hard flips requires the full directional ID ledger.

Reproduction inputs: pinned previous repo, plus `t02_peer.py --repo <checkout> --out <output.json>`. The compact `t02_peer.json` retains all 242 independent rows and scope counts. No original source file was modified.
