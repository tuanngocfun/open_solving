# Independent all-index pure-period council audit

**PASS, 27/27 specified periods.** No assertion concerning the full interval or hybrid systems.

## Fresh certificate verification

- Independently compiled GMP integer code using gcd of $2^L-1$ and ($3^L-1$ reduced modulo $2^L-1$), replayed all 27 target L and found byte-identical hexadecimal GCDs. The target list agrees exactly with the independent union of three explicitly defined lists.
- For every purported prime, verified primality by odd trial division, positive exponents, complete prime-power product equals fresh GCD, cofactor 1, row bijection, and minimal simultaneous multiplicative order by checking all prime divisors of e. No assumed prime/index cutoff.
- Recomputed all normalized core masks; verified independence of p5 and p7 via projective kernels so both offsets may be normalized to the identity; explicitly enumerated the other offsets. CRT factors out p23 of order 11 because $\gcd(11,M)=1$. For seven-core, 34,560 assignments and max 294,900 of 518,400 cells; six-core 2,160 assignments. Empty or absent rows can be enlarged by arbitrary nonempty cosets, so arbitrary-offset coverage bounds imply pure-cover obstruction.
- For each edge computed the projective kernel point from actual $2^{e/r}\bmod p$, $3^{e/r}\bmod p$; independence iff the two kernels are distinct at every common prime factor r. The determinant condition implies simultaneous surjectivity modulo $r^{\text{depth}}$ by CRT and an invertible two-by-two lifted coefficient matrix; pair intersection therefore exactly $1/(ef)$ for arbitrary offsets. Orders with disjoint factor supports are automatically independent.
- Checked every contracted forest by explicit rooted graph traversal with unique child debit. No repeats/cycles; exact Hunter upper = raw - core individual sums + exact core union - weighted edges. This works with arbitrary disconnected trees too; a tree can be rooted at an already counted core component or any first row of a separate component.
- Distinct Prim maximum-forest recomputation on L=3603600 and 3991680 reproduced the exact Kruskal weights and upper bounds.

| L | exact upper | positive margin |
|--:|--:|--:|
| 3,603,600 (worst of this list) | 30550141/30888000 | 337859/30888000 |
| 3,991,680 (largest period) | 224699303/239500800 | 14801497/239500800 |

The largest order in worst period is L itself, above old 35k threshold. The 27-period list is explicit; no interval factoring, all-index universal theorem, or continuous scale claim. Erdős #203 remains open.

## Replay (from this directory, stdlib + GMP)

```sh
g++ -O3 gcd_replay.cpp -lgmp -o /tmp/gcd-replay
/tmp/gcd-replay < ../targets.txt > gcd_replay.txt
python3 -B -O check.py
python3 -B -O prim_check.py
```

No producer imports, no bare asserts. Manifest verifies source, notes, fresh exact GCDs, replay logs.
