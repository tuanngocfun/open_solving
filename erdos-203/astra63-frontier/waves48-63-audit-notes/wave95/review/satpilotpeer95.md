# Independent restricted-point integer-cover peer (W95)

**Scoped PASS, existing L=12 toy diagnostic only.** Independently enumerated *physical multiplier residues* instead of trusting the exploration council's assignment table.

## Exact obstruction and minimality

At L=12, gcd(2^12−1,3^12−1)=455=5·7·13; the complete prime pool is {5,7,13}. For S={(0,0),(0,1),(0,2),(1,8)}, a point (a,b) can be covered by p exactly when m ≡ −(2^a3^b)^(-1) (mod p). Exact residues:

| prime | (0,0) | (0,1) | (0,2) | (1,8) |
|---|---:|---:|---:|---:|
| 5 | 4 | 3 | 1 | 2 |
| 7 | 6 | 2 | 3 | 5 |
| 13 | 12 | 4 | 10 | 5 |

All four entries in each row are distinct, so each prime can cover at most one selected point with one shared physical multiplier; three primes cannot cover four points. This is a direct pigeonhole proof, not merely an UNSAT status returned by a solver.

Independently enumerated 4·6·12=288 triples of nonzero multiplier residues and all 12×12 grid points; no triple covers S and maximum full-grid coverage is 62/144. If any multiplier were zero modulo some p, its fiber is empty; that cannot help coverage. The following deletion controls cover the other three points, showing this particular four-point subset is inclusion-minimal (not claiming globally minimum cardinality):

| deleted | (m mod 5, m mod 7, m mod 13) | common m mod 455 |
|---|---|---:|
| (0,0) | (1,2,5) | 226 |
| (0,1) | (1,5,12) | 376 |
| (0,2) | (2,2,12) | 142 |
| (1,8) | (1,2,12) | 51 |

## General transfer direction and acceptance conditions

For a fixed L and the **complete, independently authenticated** pool of eligible distinct primes, every full-grid cover by one target fiber per prime is also a cover of any chosen finite subset S. An integer encoding uses a Boolean variable x_(p,t) for each feasible target t, at most one t per prime, and at least one covering variable at every point in S. Relaxing to independent targets (and admitting an empty event) only enlarges the assignment space. Therefore an independently verified UNSAT proof for this encoding rules out the full cover for this L. A SAT witness on S is insufficient for a full cover; excluding a period requires accurate prime-pool completeness, exact fiber maps and authenticated point list. Extra physical constraints may further restrict assignments, but must not be assumed without proof.

This diagnostic is already elementary (complete joint-order sum 1/2). It verifies restricted-point model semantics, not a new frontier exclusion, and does not execute Batch 1B or establish the unrestricted Erdős problem. Keep PR #2 draft/HOLD and Issues #3/#4 open.

Reproduction (Python standard library): form grid=product(range(12),repeat=2), then for each prime p and m in range(1,p) collect all (a,b) with (pow(2,a,p)*pow(3,b,p)*m+1)%p==0; take union for each Cartesian product of the three m ranges. Test subset containment and the maximum union cardinality. To derive the residue table independently, evaluate (-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p.
