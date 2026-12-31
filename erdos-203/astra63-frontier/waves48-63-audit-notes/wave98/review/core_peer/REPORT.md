# Independent audit of five named finite-point fixtures

**HOLD on the fixture name/labels; exact L6 and L36 minima PASS.**

Reproduce from this directory with:

```sh
python3 -B audit.py /path/to/unchanged/wave98 > results.json
python3 -BO audit.py /path/to/unchanged/wave98 > results_BO.json
cmp results.json results_BO.json
```

The script reads only the literal point list by AST; it does not import the incoming solver, binder, or prime arithmetic. It computes the integer gcd of (2^L-1) and (3^L-1), trial-factors completely, directly evaluates all residues modulo each prime, and computes the reachable union masks by dynamic programming. This exhausts the residue choices because each mask is retained if reachable; the representative CRT witness is checked against each point by direct modular exponentiation. Every single-point deletion is separately classified.

| Period | Full set | Max union if UNSAT | Every deletion SAT? |
|---|---|---:|---|
| 6 | UNSAT | 1 | yes |
| 12 | UNSAT | 5 | no: remove (0,2) or (1,0) |
| 24 | SAT | — | yes |
| 36 | UNSAT | 8 | yes |
| 48 | SAT | — | yes |

Explicit finite-cover witnesses: L24 uses m=38 modulo 455 (covers its four points by primes 13,5,7,13 respectively); L48 uses m=373229 modulo 750295 (eight points covered by prime sets {5,13}, {17}, {7}, {13}, {7}, {5}, {97}, {17}). These witnesses cover only the fixture point sets, not the full periodic grids.

L12 is UNSAT but not inclusion-minimal; this contradicts the constant's name. L6 and L36 truly meet the inclusion-minimal property. L24 and L48 should be labeled SAT controls, or replaced by independently certified minimal UNSAT fixtures; the master currently tests only L12/L36. Do not reproduce an original benchmark's SAT/UNSAT counts without its exact case manifest. No new large-period exclusions, no broader global claim, no edits to incoming source.

Normal and optimized Python results are byte-identical.

Additional exact enumeration of every subset of the L12 fixture identifies its minimum UNSAT subset size as 5; the two minimum subsets are obtained by deleting (0,2) or (1,0), respectively. All smaller subsets of that fixture are SAT. This is a local minimum within those six listed points, not a minimum over the entire period grid.
