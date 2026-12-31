# Empty arithmetic prime-pool scope

For a positive integer L, the allowed primes divide G(L) = gcd(2^L−1, 3^L−1). When G=1, the factorization is the empty product, all prime counts and density sums are zero, and the unique assignment on zero Boolean variables covers no points. Every nonempty canonical finite point set is therefore UNSAT: its DIMACS consists of one empty clause per distinct point. For an empty point set, coverage is vacuous and the zero-variable zero-clause CNF is SAT; the empty CRT system has representative 0 modulo 1. Neither statement implies a global result nor expands the pinned cohort.

Stock arithmetic rejects all 54 periods with G=1 among L=1..120, including L=1,2,3: the modular divisibility check should compare to 1 modulo G, i.e. 0 when G=1. Specifying unsupported periods explicitly would also prevent scope ambiguity, but G=1 itself is not an arithmetic error. The test below changes only a temporary copy, leaving incoming unchanged.

Independent executed result:
- 54/54 original empty cases rejected with W98_ERR_GCD_ROUTE_MISMATCH.
- With temporary arithmetic guard comparing to 1 % g1, all 54 exact empty prime records verified. All 648 nonempty point-set cases (54 periods × six encoding families × two supplied sets) returned UNSAT and passed the Python and freshly compiled C++17 proof checkers.
- The same patch alone still rejects 324/324 empty-point SAT certificates because verify_sat_witness_crt disallows every empty prime pool, including the vacuous case.
- A second temporary patch allowing the empty pool only for empty points, and returning CRT representative 0, passes all 324/324 empty-point SAT certificates as well as independently replaying the 648 nonempty cases.

Replay: `python3 -B check_empty.py /path/to/unchanged/W98` regenerates results.json with both patches scoped to temporary copies. Compiler needed. A production implementation should choose the explicit contract for empty sets, validate mathematical integer period/point types before canonicalization, and distinguish the direct exact GCD from its divisibility check (the second check alone does not prove maximality). No new GE100 certificate is claimed.
