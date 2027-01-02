# Bounded external-order proof-carrying receipt prototype

**Result: release scoped prototype only; general production gate remains HOLD.**

A receipt no longer asserts completeness by unsigned booleans or a syntactically valid hash. The verifier recomputes exact GCDs and consumes strictly increasing, deterministic-prime factorizations by division until remainder 1, including empty support for GCD 1. It requires every order row e=1..M, with complete prime support. Thus the bounded external pool is exact without trusting an order table or probabilistic primality.

For p≥5, p divides gcd(2^e−1, 3^e−1) iff joint order e_p divides e. Therefore the union over every e≤M is precisely primes of joint order ≤M; intersect p>lower and subtract the exact base-period support. Its cardinality proves the K premise only for this explicit family. The finite-grid bound enumerates ALL residue assignments of center primes (including empty classes), computes the residual, sums maximum leaf fibres of every prime in the complete base/external pool, and certifies strict exclusion iff the resulting maximum is below the grid size. Overlaps can be counted twice, so failure of strictness is INCONCLUSIVE, not a covering witness. No claim about unrestricted outside-prime count or Erdős #203 generally.

Run:
```sh
python3 -B test_receipt.py
python3 -BO test_receipt.py
python3 -BO proof_receipt.py fixture.json
```

- 384 independent small finite-grid oracle computations; compare fan maximum computed using set fibres and actual exhaustive union maxima.
- 255 strict exclusions, 129 inconclusive cases; no false strict result.
- 17 negative cases rejected, including missing base prime, missing census row/factor, false K, false bound, composite factor, wrong valuation, unbound declaration, duplicate JSON keys, type and size caps.
- Demonstration fixture L=12, M=10, p>7: exact base {5,7,13}, external {11}, K=1, grid 4×4, bound 11<16.
- Independent M=300 demonstration: complete 82 prime census, L=4, p>1000, external {1201,6553}, K=2, grid 2×5, bound 5<10.
- Both Python flags produced byte-identical result JSON.

Resource envelope: L≤4096, M≤300, each certified prime≤100,000,000 (straight deterministic trial division), grid≤2500 points, at most 100,000 center states, ≤50,000,000 estimated point-prime-state evaluations; inputs outside envelope REJECT. This is intentionally **not** an implementation for W105's ~10M periods: production should use independently verified GMP exact-GCD arithmetic with anchored proofs and an optimized bitset center scan. No claim that cryptographic identity proves mathematical completeness; input SHA-256 is only a receipt identifier. Real proof verification derives all claims from explicit supplied data and calculations.
