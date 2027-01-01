# W101 verifier contract audit

Authentic input is separate from the verifier contract. The authentic 397-row register may be valid if pinned cohort, exact full GCD products, and all fan bounds are independently checked. The W101 stock verifier alone does not establish those properties for arbitrary caller-supplied register bytes.

- `verify_register` validates the join hash, but not the certificate register hash. It tests divisibility and exact valuations of supplied factors, then compares their product's bit length with `gcd_bit_length` supplied by the same register. It never computes G(L) or checks an independent bit length. A supplied proper subset is not disallowed. Exact divisibility + genuinely independently obtained bit length would be sufficient, because a proper divisor's integer quotient is >=2; merely self-reported bit length is not.
- Default `verify_all_fans=False` recomputes only 20 rows (eight width-three, eight missing eleven, endpoints and extrema). `periods_verified=397` is thus not full fan certification. Other rows need only have `B<n` and `H-min_cost=B`; `--all` is necessary but does not repair prime-pool completeness.
- `int()` and `bool()` accept aliases inconsistent with a typed certificate schema (e.g. `2.9` → 2, string `"false"` → True). `grid_type`, `prime_count`, `H_minus_n`, `parity_ok`, `dual_verified_cpp_python`, extra keys and governance summary are not authenticated by this function.
- Exact original SHA, strict typed fields, independently reconstructed complete GCD product, all 397 direct fan bounds, and separately pinned governance should be required for release. The master runs verifier without `--all` and stock smoke GCD at L=65520, not full exact GCD checks.

`probe.py` runs a combined controlled local mathematical-fact mutation against a copy of the register, preserving the original file. See `probe.json` for observed result.
