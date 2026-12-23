# Strict period registry
The registry consists of **57 distinct explicit values of $L$**. For each, the corresponding finite pure-cover family with joint-order lcm dividing $L$ is excluded, without a prime/index cutoff. This is not the count of all divisors of these L, not coverage of an interval, and not a count of novel theorems against all previous literature.

|Certificate family|Distinct values|
|---|---:|
|Corrected independently audited two-fibre LP|6|
|Independent maximal-depth GCD-direction peel|3|
|Independent complete GCD + density|3|
|Exact overlap core/forest|10|
|Factor-free residual/anchor capacity|34|
|Factor-free residual + repaired target-specific anchor|1|
|**Total**|**57**|

The six claimed but unnamed Wave36 exclusions cannot be verified from the submitted archives and are not counted. The ten prior Wave37 named periods are all independently excluded by overlap, so no double-count between previous and new proofs. The formerly HOLD L=7,207,200 is included only by the independently audited repair. Largest explicit $L=9{,}369{,}360$.

For the nine combinatorial proofs (coupled fibre and GCD peel), after proof of noncoverage the torus has at least one uncovered point among $L^2$, giving the conservative positive gap $1/L^2$. This is distinct from a direct rational density upper, marked in each record. Registry verifier binds each value to actual per-period producer replay, verifies direct arithmetic and the three newly generated density certificates, but does not replace the corresponding independent theorem proofs. See paths in CSV/JSON.

Fresh density results:
- L=144144: coverage upper 35645/36036, deficit 391/36036.
- L=648648: coverage upper 74314/81081, deficit 6767/81081.
- L=840840: coverage upper 837497/840840, deficit 3343/840840.

All three use complete factorization cofactor=1 and trial-division primality plus exact minimal joint order verification. Discovery density.py uses SymPy solely for factor discovery. The registry verifier itself uses stdlib only and independently verifies completeness by dividing out all exact distinct prime supports, not trusting an opaque factorizer. Run from the extracted workspace:
```bash
python3 -B -O w38audit/out/registry/verify_registry.py
(cd w38audit/out/registry && sha256sum -c SHA256SUMS.txt)
```
