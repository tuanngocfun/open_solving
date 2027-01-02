# Wave 100 independent exact factor-pool review

**Scoped PASS.** Reconstruct all eligible primes for L=55,440 and 65,520, independently of the incoming hardcoded lists.

Replay (stdlib, source directory contains original extracted input):

```bash
python3 -B gcd_independent.py ../incoming > gcd_independent.json
python3 -BO gcd_independent.py ../incoming > gcd_independent_BO.json
cmp gcd_independent.json gcd_independent_BO.json
```

Independent full-power route computes gcd(2^L−1,3^L−1). Independent modular-power Euclidean route computes gcd(2^L−1,(3^L mod (2^L−1))−1), taking absolute gcd (including L=1). Both match for L=1..200 and the two large periods. For the latter, generate the first 28,615 primes by deterministic Eratosthenes sieve through 332,641; divide the exact GCD by each dividing prime until exhausted. **Remainder=1** in both cases. This is a completeness test, not an assumed factor-size cap: positive leftover would fail the proof. Every emitted prime independently satisfies both power congruences. Each multiplicative order computed by successive multiplication until first return to 1, not divisor stripping. Reconstruct each prime record and SHA of canonical JSON before importing stock module.

| L | GCD bits | Distinct primes | sum 1/(p−1) | sum 1/lcm(ord_p2,ord_p3) |
|---:|---:|---:|---:|---:|
| 55,440 | 489 | 55 | 281857/266112 | 21493/18480 |
| 65,520 | 506 | 56 | 230569/224640 | 4519/4095 |

Complete receipt equality with independently reconstructed large rows, including exact GCD digest, table hash, valuation, both orders, joint order and receipt hash. All 200 small GCDs match, including 89 G=1 periods whose complete empty-pool receipts match. Eight malformed period inputs rejected. B and BO JSON byte-identical.

**Interpretation:** The 55/56 prime pools are complete for pure covers with period dividing the respective L. The exact joint masses exceed one; the mass bound alone cannot exclude either period, but the verified complete pools support a strict finite-window fan upper certificate if independently reproduced. This is neither a global Erdős #203 solution nor evidence of historical cohort/provenance coverage. Do not increment the GE100 frontier merely for two named periods outside the cohort without independent cohort checking.
