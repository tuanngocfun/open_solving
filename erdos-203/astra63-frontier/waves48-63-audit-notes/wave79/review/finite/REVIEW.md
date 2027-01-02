# Wave 79 T06/T09 independent finite review — PASS numerical, HOLD provenance

Base commit `70c6167b38ffe2e745abfa824d304f129e0824e9`. No W62 private 688-period queue accessed, reconstructed or published. Public inputs are exactly the two pinned W64/W62 S19 in95 lists, 191 and 106 unique entries, W62 subset W64, giving 85 public keys.

## Original source live replays

- `ERDOS_REPO_DIR=/tmp/repo_w79 python3 -B -O w79_t06_s19_all85_public_gmp_verify.py`: PASS, exit 0, 58,494 ms on this machine, 85/85 full GMP, all ten named checks true. 16,548 divisor bins, 6,045 known prime occurrences, 36 residual products verified prime/order, worst L=10,713,780 with charge 194447/194796 and strict margin 349/194796. These are the same public numerical claims as W78.
- `ERDOS_REPO_DIR=/tmp/repo_w79 python3 -B -O w79_t09_council_scope_and_provenance.py`: PASS, 222/222 prior pins, 78/78 manifest files, root scope SHA and zero hygiene flags. This is a byte-level manifest and heuristic privacy check on W78, not a proof that every possible form of private content is absent. This actual execution found zero flagged entries. The separate T10 preflight is outside this track.

## New independent support/valuation certificate

A separately written C++17 linear SPF sieve enumerates **every prime** through 22M, factors each p−1, computes the full exact common order of 2 and 3 mod p by successive prime-factor reduction, and only then assigns that prime to the public periods divisible by its order. It does not use prior per-period divisors, GCD stripping, or source code. This fresh census produces 6,045 rows in 1.615 wall seconds (standalone command, machine-specific). Python independently checks every distinct prime by exhaustive trial division, checks exact order by testing each prime divisor of e, compares every known count and rational charge to the pinned W78 per-period records, certifies 36 remaining products by trial division and exact order, and reconstructs every valuation via modular exponentiation modulo successive powers.

| New independent evidence | Count |
|---|---:|
| Public periods | 85/85 |
| Known prime occurrences | 6,045 |
| Residual prime occurrences | 36 |
| Distinct prime occurrences summed over periods | 6,081 |
| Distinct primes across all periods | 2,633 |
| Sum of multiplicity exponents | 6,328 |
| Max valuation | 6 |
| Exact charges matching W78 | 85/85 |
| Candidate prime-power products matching pinned independent full-GCD bit lengths | 85/85 |
| Local malformed-census rejections | 4/4 |

**Exactness justification.** The reconstructed prime-power product M divides G=gcd(2^L−1,3^L−1): each included factor is certified prime, distinct within the period, and both powers are 1 mod each included prime power. Every prime divisor of G is coprime to 6, and thus ≥5. If M were a proper divisor then G/M would be an integer ≥5; G would necessarily have greater bit length than M. Since every computed product has the same bit length as the independently generated W78 full GMP gcd, exact equality follows, conditioned on those pinned per-period GCD bits (reconfirmed at boundary by T06 and aggregate full-GMP live results). No claim that this bit-length argument establishes those GCD bit counts without the earlier full-power replay. The new certificate includes explicit prime, order, exponent triples and integer product for each public L.

## Governance

HOLD for merge and issue #3 closure. The historical missing S19 artifacts remain 85, even though all their public period bounds now have exact new arithmetic evidence. S18 and all other GE100 provenance/replay obligations remain outside this audit. Full support products are not a certificate of unrestricted/global Erdős #203 or proof B1–B5. The direct finite setting and original one-class per-prime union-bound scope remain unchanged.

## Reproduce

Run in this directory. `REPO` is a checkout at the pinned commit; `PKG` is the original extracted W79 source directory.

```sh
ERDOS_REPO_DIR="$REPO" python3 -B -O "$PKG/w79_t06_s19_all85_public_gmp_verify.py" > t06-live.json
ERDOS_REPO_DIR="$REPO" python3 -B -O "$PKG/w79_t09_council_scope_and_provenance.py" > t09-live.json
g++ -std=c++17 -O3 -Wall -Wextra census_known_orders.cpp -o /tmp/w79_census_known
keys=$(python3 -B -O "$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes/wave78/review/finite/public_gap_keys.py" "$REPO")
/tmp/w79_census_known 22000000 $keys > known_order_census.tsv
python3 -B -O check_exact_support.py "$REPO" . > exact_support_summary.json
python3 -B -O test_support_mutations.py "$REPO" > support_mutations.json
```
