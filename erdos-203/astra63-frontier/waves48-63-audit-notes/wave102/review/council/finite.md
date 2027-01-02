# Finite-arithmetic council vote

**RATIFY SCOPED 32/32 finite pure-cover certificates.** This is a mathematical conclusion from the independently checked exact factor pools and finite fan counting, not acceptance of the stock general-purpose gate, the complete PR, or hybrid claims.

Independent `finite_check.py` cross-joins the 32 exact GCD receipts, 32 direct fan receipts and original certificate rows. The IDs are distinct and all exceed 11,000,000. Exact product bit lengths, full-GCD equality flags, centers, width, prime count, B, H-B, n and positive strict margins agree on every row. The independent GCD source explicitly computes full powers and performs the mathematically sound Mersenne fold before full integer equality against the entire factor product; a separate deterministic sieve verifies each prime and each valuation. The fan implementation enumerates all center fibres, including the empty choice, and maximizes exact remainder contributions for each leaf over the finite grid. Its H-B comparison is an identity, not independent DP verification.

A third implementation recomputed the two tightest certificates without bitsets or sorted-mask pruning: positive-exponent translation (+1,+1), explicit residue arrays, Counter of remaining points for every leaf and every center assignment (35 assignments each). Output:

| L | n | H | B | n-B |
|---:|---:|---:|---:|---:|
| 12,383,280 | 4,000 | 4,888 | 3,999 | 1 |
| 14,651,280 | 4,000 | 4,878 | 3,998 | 2 |

For any assignment of at most one fibre per prime, condition on the center union U. Its covered points are at most |U| plus the sum of each remaining prime's maximum fibre in the complement; maximizing over all possible U gives the reported B. The inequality is valid even if leaf events overlap, since the sum only overestimates their union. A common m realizes only a subset of these independent assignments; m divisible by p gives empty fibre. Positive-exponent translation permutes residues, since 6 is invertible for p>=5. For d|L, G(d)|G(L), so the same noncover witness applies to the smaller pool. It does not certify the uncovered integer is prime and does not rule out extra-prime or polynomial-coset covers.

**Governance:** Keep GE100 557/557 unchanged as separate canonical cohort; add 32 Beyond-GE100 records in their own register. These finite proofs are new explicit certificates but also follow from inherited v9 minimum-size theorem conditional on that theorem's acceptance, because the complete pools contain <1,200 primes. Do not call them new universal theory. PR #2 remains HOLD, Issues #3/#4 remain OPEN.
