# Independent threshold council: scoped RELEASE, overall HOLD

## Exact independent checks

The smaller-witness records are valid. I checked both full-factor pools by
direct integer GCD, exact product equality, independent trial primality and
the two period congruences. Reconstructed every indexed point by
`(i // (isqrt(n)+1) % L, i % (isqrt(n)+1) % L)` for `0 <= i < n`.
All six sets have exactly n distinct points and match the Python point
digests. This agrees with the stock sorted generator, since these coordinate
ranges never wrap the periods.

Using positive modular products and exact inverses, I independently rebuilt
each prime's residue partition, with zero as the empty representative.
All six H values and full assignment counts match; independently
re-evaluated both stored attaining center assignments and their leaf
maxima. Independently enumerated all 70 width-two center tuples with
unpruned leaf maxima and recovered both strict bounds. For widths three
and four this council checked the receipts and witnesses, relying on the
two specialist exhaustive enumeration routes for optimality (an attaining
witness alone does not certify a global maximum).

| L | Width | n | H | H−n | U | H−U | n−U |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 55,440 | 2 | 1253 | 1536 | 283 | 1252 | 284 | 1 |
| 55,440 | 3 | 922 | 1156 | 234 | 921 | 235 | 1 |
| 55,440 | 4 | 676 | 872 | 196 | 675 | 197 | 1 |
| 65,520 | 2 | 1039 | 1254 | 215 | 1038 | 216 | 1 |
| 65,520 | 3 | 693 | 852 | 159 | 692 | 160 | 1 |
| 65,520 | 4 | 551 | 676 | 125 | 550 | 126 | 1 |

The 178 recorded trials have the stated coarse increments of 25, and
the refined intervals start immediately after the preceding tested coarse
point; earlier tested points fail and each reported smaller point passes.
This establishes explicit smaller witnesses, not minimal n. The sets are
not nested when grid width changes at a square, and even nested windows
need not yield monotonic normalized strict margins. Skipped integer sizes
in earlier coarse intervals were never checked. Prefer the original six
witnesses for robust positive margins, the smaller ones for benchmark
efficiency. Both `python3 -B council_threshold.py` and `-BO` generated
byte-identical receipts.

## What to explore next

The prior repository's independently replayed period-12,252,240 exclusion
already implies both target exclusions, so neither the six original nor six
smaller certificates should add a period to the mathematical frontier.
The 180-divisor union is also entirely inside an existing theorem. Retain
canonical GE100 160/557 with 397 unresolved and historical unknown.

Prioritize the method's **marginal novelty**, not the speed of yet another
small-period exclusion:

1. Construct a candidate ledger of fixed-period IDs *outside* prior
   excluded divisor families and other verified order/cardinality bounds.
   Record the precise prior theorem applicability per candidate and
   disjointness from the GE100 certified set. Do not count any exclusion
   without a fresh complete proof.
2. For future authorized periods, independently reconstruct the full
   GCD prime powers (or a rigorous certified conservative residual-tail
   contribution). Factorization completeness, exact membership, and
   fixed-period covering semantics are necessary; a large prime sieve or
   positive witness alone cannot exclude omitted primes.
3. Use exact low-width fans to rank grid dimensions/point subsets and
   center choices by strict margin, resource cost, and candidate novelty.
   Wider fan/conditional center choices are safe if each conditional upper
   is independently valid, and minimization occurs *before* the final
   maximum over common center assignments. Require two independently
   regenerated exact upper bounds for any new exclusion. Then consider
   compact SAT/RUP certificate on the smaller point subset for an
   alternative proof family. A limited n sweep is optimization only,
   not a new theorem or exhaustive lower bound.

The existing Batch 1B remains NOT_EXECUTED; this is a recommendation for
future work, not authorization to unlock it. Close neither Issue #3 nor
#4; retain PR #2 HOLD because historical provenance, full semantic
contracts and original H3 obligations remain unresolved. The fixed-pool
proof does not establish primality of an uncovered value or rule out
unrestricted compositeness.
