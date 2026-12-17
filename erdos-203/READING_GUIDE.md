# Reading Erdős Problem #203

## Start here

Can one positive integer $m$, coprime to 6, make $2^k3^\ell m+1$ composite for every pair of nonnegative exponents? **That question is still open.** This repository studies two complementary ways of making progress.

1. [Finite squares](square-reading.pdf) asks about the actual numbers in a bounded grid, without requiring a covering system. It computes the least multiplier for each radius 0 through 9. At radius 10, every admissible multiplier up to one million has at least one prime value, so any solution to the original problem must exceed one million.
2. [Finite covers](preprint/Erdos203_Preprint_v9_Reading_Revision.pdf) asks which finite certificates could work on the entire grid. The answer gives necessary conditions on the fixed primes and their joint orders, not a solution or a proof of nonexistence.

## See a cover one prime at a time

Take $m=11$. Modulo 5, $3\equiv2^3$ and $2$ has order 4. Thus $5\mid 2^k3^\ell m+1$ when $k+3\ell\equiv2\pmod4$: for every residue of `ℓ`, exactly one residue of `k` works. The hit at `(2,0)` gives 45. This marks only one quarter of the residue grid; a solution by this method needs other primes to cover the rest. Adding densities is not enough because different primes may mark the same point.

For each prime $p>3$, its **joint order** $e_p$ counts the nonzero residues obtainable from the two bases $2,3$, and its **subgroup index** $i_p=(p-1)/e_p$ says how many cosets that subgroup has. A **pure cover** uses only prime-divisibility classes. The specified **hybrid model** also permits certain exponent classes from polynomial factorization. Its $1{,}200$-prime count counts only fixed primes, not algebraic classes. A finite pure cover would yield a solution by the Chinese remainder theorem; excluding finite covers does not show that some value must be prime for every multiplier.

## What the covering preprint proves

| Result | Where it applies | What to read next |
| --- | --- | --- |
| At least **1,200** distinct fixed primes, and at least **four** with $i_p>1$, including two outside `{23,47,71}` | Finite pure covers and the specified hybrid model; no order or period cap | Theorems 1.2 and 1.5; Sections 3 and 4 use different arguments |
| An **even-order index-two** prime is necessary | Both models, assuming every $i_p\le2$ | Theorem 1.3 and Corollary 1.4; the corollary separates pure/noncube from cube cases |
| No cover if all joint orders are at most **35,000**, or if all are **53-smooth and at most 100,000** | Pure covers only; 53-smooth means no prime factor exceeds 53 | Theorem 1.6 and Section 4 |

**For the ideas:** Read Section 1 for the model, then Section 2 and the first geometric figure. Section 3 builds a measure one coordinate at a time to control overlap. Section 4 uses a different measure, starting modulo 36, to bound a table of primes and, for the cardinality theorem, the primes outside it. Both routes aim for an upper bound below one: a full cover must have mass one.

**For the proof and reproducibility:** Follow the theorem-to-certificate references in Appendices A and C and the [replay guide](preprint/README.md). The reductions connect the models to inequalities; exact arithmetic replays check numerical bounds and table-dependent claims. The preprint is not an end-to-end Lean verification.

**Version boundaries:** The [submitted v9 PDF](preprint/Erdos203_Preprint_v9_ORCID.pdf) remains unchanged. The separate [Stage 7 addendum](astra63-frontier/stage7-addendum/Erdos203_Stage7_Addendum.md) is not part of that manuscript. The [earlier mod-36 manuscript](binomial-hybrids/paper.pdf) preserves the review status as of its own date; the subsequent [vcmt52 report](https://erdosproblemaday.com/submission/vcmt52) covers the three mod-36 claims, not the entire structural preprint.

This reading order adapts the [Zhuang Liu Lab Writing Guide](https://github.com/zlab-princeton-internal/writing-guide): lead with the question and contribution, then provide the evidence at the level of detail each reader needs.
