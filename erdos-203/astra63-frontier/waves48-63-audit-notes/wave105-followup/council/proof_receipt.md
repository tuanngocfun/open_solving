# Independent council — proof-carrying finite-grid receipt

**Vote: RELEASE bounded receipt prototype; HOLD production authentication for W105 large periods and unrestricted K.**

## Correctness argument

For a declared period L, the checker directly recomputes $G(L)=\gcd(2^L-1,3^L-1)$. Every supplied factor must be sorted, distinct, trial-prime and divide the residual exactly the declared number of times; terminal residual 1 implies complete prime support, including multiplicity. For each integer $e=1,\ldots,M$, the same procedure independently authenticates $G(e)$. Since $p\mid G(e)$ iff its joint order divides e, the union of these supports is precisely all primes with joint order at most M. Taking the set difference from the base and restricting $p>q_{\min}$ authenticates the actual finite external set and its cardinality. K need merely be at least this count: the checker uses the complete set rather than filling a hypothetical K-prime budget.

For any choice of one target residue per center prime, let U be the union of their realized grid fibres. Every other prime covers at most its maximum single fibre in the residual S minus U; hence the actual union is bounded by the center union size plus these independent maxima, even if leaves overlap. The product of the centers' full residue alphabets is exhausted, including unattainable/empty residues (0 is always empty). This is sound for arbitrary per-prime targets and thus for common multiplier targets. A strict bound below grid size excludes covering that grid; a non-strict bound is inconclusive, not a cover. This is a conditional bounded external-order exclusion only.

## Independent executable check

Run `python3 -B proof_receipt_check.py` and `python3 -BO proof_receipt_check.py` from this directory. The checker generates seeded random small instances, factors exact integers independently by straightforward trial division, computes joint orders by direct multiplication, forms residue fibres from literal 2^a3^b, and computes actual union maxima using iterative reachable bitmask sets. It independently recomputes the fan score over all center residues; it does not use the producer's Counter-based routine. It also invokes the actual CLI on malformed JSON and certificates.

589/589 completed randomized oracles (540 strict exclusions, 49 inconclusive; 11 over oracle enumeration budget intentionally skipped) agree with the verifier, including 0 false exclusions; the largest relaxation gap was 3. 13/13 extra CLI negatives reject, including oversize input, nested duplicate JSON key, false valuation, wrong period, unsupported order cap, duplicate centers, malformed K/NaN, and attempted global-proof metadata. Both Python flag modes produce byte-identical result JSON. See `proof_receipt_B.json` and `proof_receipt_BO.json`.

## Scope and remaining gate

This prototype deliberately restricts L<=4096, M<=300, deterministic factors <=10^8, grid <=2500 points, center states <=100,000 and work <=50,000,000. It is not a verifier of W105's large L near 10 million; it fails closed outside those resource limits. The receipt's hash identifies its actual input bytes but is not an externally authenticated expected research instance. A production caller must pin the intended period, external cutoff, grid and claim against an independent manifest, and use the scalable exact GCD and order-census evidence delivered by the other specialists. No unbounded K or universal Erdős #203 result follows. No PR or issue closure is justified.
