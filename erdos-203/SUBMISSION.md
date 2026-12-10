# Finite-square submission draft for author review

The [covering-system manuscript and certificates](binomial-hybrids/README.md) describe the separate covering-system results. For the latest mod-36 package use [SUBMISSION_COVERING.md](SUBMISSION_COVERING.md), not this finite-square draft.

**Problem number** 203

**What is this?** A verified partial result (a case, a bound, an exact value)

**Links** Optional when using the self-contained argument and checker below. If you publish the proof files, put the accessible PDF and Lean URLs here, one per line.

**Write-up draft** The guide asks the submitter to write the final account personally. Use the following mathematical details for that account.

For each nonnegative integer $d$, define $M(d)$ to be the least positive integer $m$ coprime to six such that $2^k3^\ell m+1$ is composite for every $0\le k,\ell\le d$. Problem 203 asks for a single $m$ that works for every pair of nonnegative exponents. On the finite squares of radii zero through nine the exact minima, in order, are

    5, 19, 109, 439, 1301, 9403, 23731, 191629, 427771, 645529.

Every admissible $m\le1{,}000{,}000$ produces a prime already with $k,\ell\le10$. Thus nine is the greatest radius attained for multipliers up to one million, and any solution of the original problem exceeds one million. The existence question remains open.

For a hand check, the radius-one winner $m=19$ gives 20, 39, 58 and 115. The smaller eligible values 1, 5, 7, 11, 13 and 17 each produce a prime on that square, respectively 2, 11, 43, 23, 79 and 103.

The proof exhausts finite ranges. For each proposed minimum it verifies every cell for the candidate and rejects each smaller eligible candidate. Composite means having two factors at least two. Lean proves the equivalence with the existence of a divisor between two and the square root, inclusive, before evaluating trial division. A separate Python calculation fixes each multiplier of the form $a=2^k3^\ell$ and marks the arithmetic progressions in which $am+1$ has a proper prime divisor. Intersecting these masks tests all eligible $m$ simultaneously. The check below runs with standard Python 3.8 or later.

```python
"""Independent verification by sieving arithmetic progressions (Python 3)."""
from math import gcd, isqrt


def primes_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            start = p*p
            sieve[start::p] = bytes([0]) * ((limit-start)//p+1)
    return [i for i in range(2, limit+1) if sieve[i]]


def composite_mask(a, limit, primes):
    """Entry m is set exactly when a*m+1 has a proper prime divisor."""
    mask = bytearray(limit + 1)
    for p in primes:
        if p*p > a*limit+1:
            break
        if a % p == 0:
            continue
        first = (-pow(a, -1, p)) % p
        if a*first+1 == p:
            first += p
        if first <= limit:
            mask[first::p] = bytes([1]) * ((limit-first)//p+1)
    return mask


def minima(depth, limit):
    primes = primes_to(isqrt(6**depth * limit + 1))
    candidates = [m for m in range(1, limit+1) if gcd(m, 6) == 1]
    result = []
    for d in range(depth+1):
        for k in range(d+1):
            for l in range(d+1):
                if max(k, l) == d:
                    mask = composite_mask(2**k * 3**l, limit, primes)
                    candidates = [m for m in candidates if mask[m]]
        result.append(min(candidates, default=None))
    return result


if __name__ == "__main__":
    # In 2m+1, m=1 gives the prime 3 and m=4 gives the square 9.
    mask = composite_mask(2, 4, primes_to(3))
    assert not mask[1] and mask[4]
    expected = [5, 19, 109, 439, 1301, 9403, 23731, 191629, 427771, 645529, None]
    actual = minima(len(expected)-1, 1_000_000)
    if actual != expected:
        raise ValueError(actual)
    print(actual)
```

Bloom states the unrestricted question (https://www.erdosproblems.com/203). The October 14 report studies restrictions on covering periods (https://erdosproblemaday.com/day/203-the-quotient-lemma-lines-close-the-open-pools). The discussion thread records a shallow search from ten to one hundred billion (https://www.erdosproblems.com/forum/thread/203). This submission concerns the exact minima on exponent squares. No priority or record lower bound is claimed.

**Which AI did what** OpenAI Codex (GPT-6) selected the finite question using the supplied model notes, wrote the Lean proof, independent Python sieve and LaTeX draft, and ran the checks. The supplied Claude Sonnet 5.5 note discussed verification, and the GPT and Gemini notes informed target selection. Add any checks you personally performed before sending.

**Name, email and publication** Enter your own required email and optional credit name. Choose whether to allow publication.
