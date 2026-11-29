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
