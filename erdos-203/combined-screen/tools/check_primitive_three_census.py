"""Independent prime-first census; does not import the moment verifier."""
from collections import Counter
from math import isqrt, lcm

T = 4_000_000
Q = 32767


def order(x, p, factors):
    d = p - 1
    for r in factors:
        while d % r == 0 and pow(x, d//r, p) == 1:
            d //= r
    return d


def main():
    prime = bytearray(b"\1") * (T + 2)
    prime[:2] = b"\0\0"
    for p in range(2, isqrt(T+1)+1):
        if prime[p]:
            prime[p*p::p] = b"\0" * (1+(T+1-p*p)//p)
    trial = [p for p in range(2, isqrt(T+1)+1) if prime[p]]

    counts = Counter()
    for p in range(5, T+2, 2):
        if not prime[p]:
            continue
        n, factors = p-1, []
        for r in trial:
            if r*r > n:
                break
            if n % r == 0:
                factors.append(r)
                while n % r == 0:
                    n //= r
        if n > 1:
            factors.append(n)
        odd = [r for r in factors if r >= 5]
        if odd and odd[-1] > Q:
            continue
        if lcm(order(2,p,factors), order(3,p,factors)) == p-1:
            counts[len(odd)] += 1

    expected = {0: 14, 1: 8339, 2: 74049, 3: 52581, 4: 8928, 5: 273}
    if counts != expected:
        raise ValueError(f"census mismatch: {counts!r}")
    print(dict(sorted(counts.items())))


if __name__ == "__main__":
    main()
