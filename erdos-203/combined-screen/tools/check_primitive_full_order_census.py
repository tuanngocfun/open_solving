"""Independent prime-first check of full-order census and wheel eligibility."""
from collections import Counter
from math import isqrt, lcm

from verify_primitive_full_order_tail import CENSUS_LAST_STAGE, LONG_CENSUS, SHORT_CENSUS


def order(a, p, primes):
    d = p-1
    for r in primes:
        while d % r == 0 and pow(a,d//r,p) == 1:
            d //= r
    return d


def main():
    n = LONG_CENSUS+1
    # Separate odd-only sieve; factor p-1 by trial division and descend
    # the two multiplicative orders separately.
    flag = bytearray(b'\1')*((n+1)//2)
    flag[0] = 0
    for i in range(3,isqrt(n)+1,2):
        if flag[i//2]:
            flag[i*i//2::i] = b'\0'*(1 + (len(flag)-1-i*i//2)//i)
    trial = [2]+[i for i in range(3,isqrt(n)+1,2) if flag[i//2]]
    counts = Counter()
    for p in range(5,n+1,2):
        if not flag[p//2]:
            continue
        v, factors = p-1, []
        for r in trial:
            if r*r>v:
                break
            if v%r == 0:
                factors.append(r)
                while v%r == 0:
                    v//=r
        if v>1:
            factors.append(v)
        q = factors[-1]
        if q>CENSUS_LAST_STAGE or (q>127 and p-1>SHORT_CENSUS):
            continue
        if lcm(order(2,p,factors),order(3,p,factors)) != p-1:
            continue
        if q>=5 and ((p-1)%24 not in (4,6,10,12,16,18) or
                     (p-1)%5==4 or (p-1)%7==6):
            raise ValueError(f"wheel rejected genuine row {p}")
        counts["base" if q<5 else "5..127" if q<=127 else "131..499"] += 1
    expected = {"base":14, "5..127":35749, "131..499":29589}
    if counts != expected:
        raise ValueError(f"census mismatch: {counts!r}")
    print(dict(counts))


if __name__ == "__main__":
    main()
