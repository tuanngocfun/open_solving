"""Exact linear-time split oracle for descending nonnegative prefix inputs.

No prime data or geometry is consumed by this module itself.
The objective's numerator is S*(a+b+c)-a*b, with a and b
clipped to S. The denominator is S**2.
"""
from operator import index


def _prefix(source, n, scale=None):
    if len(source) < n + 1:
        raise ValueError("prefix vector too short")
    v = [index(x) for x in source[:n + 1]]
    if v[0] != 0:
        raise ValueError("prefix must start at zero")
    prev = None
    for left, right in zip(v, v[1:]):
        step = right - left
        if step < 0 or (prev is not None and step > prev):
            raise ValueError("increments must be nonnegative and descending")
        prev = step
    return v if scale is None else [min(x, scale) for x in v]


def max_split(prefixes, n, scale):
    """Return (maximum integer numerator, lexicographically greatest split).

    Requires every group to provide a length >= n+1 prefix (zero-pad
    rows if appropriate). This routine has no constraints beyond i+j+k=n;
    arbitrary additional placement constraints must not be silently ignored.
    """
    n, scale = index(n), index(scale)
    if n < 0 or scale <= 0:
        raise ValueError("invalid budget or scale")
    raw_a, raw_b, raw_c = prefixes
    a = _prefix(raw_a, n, scale)
    b = _prefix(raw_b, n, scale)
    c = _prefix(raw_c, n)
    best = (-1, ())
    j = n
    for i, ai in enumerate(a):
        r = n - i
        j = min(j, r)
        # F_i(j)-F_i(j-1), with j staying rightmost on a tie.
        while j and (scale-ai)*(b[j]-b[j-1]) < scale*(c[r-j+1]-c[r-j]):
            j -= 1
        k = r-j
        value = scale*(ai+b[j]+c[k])-ai*b[j]
        best = max(best, (value, (i,j,k)))
    return best


if __name__ == "__main__":
    from itertools import accumulate
    from random import Random

    rng = Random(2837)
    count = 0
    for n in (0, 1, 2, 25, 50):
        for _ in range(1000):
            scale = rng.randrange(1, 1000)
            p = []
            for _ in range(3):
                rows = sorted((rng.randrange(0, 70) for _ in range(n)), reverse=True)
                p.append([0, *accumulate(rows)])
            A, B, C = p
            expected = max(
                (scale*(a+b+C[n-i-j])-a*b, (i,j,n-i-j))
                for i in range(n+1) for j in range(n-i+1)
                for a,b in [(min(A[i], scale), min(B[j], scale))])
            assert max_split(p, n, scale) == expected
            count += 1
    for bad in ([1,2,3], [0,3,2], [0,1,3], [0,1]):
        try:
            max_split((bad,[0,0,0],[0,0,0]), 2, 1)
        except ValueError:
            pass
        else:
            raise AssertionError(bad)
    print(f"exact exhaustive parity: {count} cases, ties and clipping included; four invalid-prefix fixtures rejected")
