"""Exact small-plane regression for the multiple-spare ray-cap lemma."""

from collections import Counter
from itertools import combinations


def check():
    cases = 0
    for q in (3, 5, 7, 11):
        directions = [(1, t) for t in range(q)] + [(0, 1)]
        for k in range(1, q):
            # Delete x=offset_x and y=offset_y. Any independent pair is
            # carried to these by an invertible affine change of coordinates.
            allowed = directions[1:-1]
            spare_sets = combinations(allowed, k) if q <= 7 else [allowed[:k]]
            for spare in spare_sets:
                for ox, oy in ((0, 0), (1, q - 1)):
                    # Common denominator k*q*(q-1) for individual points.
                    den = k*q*(q - 1)
                    points = []
                    for x in range(q):
                        for y in range(q):
                            dx, dy = x - ox, y - oy
                            if dx % q and dy % q:
                                w = k + int(any((a*dx + b*dy) % q == 0 for a, b in spare))
                                points.append((x, y, w))
                    if sum(w for _, _, w in points) != den:
                        raise ValueError("Incorrect normalization")
                    for a, b in directions:
                        hist = Counter()
                        center = (a*ox + b*oy) % q
                        for x, y, w in points:
                            hist[(a*x + b*y) % q] += w
                        mass = 0 if (a, b) not in allowed else k + int((a, b) in spare)
                        expected = [
                            mass*(q - 1) if c == center else k*q - mass
                            for c in range(q)
                        ]
                        if [hist[c] for c in range(q)] != expected:
                            raise ValueError(f"Histogram mismatch: {(q, k, spare, ox, oy, a, b)}")
                    cases += 1
    print(f"Exact ray histogram checks passed in {cases} small-plane cases.")


if __name__ == "__main__":
    check()
