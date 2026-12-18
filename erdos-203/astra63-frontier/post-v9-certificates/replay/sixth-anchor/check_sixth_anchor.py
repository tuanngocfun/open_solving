#!/usr/bin/env python3
"""Exact six-anchor pure/noncube replay. See README.md for dependencies."""
from argparse import ArgumentParser
from functools import lru_cache
from fractions import Fraction as F
from itertools import repeat
from math import gcd
from pathlib import Path
import sys
import numpy as np


def read_args():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mod144", type=Path,
                   default=Path(__file__).resolve().parent.parent/"mod144",
                   help="Path to the previous mod144 replay directory")
    p.add_argument("--budgets", type=int, nargs="+", default=(1731, 1732),
                   help="Fixed-prime budgets to evaluate in every orbit")
    return p.parse_args()


def main():
    if not __debug__:
        raise RuntimeError("Do not pass -O to the verifier.")
    args = read_args()
    root = args.mod144.resolve()
    if not (root/"frontier_base.py").is_file():
        raise FileNotFoundError(f"Expected the previous mod144 replay at {root}")
    assert all(0 < n <= 10_000 for n in args.budgets)
    assert len(set(args.budgets)) == len(args.budgets)
    sys.path.insert(0, str(root))
    import frontier_base as f
    from noncube_lift import lifted, prior
    from sparse_tail import sparse_data
    from verify144 import max_splits, S

    def reduce_form(t):
        # K0 = <(36,72)>, the order-four kernel of chi_37 restricted to K.
        g, a, b = t
        h = gcd(g, 36*(a+2*b))
        return h, a % h, b % h

    class Geometry:
        def __getattr__(self, name):
            return getattr(f, name)

        @staticmethod
        def tails_for(coeffs):
            return [
                (grp, u, u[0]*c)
                for (grp, g), c in sorted(coeffs.items())
                for u in sorted(set(map(reduce_form, f.primitive_type(g))))
            ]

    tail, extra, orders = sparse_data(Geometry())
    assert (orders, len(extra)) == (162, 41)
    chi37 = f.profile(37, 36)
    assert chi37 == (36, 1, 26)
    assert f.rows[37] == 36 and 37 not in f.used
    assert gcd(36, f.hit(chi37, 12, 24)) == 12
    assert f.hit(chi37, 36, 72) == 0

    rows = []
    for p, e, grp, u0, c0, _ in f.finite_profiles(extra):
        if p == 37:
            continue  # the reference law gives the new anchor zero mass
        u = reduce_form(f.profile(p, e))
        assert u[0] % u0[0] == 0
        rows.append((grp, u, c0*F(u[0], u0[0])))
    assert len(rows) + 1 == len(f.finite_profiles(extra))
    forms = sorted({u for _, u, _ in rows+tail})
    max_budget = max(args.budgets)
    worst = {n: (-1, (), -1, ()) for n in args.budgets}
    bank = prior()
    checked = 0

    for rep in f.orbit_reps(False):
        weights = np.array(lifted(bank, rep), dtype=np.int64)
        cells = f.safe_cells(False, rep)
        assert len(weights) == len(cells) and np.all(weights >= 0)
        total = sum(map(int, weights))
        assert 0 < 6*total < 2**63
        xyz = np.array([((x+12*z) % 144, (y+24*z) % 144)
                        for x, y in cells for z in range(3)], dtype=np.int64)
        x, y = xyz.T
        chi = (x+26*y) % 36
        bins = {}
        for h, a, b in forms:
            tags = (a*x+b*y) % h
            order = np.argsort(tags, kind="stable")
            sorted_tags = tags[order]
            first = np.r_[0, np.flatnonzero(sorted_tags[1:] != sorted_tags[:-1])+1]
            bins[h, a, b] = order, first

        for t37 in range(12):
            stop = (chi == t37).reshape(-1, 3)
            removed = stop.sum(axis=1)
            assert np.all((removed == 0) | (removed == 1))
            mass6 = (np.where(removed == 0, 2, 3)[:, None]*(~stop)*weights[:, None])
            assert np.all(mass6.sum(axis=1) == 6*weights)
            assert not np.any(mass6[stop])
            flat = mass6.ravel()

            @lru_cache(None)
            def mass(u):
                order, first = bins[u]
                return int(np.add.reduceat(flat[order], first, dtype=np.int64).max())

            def cost(u, c):
                # Directed upward rounding at scale S, all integer arithmetic.
                return -(-(S*c.numerator*mass(u))//(c.denominator*6*total))

            far = [0, 0, 0]
            for grp, u, c in tail:
                far[grp] = max(far[grp], cost(u, c))
            R = [[], [], []]
            for grp, u, c in rows:
                R[grp].append(cost(u, c))
            for grp in range(3):
                R[grp].extend(repeat(far[grp], max_budget))
            for n in args.budgets:
                z, split = max_splits(R, n)
                worst[n] = max(worst[n], (z, rep, t37, split))
            checked += 1
    assert checked == 48*12
    print("six-anchor orbits", checked)
    for n in args.budgets:
        print("budget", n, "upper numerator and witness", worst[n],
              "at scale", S*S, "excludes", worst[n][0] < S*S)


if __name__ == "__main__":
    main()
