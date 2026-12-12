"""Exact replay of the noncube off-base extension; also checks the cube branch."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from verify_offbase_pilot import offbase
from verify_three_nonfull import exact_stage5_saving, verify_forest
from verify_hybrid_saturation import (
    check, check_local, cube_base, cube_three_exceptions, single_exception,
)

def cube_stage5_saving():
    # Reuse the pinned arithmetic check for p=11's projection and delta_5.
    check(exact_stage5_saving() == F(50, 6177), "pure stage-five base check")
    live = [(k, l) for k, l in product(range(12), repeat=2) if k % 3 or l % 3]
    check(len(live) == 128, "punctured base size")
    overlap = Counter()
    for a, b, t in product(range(1, 5), (1, 6), (0, 1)):
        total = sum(k % 2 == t and (
            pow(2, k, 5)*pow(3, l, 5) % 5 == a
            or pow(2, k, 7)*pow(3, l, 7) % 7 == b) for k, l in live)
        overlap[F(total, len(live))] += 1
    check(overlap == {F(5, 32): 8, F(3, 16): 8}, "cube parity overlap")
    return min(overlap)/(25*4*F(29, 100)*F(71, 100))


def main():
    check_local()
    verify_forest()
    plain, lines = single_exception()
    base = cube_base()
    cube_three_exceptions(plain, lines, base)

    # Same outer arithmetic and enlarged exception census as in the cube
    # calculation. Inject the off-base saving instead of the cube base gain.
    # The argument justifying this substitution is in hybrid-four-nonfull.md.
    gain = offbase()
    other = F(100, 3569)
    d, e, g = (lines[p] for p in (23, 47, 71))
    check(d >= plain and e >= plain, "projection increment sign")
    routes = (
        plain + 3*other,
        max(d, e, g) + 2*other,
        d + F(11, 10)*(e - plain) + other,
        g + F(7, 6)*(max(d, e) - plain) + other,
        g + F(7, 6)*(d - plain) + F(77, 60)*(e - plain),
    )
    guarded = tuple(b - gain for b in routes)
    expected = F(35340450446307000671, 35690000000000000000)
    check(guarded[0] == max(guarded) == expected < F(991, 1000),
          "worst noncube upper bound")
    check(not any(b < 1 for b in routes),
          "zero saving negative control")
    print("Noncube route bounds:", *(str(v) for v in guarded))
    print("Noncube worst:", expected)

    cube_gain = F(569444984779096, 10**15) - base
    diagonal = cube_stage5_saving()
    check(diagonal == F(125, 16472), "cube stage-five deduction")
    cube_gap = 1 - (routes[-1] - cube_gain - diagonal + other)
    noncube_gap = 1 - (guarded[-1] + other)
    check(cube_gap == F(110989350836218198762389743,
                       173570307591600000000000000000) > 0
          and noncube_gap > 0, "one-outsider exclusion")
    check(cube_gap - diagonal < 0, "diagonal-disabled negative control")
    print("Two-outsider gaps (noncube, cube):", noncube_gap, cube_gap)


if __name__ == "__main__":
    main()
