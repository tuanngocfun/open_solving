#!/usr/bin/env python3
"""Exact Fraction verifier for Convex lambda-Split Theorem and SCARF_QUAD / BBMST_CLAMP."""
from __future__ import annotations
import random
from fractions import Fraction

def H(z: Fraction, delta: Fraction) -> Fraction:
    return max(Fraction(0), z - delta) / (1 - delta)

def main():
    delta = Fraction(3, 20)
    # 1. Convex lambda-split: 720 exact points
    vals = [Fraction(k, 20) for k in range(12)]
    lams = [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)]
    checked = 0
    for x in vals:
        for y in vals:
            for lam in lams:
                lhs = H(x + y, delta)
                rhs_conv = lam * H(x / lam, delta) + (1 - lam) * H(y / (1 - lam), delta)
                rhs_part = (max(Fraction(0), x - lam * delta) + max(Fraction(0), y - (1 - lam) * delta)) / (1 - delta)
                assert rhs_conv == rhs_part, "Algebraic identity mismatch"
                assert lhs <= rhs_part, "Convexity inequality failed"
                checked += 1
    print(f"Convex lambda-split exact checks: {checked}/{checked} PASS")

    # 2. Counterexample to naive LP(core) + Scarf(rest)
    x0 = delta
    y0 = delta
    true_val = H(x0 + y0, delta)  # 3/17
    naive_sum = H(x0, delta) + Fraction(3, 68)  # 3/68
    assert true_val == Fraction(3, 17) and true_val > naive_sum
    print(f"Counterexample to naive LP+Scarf: H(3/10)={true_val} >> H(3/20)+Scarf(3/20)={naive_sum} PASS")

    # 3. SCARF_QUAD & BBMST_CLAMP adversarial exact Fraction checks
    rng = random.Random(20261223)
    d2 = Fraction(1)
    quad_n = 0
    clamp_n = 0
    for _ in range(5000):
        k = rng.choice([2, 3, 4])
        ys = [Fraction(rng.randint(0, 40), rng.randint(1, 10)) for _ in range(k)]
        ws = [rng.randint(1, 20) for _ in range(k)]
        W = sum(ws)
        ps = [Fraction(w, W) for w in ws]
        mu = sum(p * y for p, y in zip(ps, ys))
        m2 = sum(p * y * y for p, y in zip(ps, ys))
        if m2 == 0:
            continue
        lhs = sum(p * max(Fraction(0), y - d2) for p, y in zip(ps, ys))
        if mu <= m2 / (2 * d2):
            rhs = mu - d2 * mu * mu / m2
            quad_n += 1
        else:
            rhs = m2 / (4 * d2)
            clamp_n += 1
        assert lhs <= rhs, f"SCARF violation: {lhs} > {rhs}"
    print(f"SCARF_QUAD ({quad_n}) + BBMST_CLAMP ({clamp_n}) adversarial checks: 0 violations PASS")
    print("VERIFY_LAMBDA_SPLIT_AND_SCARF: PASS")

if __name__ == "__main__":
    main()
