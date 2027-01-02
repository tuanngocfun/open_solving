"""Small exact countermodels for three structural mistakes; not full H3 replay."""
from itertools import product
from math import gcd, lcm
import unittest


class TestRequiredProperties(unittest.TestCase):
    def test_branch_support_is_union(self):
        cof4, r5, r6 = 143, 11, 13
        wrong = gcd(gcd(cof4, r5), r6)
        correct = lcm(gcd(cof4, r5), gcd(cof4, r6))
        self.assertEqual(wrong, 1)
        self.assertEqual(correct, 143)

    def test_degenerate_quadratic_projective_roots(self):
        for q in (5, 7, 11, 13, 17):
            for b, c in product(range(1, q), range(q)):
                def Q(x, y):
                    return y * (b * x + c * y) % q
                brute = {(1, 0)} | {(x, 1) for x in range(q) if Q(x, 1) == 0}
                got = {(1, 0), (-c * pow(b, -1, q) % q, 1)}
                self.assertEqual(got, brute)
        self.assertEqual(11 * (1 + 2 * 11) % 13, 6)

    def test_one_coefficient_per_factor(self):
        # Product of four polynomials. Only A has degree-2,3 coefficients.
        factors = [{0: 1, 2: 1, 3: 1}, {0: 1}, {0: 1}, {0: 1}]
        coefficient5 = sum(
            a[1] * b[1] * c[1] * d[1]
            for a, b, c, d in product(*(f.items() for f in factors))
            if a[0] + b[0] + c[0] + d[0] == 5
        )
        self.assertEqual(coefficient5, 0)
        self.assertEqual(factors[0][2] * factors[0][3], 1)  # erroneous same-factor term


if __name__ == "__main__":
    unittest.main()
