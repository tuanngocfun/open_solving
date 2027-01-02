"""Regression tests for ledger shape only; not arithmetic/GCD proof."""
import tempfile
import unittest
from fractions import Fraction as F
from pathlib import Path
from verify_s17_in95_w65_shape_checked import (
    checked_ids, load_tsv_L_set, parse_row,
)


class ShapeRegression(unittest.TestCase):
    def setUp(self):
        self.row = "10000080\t4\t1\t1\t19/20\t1/100\t24/25\t1\t1\tb".split("\t")

    def test_valid(self):
        row = parse_row(self.row)
        self.assertEqual(row[0], 10000080)

    def test_negative_residual_and_adjusted_total(self):
        self.row[5] = "-1"
        self.row[6] = str(F(self.row[4]) - 1)
        with self.assertRaises(ValueError):
            parse_row(self.row)

    def test_bad_hex(self):
        self.row[9] = "not_hex"
        with self.assertRaises(ValueError):
            parse_row(self.row)

    def test_negative_bitlength_and_caps(self):
        self.row[1:4] = ["-3", "-7", "-8"]
        with self.assertRaises(ValueError):
            parse_row(self.row)

    def test_wrong_gcd_bitlength(self):
        self.row[1] = "5"
        with self.assertRaises(ValueError):
            parse_row(self.row)

    def test_zero_residual_inconsistent_with_positive_cap(self):
        self.row[5] = "0"
        self.row[6] = self.row[4]
        with self.assertRaises(ValueError):
            parse_row(self.row)

    def test_noncanonical_id(self):
        for bad in ["0", "001", "-1", "+1", " 1", "1.0"]:
            self.row[0] = bad
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                parse_row(self.row)

    def test_duplicate_id(self):
        with self.assertRaises(ValueError):
            checked_ids(["123", "123"], "synthetic")

    def test_duplicate_prior_rows(self):
        with tempfile.TemporaryDirectory() as path:
            p = Path(path) / "prior.tsv"
            p.write_text("L\tbits\n123\t4\n123\t4\n", encoding="ascii")
            with self.assertRaises(ValueError):
                load_tsv_L_set(p)

    def test_truncated_prior_row(self):
        with tempfile.TemporaryDirectory() as path:
            p = Path(path) / "prior.tsv"
            p.write_text("L\tbits\n123\n", encoding="ascii")
            with self.assertRaises(ValueError):
                load_tsv_L_set(p)


if __name__ == "__main__":
    unittest.main(verbosity=2)
