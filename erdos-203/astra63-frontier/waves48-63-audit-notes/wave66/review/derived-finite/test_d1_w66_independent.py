#!/usr/bin/env python3
import csv
from fractions import Fraction as F
from pathlib import Path
import unittest
import verify_d1_w66_independent as d1

class GateTests(unittest.TestCase):
    def test_missing_or_wrong_header(self):
        for raw in (b"",b"bad\tknown_sum_ceil\tbest_upper_ceil\tsaving\n1\t1\t1\t1\n"):
            with self.assertRaises(ValueError):
                d1.table(raw,d1.IN_HEADER)

    def test_duplicate_and_noncanonical(self):
        h=b"L\tknown_sum_ceil\tbest_upper_ceil\tsaving\n"
        for rows in (b"1\t2\t3\t1\n1\t2\t3\t1\n",b"01\t2\t3\t1\n",b"1\t2\t3\n"):
            with self.assertRaises(ValueError):
                d1.table(h+rows,d1.IN_HEADER)

    def test_empty_table(self):
        with self.assertRaises(ValueError):
            d1.table(b"L\tknown_sum_ceil\tbest_upper_ceil\tsaving\n",d1.IN_HEADER)

    def test_digest(self):
        with self.assertRaises(ValueError):
            d1.digest(b"anything","0"*64)

    def test_joint_order(self):
        self.assertEqual(d1.joint_order(5,4),4)
        self.assertGreater(F(1,d1.joint_order(5,4)),F(1,5))

    def test_trial_strip(self):
        self.assertEqual(d1.trial_strip(5**3*11**2),{5:3,11:2})
        with self.assertRaises(ValueError):
            d1.trial_strip(5213671)
    
    def test_full_gcd_and_count(self):
        self.assertEqual(d1.full_gcd(4),5)
        self.assertEqual(d1.check_full({"L":"4","G_L_free":"1","n_stripped":"1"})["exact_stripped_gcd"],"PASS")
        with self.assertRaises(ValueError):
            d1.check_full({"L":"4","G_L_free":"1","n_stripped":"0"})
        with self.assertRaises(ValueError):
            d1.check_full({"L":"4","G_L_free":"2","n_stripped":"0"})

    def test_known_bound_and_legacy_understatement(self):
        root=Path(__file__).resolve().parent
        candidates=[root.parent/"unpack/03_dir1_2m_2p5m_14col",root.parent.parent/"source/03_dir1_2m_2p5m_14col"]
        p=next((x for x in candidates if x.is_dir()),None)
        self.assertIsNotNone(p,"Wave66 source fixture directory required")
        with (p/"gl_2M_2p5M_w66_250_14col.tsv").open() as f:
            row=next(csv.DictReader(f,delimiter="\t"))
        with (p/"gl_2M_2p5M_w66_250_raw.tsv").open() as f:
            raw=next(csv.DictReader(f,delimiter="\t"))
        with (p/"chunk_2m_w66_250_in.tsv").open() as f:
            inp=next(csv.DictReader(f,delimiter="\t"))
        fixed=d1.verify_arithmetic(row,inp,raw)
        self.assertGreater(F(fixed["correct_free_sum_frac"]),F(row["free_sum_frac"]))
        tamper=dict(row,known_sum_ceil=str(d1.SCALE+1),saving="0")
        with self.assertRaises(ValueError):
            d1.verify_arithmetic(tamper,inp,raw)
    
if __name__=="__main__":
    unittest.main(verbosity=2)
