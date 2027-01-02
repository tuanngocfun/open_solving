#!/usr/bin/env python3
"""Negative checks on deterministic certificate validation."""
import copy
import json
from pathlib import Path
import unittest
from verify_max_primes import check_certificate, deterministic_mr64
Q=1760852006599762566813775639147537
BASE=Path(__file__).with_name("max_primes.json")
class PrimeProofTests(unittest.TestCase):
    def setUp(self):
        self.cert=json.loads(BASE.read_text())["certificates"]
    def test_valid(self):
        check_certificate(Q,self.cert,set())
    def test_witness_not_in_range(self):
        self.cert[str(Q)]["factors"][0][2]=1
        with self.assertRaises(ValueError):
            check_certificate(Q,self.cert,set())
    def test_missing_recursive_node(self):
        del self.cert["44407651517"]
        with self.assertRaises(ValueError):
            check_certificate(Q,self.cert,set())
    def test_duplicate(self):
        self.cert[str(Q)]["factors"].append(copy.deepcopy(self.cert[str(Q)]["factors"][0]))
        with self.assertRaises(ValueError):
            check_certificate(Q,self.cert,set())
    def test_threshold(self):
        self.cert[str(Q)]["factors"]=self.cert[str(Q)]["factors"][:1]
        with self.assertRaises(ValueError):
            check_certificate(Q,self.cert,set())
    def test_outside64_range(self):
        self.cert[str(Q)]={"kind":"mr64"}
        with self.assertRaises(ValueError):
            check_certificate(Q,self.cert,set())
    def test_small_composite(self):
        self.assertFalse(deterministic_mr64(3215031751))
        self.assertFalse(deterministic_mr64(341550071728321))
        self.assertTrue(deterministic_mr64(179675444598409))
if __name__=="__main__":
    unittest.main()
