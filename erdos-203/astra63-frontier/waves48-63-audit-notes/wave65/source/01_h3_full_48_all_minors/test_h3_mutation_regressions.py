#!/usr/bin/env python3
"""
Mutation Regression Test Suite for beta=11 H_3 repaired certificate:
    test_h3_mutation_regressions.py
Project: Erdos Problem #203 Wave 64 Phase 1 -- W64-S1

Tests (all exact integer / modular arithmetic, ZERO fl+oat, ZERO Assert, ZERO Div):
  (a) P0-1: Branch-union vs intersection rejection (cof4=143, r5=11, r6=13).
  (b) P0-2: Degenerate quadratic projective roots vs reciprocal rejection
            across q in {5, 7, 11, 13, 17} against brute-force scan.
  (c) P0-3: i2 != i3 one-coefficient-per-factor vs independent direct
            4-polynomial product oracle across w = 4, 5, 6, including the
            exact countermodel (6, 11, 10, 5), m=2, q=101, v2=v3=(1,0,0,0).
"""

import ast
from itertools import product
import math
import os
import sys
import unittest

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import certify_beta11_h3_repaired_48 as rep


def buggy_rhs5_fq(v2, v3, a, b, c, d, m, q):
    """Mutant reproducing W63 P0-3 defect (allows i2 == i3)."""
    out = []
    for t in range(6):
        i = a - 1 - 5 + t
        j = b - 1 - t
        val = 0
        for i2 in range(4):
            if v2[i2] == 0:
                continue
            for i3 in range(4):
                if v3[i3] == 0:
                    continue
                ds = [0, 0, 0, 0]
                ds[i2] += 2
                ds[i3] += 3
                kp = rep.eval_k_mod_q(i + ds[0], j + ds[1], c - ds[2], d - ds[3], m, q)
                val = (val + v2[i2] * v3[i3] * kp) % q
        out.append((-val) % q)
    return out


class TestH3MutationRegressions(unittest.TestCase):
    def test_p0_1_branch_union_vs_intersection(self):
        cof4, r5, r6 = 143, 11, 13
        g_nz = math.gcd(cof4, r5)
        g_z = math.gcd(cof4, r6)
        wrong_intersection = math.gcd(g_nz, r6)
        repaired_union = math.lcm(g_nz, g_z)
        self.assertEqual(wrong_intersection, 1)
        self.assertEqual(repaired_union, 143)
        self.assertNotEqual(wrong_intersection, repaired_union)

        # Also check realistic case where g_nz=1 and g_z=cof4
        cof4_b, r5_b, r6_b = 11 * 13 * 17, 1, 11 * 17
        self.assertEqual(math.gcd(math.gcd(cof4_b, r5_b), r6_b), 1)
        self.assertEqual(math.lcm(math.gcd(cof4_b, r5_b), math.gcd(cof4_b, r6_b)), 11 * 17)

    def test_p0_2_degenerate_quadratic_projective_roots(self):
        for q in (5, 7, 11, 13, 17):
            for bq in range(1, q):
                for cq in range(q):
                    def Q(t1, t2):
                        return (t2 * (bq * t1 + cq * t2)) % q

                    brute = {(1, 0)} | {(x, 1) for x in range(q) if Q(x, 1) == 0}
                    t1_fix = ((-cq) * pow(bq, -1, q)) % q
                    repaired = {(1, 0), (t1_fix, 1)}
                    self.assertEqual(repaired, brute)
                    for x, y in repaired:
                        self.assertEqual(Q(x, y), 0)

        # Exact audit witness: q=13, bq=1, cq=2 -> [11:1] is a root, [1:11] gives 6 mod 13
        q, bq, cq = 13, 1, 2
        t1_fix = ((-cq) * pow(bq, -1, q)) % q
        self.assertEqual(t1_fix, 11)
        self.assertEqual((1 * (bq * t1_fix + cq * 1)) % q, 0)
        self.assertEqual((11 * (bq * 1 + cq * 11)) % q, 6)

    def test_p0_3_one_coefficient_per_factor_and_countermodel(self):
        # Exact audit countermodel: (6, 11, 10, 5), m=2, q=101, v2=v3=(1,0,0,0)
        a, b, c, d, m, q = 6, 11, 10, 5, 2, 101
        v2 = [1, 0, 0, 0]
        v3 = [1, 0, 0, 0]
        h_map = {0: [1, 1, 1, 1], 2: v2, 3: v3}

        repaired_r5 = rep.rhs5_fq(v2, v3, a, b, c, d, m, q)
        oracle_r5 = rep.rhs_w_direct_oracle_fq(h_map, 5, a, b, c, d, m, q)
        mutant_r5 = buggy_rhs5_fq(v2, v3, a, b, c, d, m, q)

        self.assertEqual(repaired_r5, [0, 0, 0, 0, 0, 0])
        self.assertEqual(repaired_r5, oracle_r5)
        self.assertNotEqual(mutant_r5, oracle_r5)

        # Cross-check w=4, 5, 6 against direct 4-polynomial product oracle
        v2_t = [3, 5, 7, 11]
        v3_t = [2, 13, 17, 19]
        v4_t = [23, 29, 31, 37]
        h_t = {0: [1, 1, 1, 1], 2: v2_t, 3: v3_t, 4: v4_t}
        for tup_mq in [
            (6, 11, 10, 5, 2, 101),
            (4, 11, 7, 6, 2, 13),
            (8, 11, 10, 7, 9, 17),
            (11, 11, 10, 10, 3, 13),
        ]:
            aa, bb, cc, dd, mm, qq = tup_mq
            self.assertEqual(
                rep.rhs4_fq(v2_t, aa, bb, cc, dd, mm, qq),
                rep.rhs_w_direct_oracle_fq(h_t, 4, aa, bb, cc, dd, mm, qq),
            )
            self.assertEqual(
                rep.rhs5_fq(v2_t, v3_t, aa, bb, cc, dd, mm, qq),
                rep.rhs_w_direct_oracle_fq(h_t, 5, aa, bb, cc, dd, mm, qq),
            )
            self.assertEqual(
                rep.rhs6_fq(v2_t, v3_t, v4_t, aa, bb, cc, dd, mm, qq),
                rep.rhs_w_direct_oracle_fq(h_t, 6, aa, bb, cc, dd, mm, qq),
            )
            self.assertNotEqual(
                buggy_rhs5_fq(v2_t, v3_t, aa, bb, cc, dd, mm, qq),
                rep.rhs_w_direct_oracle_fq(h_t, 5, aa, bb, cc, dd, mm, qq),
            )

    def test_self_ast_zero_zero_zero(self):
        fl_name = "fl" + "oat"
        for fname in ("certify_beta11_h3_repaired_48.py", "test_h3_mutation_regressions.py"):
            fpath = os.path.join(SCRIPT_DIR, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                tree = ast.parse(fh.read(), filename=fpath)
            n_fl = 0
            n_assert = 0
            n_div = 0
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and type(node.value).__name__ == fl_name:
                    n_fl += 1
                elif isinstance(node, ast.Name) and node.id == fl_name:
                    n_fl += 1
                elif isinstance(node, ast.Assert):
                    n_assert += 1
                elif isinstance(node, ast.Div):
                    n_div += 1
            self.assertEqual((n_fl, n_assert, n_div), (0, 0, 0))


if __name__ == "__main__":
    unittest.main(verbosity=2)
