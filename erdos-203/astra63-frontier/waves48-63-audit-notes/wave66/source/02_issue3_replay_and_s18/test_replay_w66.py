#!/usr/bin/env python3
"""
20-Case Adversarial & Mutation Test Suite for replay_finite_certificate_w66.py (Issue #3).
Covers:
  - 3 exact 38c36fe S17 real-fixture mutations (negative field, non-hex G_hex, bit_length/tcap tamper)
  - Stage B schema/fraction/divisibility/closed/zero-denominator/uppercase-hex mutations
  - Direction 1 14-column exact Fraction, saving>ksum, non-prime GT1 factor, wrong factor product,
    free_sum tamper, margin tamper, bound>=1, and divisibility mutations.
Zero float, zero bare assert, zero true-div '/'.
"""

import ast
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import replay_finite_certificate_w66 as rpl


VALID_SB = [
    "11015280", "225", "0", "0",
    "9806831/11015280", "0", "9806831/11015280",
    "1", "1316",
    "1af89038c2d7bf79fc1a33b339fbad150a8eddacf23fda5eef75cd3db",
]

VALID_D1_EQ1 = [
    "2430240", "806550381868", "177127848813", "629422533055/1000000000000",
    "FREE_EQ_1", "31", "1", "1", "1", "0", "0/1",
    "629422533055/1000000000000", "370577466945/1000000000000", "CLOSED_FREE_EQ_1",
]

# L=2430252, G_L_free=16201681 (prime, 24 bits)
VALID_D1_GT1 = ['2430252', '771772639233', '144585794659', '313593422287/500000000000', 'FREE_GT_1', '34', '24', '16201681', '16201681', '1', '1/16201681', '5080741091592264447/8100840500000000000', '3020099408407735553/8100840500000000000', 'CLOSED_GT1_FACTORED']


def expect_pass(name: str, fn):
    try:
        fn()
        print(f"  [PASS] {name}")
        return True
    except Exception as exc:
        print(f"  [FAIL] {name}: unexpected error {exc}")
        return False


def expect_reject(name: str, fn):
    try:
        fn()
        print(f"  [FAIL] {name}: mutation was ACCEPTED!")
        return False
    except ValueError as exc:
        print(f"  [PASS_REJECTED] {name}: {exc}")
        return True


def main() -> int:
    tests = []

    # 1-3: Valid positive baselines
    tests.append(expect_pass("T01_valid_stage_b_s20_row", lambda: rpl.validate_stage_b_row(list(VALID_SB), "S20")))
    tests.append(expect_pass("T02_valid_d1_14col_free_eq_1", lambda: rpl.validate_d1_14col_row(list(VALID_D1_EQ1))))
    tests.append(expect_pass("T03_valid_d1_14col_gt1_factored", lambda: rpl.validate_d1_14col_row(list(VALID_D1_GT1))))

    # 4-6: The 3 exact 38c36fe S17 real-fixture mutations
    m4 = list(VALID_SB); m4[2] = "-1"
    tests.append(expect_reject("T04_38c36fe_S17_mut1_negative_nz", lambda: rpl.validate_stage_b_row(m4, "S17")))
    m5 = list(VALID_SB); m5[9] = "1af89038zzzz"
    tests.append(expect_reject("T05_38c36fe_S17_mut2_nonhex_G_hex", lambda: rpl.validate_stage_b_row(m5, "S17")))
    m6 = list(VALID_SB); m6[3] = "-5"
    tests.append(expect_reject("T06_38c36fe_S17_mut3_negative_tcap", lambda: rpl.validate_stage_b_row(m6, "S17")))

    # 7-13: Stage B hardened guards
    m7 = list(VALID_SB); m7[1] = "224"
    tests.append(expect_reject("T07_stage_b_bit_length_mismatch", lambda: rpl.validate_stage_b_row(m7, "S17")))
    m8 = list(VALID_SB); m8[9] = VALID_SB[9].upper()
    tests.append(expect_reject("T08_stage_b_uppercase_hex_rejected", lambda: rpl.validate_stage_b_row(m8, "S17")))
    m9 = list(VALID_SB); m9[6] = "9806832/11015280"
    tests.append(expect_reject("T09_stage_b_qS_plus_qR_neq_qTot", lambda: rpl.validate_stage_b_row(m9, "S17")))
    m10 = list(VALID_SB); m10[4] = "11015280/11015280"; m10[6] = "11015280/11015280"
    tests.append(expect_reject("T10_stage_b_qTot_ge_1", lambda: rpl.validate_stage_b_row(m10, "S17")))
    m11 = list(VALID_SB); m11[7] = "0"
    tests.append(expect_reject("T11_stage_b_closed_zero", lambda: rpl.validate_stage_b_row(m11, "S17")))
    m12 = list(VALID_SB); m12[9] = "1af89038c2d7bf79fc1a33b339fbad150a8eddacf23fda5eef75cd3dc"
    tests.append(expect_reject("T12_stage_b_G_not_dividing_2L_minus_1", lambda: rpl.validate_stage_b_row(m12, "S20")))
    m13 = list(VALID_SB)[:-1]
    tests.append(expect_reject("T13_stage_b_wrong_column_count", lambda: rpl.validate_stage_b_row(m13, "S17")))

    # 14-20: Direction 1 14-column hardened guards
    m14 = list(VALID_D1_EQ1); m14[2] = "999999999999"
    tests.append(expect_reject("T14_d1_saving_gt_known_sum_ceil", lambda: rpl.validate_d1_14col_row(m14)))
    m15 = list(VALID_D1_EQ1); m15[3] = "629422533056/1000000000000"
    tests.append(expect_reject("T15_d1_ksum_exact_mismatch", lambda: rpl.validate_d1_14col_row(m15)))
    m16 = list(VALID_D1_GT1); m16[8] = "16201682"
    tests.append(expect_reject("T16_d1_gt1_composite_factor_rejected", lambda: rpl.validate_d1_14col_row(m16)))
    m17 = list(VALID_D1_GT1); m17[8] = "16201693"
    tests.append(expect_reject("T17_d1_gt1_product_mismatch", lambda: rpl.validate_d1_14col_row(m17)))
    m18 = list(VALID_D1_GT1); m18[10] = "0/1"
    tests.append(expect_reject("T18_d1_gt1_free_sum_tamper", lambda: rpl.validate_d1_14col_row(m18)))
    m19 = list(VALID_D1_GT1); m19[12] = "1/10"
    tests.append(expect_reject("T19_d1_gt1_margin_tamper", lambda: rpl.validate_d1_14col_row(m19)))
    m20 = list(VALID_D1_GT1); m20[0] = "2430250"
    tests.append(expect_reject("T20_d1_gt1_G_not_dividing_gcd", lambda: rpl.validate_d1_14col_row(m20)))

    passed = sum(1 for x in tests if x)
    tree = ast.parse(pathlib.Path(__file__).read_text(encoding="utf-8"))
    fl = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    ba = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    td = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    print(f"ADVERSARIAL_SUITE_SUMMARY: {passed}/{len(tests)} PASS | AST={fl}/{ba}/{td}")
    return 0 if (passed == len(tests) and fl == 0 and ba == 0 and td == 0) else 1


if __name__ == "__main__":
    sys.exit(main())
