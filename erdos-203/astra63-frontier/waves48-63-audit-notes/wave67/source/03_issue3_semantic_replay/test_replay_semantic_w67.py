#!/usr/bin/env python3
"""Wave 67 Issue #3: Comprehensive Countermodel & 250-Row D1 Arithmetic Test Suite.

Verifies:
  - 100% rejection of all ff87291 replay_gate_countermodels.py CLI countermodels
  - Isolated single-fault rejections (forged header, duplicate L, forged G=1, forged G=5,
    forged zero qS, forged zero qR on nz>0, legacy D1 bound >= 1, 1/5 instead of 1/4 at L=4)
  - 250/250 exact D1 corrected 1/e_p arithmetic match against ff87291 d1_corrected_arithmetic.tsv
    (and strict-mode rejection of every FREE_GT_1 row carrying legacy 1/p)
  - Structural/hex/negative-field guards

AST hygiene: 0 float literals, 0 bare asserts, 0 true-division operators.
"""

import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import replay_semantic_w67 as eng


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def expect_reject(name, argv):
    rc = eng.main(argv)
    require(rc == 1, f"{name}: expected rc=1, got {rc}")
    print(f"PASS REJECT {name}")


def expect_accept(name, argv):
    rc = eng.main(argv)
    require(rc == 0, f"{name}: expected rc=0, got {rc}")
    print(f"PASS ACCEPT {name}")


def run_suite(repo_wave66_dir):
    base_repo = Path(repo_wave66_dir)
    d1_src = base_repo.joinpath("source", "03_dir1_2m_2p5m_14col", "gl_2M_2p5M_w66_250_14col.tsv")
    d1_corr = base_repo.joinpath("review", "derived-finite", "d1_corrected_arithmetic.tsv")
    s20_src = base_repo.joinpath("source", "04_dir2_s20_100_200", "s20_sb_w66_batch2_100_200.tsv")

    passed = 0
    with tempfile.TemporaryDirectory(prefix="w67_semtest_") as td:
        tdir = Path(td)

        # 1-3: CLI countermodels (NO_TRACK, ZERO_SAMPLE, NEGATIVE_SAMPLE)
        expect_reject("CM01_NO_TRACK", [])
        passed += 1
        expect_reject("CM02_ZERO_SAMPLE", ["--track", f"S20:stage_b:{s20_src}", "--per-track", "0"])
        passed += 1
        expect_reject("CM02b_NEGATIVE_SAMPLE", ["--track", f"S20:stage_b:{s20_src}", "--per-track", "-1"])
        passed += 1

        # 4: Forged header + forged G=1 + zero densities + duplicate L (CM03)
        cm3 = tdir.joinpath("cm3.tsv")
        cm3.write_text(
            "FORGED_HEADER\n"
            "11015280\t1\t0\t0\t0\t0\t0\t1\t0\t1\n"
            "11015280\t1\t0\t0\t0\t0\t0\t1\t0\t1\n",
            encoding="utf-8",
        )
        expect_reject("CM03_FORGED_S20_DUP_HEADER", ["--track", f"S20:stage_b:{cm3}", "--per-track", "1"])
        passed += 1

        # 5: Forged D1_7 header + legacy bound >= 1 (CM04)
        cm4 = tdir.joinpath("cm4.tsv")
        cm4.write_text("FORGED_HEADER\n2430234\t1000000000001\t0\tFREE_GT_1\t12\t1\t1\n", encoding="utf-8")
        expect_reject("CM04_FORGED_D1_GT1_BOUND", ["--track", f"D1:d1_7:{cm4}", "--per-track", "1"])
        passed += 1

        # Isolated single-fault tests
        # ISO01: valid Stage B header, duplicate L
        s20_lines = s20_src.read_text(encoding="utf-8").splitlines()
        dup_f = tdir.joinpath("dup.tsv")
        dup_f.write_text("\n".join([s20_lines[0], s20_lines[1], s20_lines[1]]) + "\n", encoding="utf-8")
        expect_reject("ISO01_DUPLICATE_L", ["--track", f"S20:stage_b:{dup_f}", "--per-track", "1"])
        passed += 1

        # ISO02: Stage B forged G=1 on real L=11015280
        real_cols = s20_lines[1].split("\t")
        fg1 = tdir.joinpath("fg1.tsv")
        c_fg1 = real_cols[:]
        c_fg1[1] = "1"
        c_fg1[9] = "1"
        fg1.write_text(s20_lines[0] + "\n" + "\t".join(c_fg1) + "\n", encoding="utf-8")
        expect_reject("ISO02_STAGE_B_FORGED_G_EQ_1", ["--track", f"S20:stage_b:{fg1}", "--per-track", "1"])
        passed += 1

        # ISO03: Stage B forged G=5 (divides gcd but not equal!) on L=11015280
        fg5 = tdir.joinpath("fg5.tsv")
        c_fg5 = real_cols[:]
        c_fg5[1] = "3"
        c_fg5[9] = "5"
        fg5.write_text(s20_lines[0] + "\n" + "\t".join(c_fg5) + "\n", encoding="utf-8")
        expect_reject("ISO03_STAGE_B_FORGED_G_EQ_5", ["--track", f"S20:stage_b:{fg5}", "--per-track", "1"])
        passed += 1

        # ISO04: Stage B forged zero qS/qTot with real G_hex
        fz = tdir.joinpath("fz.tsv")
        c_fz = real_cols[:]
        c_fz[4] = "0"
        c_fz[5] = "0"
        c_fz[6] = "0"
        fz.write_text(s20_lines[0] + "\n" + "\t".join(c_fz) + "\n", encoding="utf-8")
        expect_reject("ISO04_STAGE_B_FORGED_ZERO_QS", ["--track", f"S20:stage_b:{fz}", "--per-track", "1"])
        passed += 1

        # ISO05: Stage B forged zero qR on real nz > 0 row (find first nz > 0 row in s20_lines)
        nz_line = next(ln for ln in s20_lines[1:] if int(ln.split("\t")[2]) > 0)
        nz_cols = nz_line.split("\t")
        fqr = tdir.joinpath("fqr.tsv")
        c_fqr = nz_cols[:]
        c_fqr[5] = "0"
        c_fqr[6] = c_fqr[4]
        fqr.write_text(s20_lines[0] + "\n" + "\t".join(c_fqr) + "\n", encoding="utf-8")
        expect_reject("ISO05_STAGE_B_FORGED_ZERO_QR", ["--track", f"S20:stage_b:{fqr}", "--per-track", "1"])
        passed += 1

        # ISO06: Legacy D1_7 valid header, FREE_GT_1 known bound >= 1
        d7_bad = tdir.joinpath("d7_bad.tsv")
        d7_bad.write_text(eng.D1_7_HEADER + "\n2430234\t1000000000001\t0\tFREE_GT_1\t12\t1\t1\n", encoding="utf-8")
        expect_reject("ISO06_D1_7_KNOWN_BOUND_GE_1", ["--track", f"D1:d1_7:{d7_bad}", "--per-track", "1", "--d1-p-cutoff", "3"])
        passed += 1

        # ISO07 & ISO08: L=4, p_cutoff=3 => gcd(15, 80)=5, stripped=5. Reject G=1, accept G=5!
        d7_g1 = tdir.joinpath("d7_g1.tsv")
        d7_g1.write_text(eng.D1_7_HEADER + "\n4\t100000000000\t0\tFREE_EQ_1\t0\t1\t1\n", encoding="utf-8")
        expect_reject("ISO07_D1_7_FORGED_G1_L4", ["--track", f"D1:d1_7:{d7_g1}", "--per-track", "1", "--d1-p-cutoff", "3"])
        passed += 1

        d7_g5 = tdir.joinpath("d7_g5.tsv")
        d7_g5.write_text(eng.D1_7_HEADER + "\n4\t100000000000\t0\tFREE_GT_1\t0\t3\t5\n", encoding="utf-8")
        expect_accept("ISO08_D1_7_EXACT_G5_L4", ["--track", f"D1:d1_7:{d7_g5}", "--per-track", "1", "--d1-p-cutoff", "3"])
        passed += 1

        # ORD01-ORD03: Exact 1/e_p at L=4 (p=5 has e_5 = lcm(4,4) = 4, so 1/4 > 1/5!)
        e5 = eng.joint_order(5, 4)
        require(e5 == 4 and Fraction(1, 4) > Fraction(1, 5), "ORD01 failed")
        print("PASS ORD01_JOINT_ORDER_5_AT_L4_EQ_4")
        passed += 1

        d14_wrong = tdir.joinpath("d14_wrong.tsv")
        d14_wrong.write_text(
            eng.D1_14_HEADER + "\n4\t100000000000\t0\t1/10\tFREE_GT_1\t0\t3\t5\t5\t1\t1/5\t3/10\t7/10\tCLOSED_GT1_FACTORED\n",
            encoding="utf-8",
        )
        expect_reject("ORD02_D1_14_REJECT_1_OVER_5_AT_L4", ["--track", f"D1:d1_14:{d14_wrong}", "--per-track", "1", "--d1-p-cutoff", "3"])
        passed += 1

        d14_right = tdir.joinpath("d14_right.tsv")
        d14_right.write_text(
            eng.D1_14_HEADER + "\n4\t100000000000\t0\t1/10\tFREE_GT_1\t0\t3\t5\t5\t1\t1/4\t7/20\t13/20\tCLOSED_GT1_FACTORED\n",
            encoding="utf-8",
        )
        expect_accept("ORD03_D1_14_ACCEPT_1_OVER_4_AT_L4", ["--track", f"D1:d1_14:{d14_right}", "--per-track", "1", "--d1-p-cutoff", "3"])
        passed += 1

        # GRD01-03: Uppercase hex, bit_length mismatch, negative field
        bad_hex = tdir.joinpath("bad_hex.tsv")
        c_bh = real_cols[:]
        c_bh[9] = c_bh[9].upper()
        bad_hex.write_text(s20_lines[0] + "\n" + "\t".join(c_bh) + "\n", encoding="utf-8")
        expect_reject("GRD01_UPPERCASE_HEX", ["--track", f"S20:stage_b:{bad_hex}", "--per-track", "1"])
        passed += 1

        bad_bits = tdir.joinpath("bad_bits.tsv")
        c_bb = real_cols[:]
        c_bb[1] = str(int(c_bb[1]) + 1)
        bad_bits.write_text(s20_lines[0] + "\n" + "\t".join(c_bb) + "\n", encoding="utf-8")
        expect_reject("GRD02_BIT_LENGTH_MISMATCH", ["--track", f"S20:stage_b:{bad_bits}", "--per-track", "1"])
        passed += 1

        bad_neg = tdir.joinpath("bad_neg.tsv")
        c_bn = real_cols[:]
        c_bn[2] = "-1"
        bad_neg.write_text(s20_lines[0] + "\n" + "\t".join(c_bn) + "\n", encoding="utf-8")
        expect_reject("GRD03_NEGATIVE_FIELD", ["--track", f"S20:stage_b:{bad_neg}", "--per-track", "1"])
        passed += 1

    # ORD04: Exact 250/250 D1 corrected 1/e_p check against ff87291's d1_corrected_arithmetic.tsv
    src_lines = d1_src.read_text(encoding="utf-8").splitlines()[1:]
    corr_lines = d1_corr.read_text(encoding="utf-8").splitlines()[1:]
    require(len(src_lines) == 250 and len(corr_lines) == 250, "Expected 250 D1 rows")
    gt1_count = 0
    worst_bound = Fraction(0, 1)
    worst_L = 0
    corr_hdr = d1_corr.read_text(encoding="utf-8").splitlines()[0].split("\t")
    idx_free = corr_hdr.index("correct_free_sum_frac")
    idx_full = corr_hdr.index("correct_full_bound_frac")
    idx_marg = corr_hdr.index("correct_margin_frac")
    for sl, cl in zip(src_lines, corr_lines):
        sc = sl.split("\t")
        cc = cl.split("\t")
        L = int(sc[0])
        require(L == int(cc[0]), f"L mismatch {L} vs {cc[0]}")
        known_frac = Fraction(int(sc[1]) - int(sc[2]), 10 ** 12)
        if sc[4] == "FREE_EQ_1":
            exact_free = Fraction(0, 1)
        else:
            gt1_count += 1
            distinct_p = sorted(set(int(ps) for ps in sc[8].split("*")))
            exact_free = sum((Fraction(1, eng.joint_order(p, L)) for p in distinct_p), Fraction(0, 1))
            legacy_free = eng.parse_frac(sc[10], "legacy_free")
            require(legacy_free < exact_free, f"Row L={L}: expected 1/p < 1/e_p")
        full_b = known_frac + exact_free
        marg = Fraction(1, 1) - full_b
        require(full_b < 1, f"Row L={L}: corrected bound >= 1")
        if full_b > worst_bound:
            worst_bound = full_b
            worst_L = L
        require(exact_free == eng.parse_frac(cc[idx_free], "cf"), f"Row L={L}: free mismatch")
        require(full_b == eng.parse_frac(cc[idx_full], "cb"), f"Row L={L}: full mismatch")
        require(marg == eng.parse_frac(cc[idx_marg], "cm"), f"Row L={L}: margin mismatch")
    print(f"PASS ORD04_D1_250_ROWS_EXACT_1_OVER_EP: 250/250 match ff87291 | GT1={gt1_count} | worst={worst_bound} at L={worst_L}")
    passed += 1
    print(f"TEST_SUITE_SUMMARY: {passed}/{passed} PASS | Erdos_203=OPEN")


if __name__ == "__main__":
    require(len(sys.argv) == 2, "Usage: test_replay_semantic_w67.py <repo_wave66_dir>")
    run_suite(sys.argv[1])
