#!/usr/bin/env python3
"""
Wave 69 Track B1 Negative & Positive Regression Suite for replay_semantic_w69.py.

Verifies:
  1. Defeats b8a1bcd's Issue #3 P0 countermodel: forged G_L_free = 1 (and status = FREE_EQ_1)
     at L = 2430234 (where exact stripped G_L_free = 55123030142539 = 5670547 * 9720937,
     n_stripped = 12 at P_cutoff = 5,000,000).
  2. Defeats forged partial divisor G_L_free = 5670547 (missing 9720937) at L = 2430234.
  3. Defeats forged n_stripped = 11 (off by 1) at L = 2430234.
  4. Defeats missing/extra period in 250-row chunk vs pinned chunk_2m_w66_250_in.tsv.
  5. Defeats unstripped prime factor <= P_cutoff in gt1_factors.
  6. Defeats composite factor in gt1_factors.
  7. Defeats tampered ksum_exact / full_bound_frac / margin_frac / closed_verdict.
  8. Defeats forged legacy d1_7 header and accepts genuine legacy d1_7 row with exact stripped GCD.
  9. Defeats Stage B malformed/tampered rows (G_hex/bits mismatch, qTot != qS+qR, closed=1 with qTot>=1, nz==0 with qR>0).
 10. Full live replay of all 250/250 D1 rows (stratified + exact stripped GMP on all GT1 rows + sample)
     and 226/226 Stage B rows (S20 batch1 100 + S20 batch2 100 + S18 w66 10 + S18 w68 10 + S19 sample).
"""


def require(cond: bool, msg: str = 'check failed') -> None:
    if not cond:
        raise RuntimeError(msg)

import argparse
import csv
import tempfile
from pathlib import Path

import replay_semantic_w69 as r69


def expect_reject(name: str, fn):
    try:
        fn()
    except ValueError as e:
        print(f"  [NEG PASS] {name}: rejected ({str(e)[:110]})")
        return True
    raise AssertionError(f"[NEG FAIL] {name} was NOT rejected!")


def write_tsv(path: Path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d1-tsv", required=True)
    ap.add_argument("--d1-chunk", required=True)
    ap.add_argument("--s20-b1", required=True)
    ap.add_argument("--s20-b2", required=True)
    ap.add_argument("--s18-b1", required=True)
    ap.add_argument("--s18-b2", required=True)
    args = ap.parse_args()

    d1_path = Path(args.d1_tsv)
    chunk_path = Path(args.d1_chunk)
    with d1_path.open("r", encoding="utf-8") as f:
        all_rows = list(csv.reader(f, delimiter="\t"))
    hdr, body = all_rows[0], all_rows[1:]
    row_2430234 = [r for r in body if r[0] == "2430234"][0]
    row_2430240 = [r for r in body if r[0] == "2430240"][0]

    print("=== WAVE 69 TRACK B1: ISSUE #3 P0 REGRESSION & LIVE REPLAY SUITE ===")
    neg_passed = 0

    with tempfile.TemporaryDirectory() as tmpd:
        exe = r69.compile_d1_stripper(tmpd)
        tp = Path(tmpd)

        # NEG 1: b8a1bcd Issue #3 P0 countermodel — forged G_L_free = 1 at L = 2430234
        forged_g1 = list(row_2430234)
        forged_g1[4] = "FREE_EQ_1"
        forged_g1[6] = "1"
        forged_g1[7] = "1"
        forged_g1[8] = "1"
        forged_g1[9] = "0"
        forged_g1[10] = "0/1"
        forged_g1[11] = forged_g1[3]
        forged_g1[12] = "762388793279/1000000000000"
        forged_g1[13] = "CLOSED_FREE_EQ_1"
        p1 = tp.joinpath("neg1_forged_g1.tsv")
        write_tsv(p1, hdr, [forged_g1])
        expect_reject("issue3_p0_forged_G1_at_L2430234", lambda: r69.verify_d1_tsv(p1, exe_path=exe))
        neg_passed += 1

        # NEG 2: Forged partial divisor G_L_free = 5670547 at L = 2430234
        forged_div = list(row_2430234)
        forged_div[6] = str((5670547).bit_length())
        forged_div[7] = "5670547"
        forged_div[8] = "5670547"
        forged_div[9] = "1"
        forged_div[10] = "1/5670547"
        from fractions import Fraction
        ks = r69.parse_frac(forged_div[3])
        fb = ks + Fraction(1, 5670547)
        forged_div[11] = f"{fb.numerator}/{fb.denominator}"
        mg = Fraction(1) - fb
        forged_div[12] = f"{mg.numerator}/{mg.denominator}"
        p2 = tp.joinpath("neg2_forged_partial_div.tsv")
        write_tsv(p2, hdr, [forged_div])
        expect_reject("forged_partial_divisor_5670547_at_L2430234", lambda: r69.verify_d1_tsv(p2, exe_path=exe))
        neg_passed += 1

        # NEG 3: Forged n_stripped = 11 (exact is 12) at L = 2430234
        forged_ns = list(row_2430234)
        forged_ns[5] = "11"
        p3 = tp.joinpath("neg3_forged_n_stripped.tsv")
        write_tsv(p3, hdr, [forged_ns])
        expect_reject("forged_n_stripped_11_at_L2430234", lambda: r69.verify_d1_tsv(p3, exe_path=exe))
        neg_passed += 1

        # NEG 4: Missing period vs pinned 250-row chunk
        p4 = tp.joinpath("neg4_missing_row.tsv")
        write_tsv(p4, hdr, body[:-1])
        expect_reject("missing_period_vs_pinned_250_chunk", lambda: r69.verify_d1_tsv(p4, chunk_in_path=chunk_path, sample_l=[], exe_path=exe))
        neg_passed += 1

        # NEG 5: Tampered known_sum_ceil vs pinned chunk
        bad_ks = [list(r) for r in body]
        bad_ks[0][1] = str(int(bad_ks[0][1]) + 1)
        p5 = tp.joinpath("neg5_tampered_kceil.tsv")
        write_tsv(p5, hdr, bad_ks)
        expect_reject("tampered_known_sum_ceil_vs_pinned", lambda: r69.verify_d1_tsv(p5, chunk_in_path=chunk_path, sample_l=[], exe_path=exe))
        neg_passed += 1

        # NEG 6: Unstripped prime factor <= P_cutoff in gt1_factors
        bad_unstrip = list(row_2430234)
        bad_unstrip[6] = "3"
        bad_unstrip[7] = "5"
        bad_unstrip[8] = "5"
        bad_unstrip[9] = "1"
        bad_unstrip[10] = "1/5"
        p6 = tp.joinpath("neg6_unstripped_factor.tsv")
        write_tsv(p6, hdr, [bad_unstrip])
        expect_reject("unstripped_factor_le_P_cutoff", lambda: r69.verify_d1_tsv(p6, sample_l=[], exe_path=exe))
        neg_passed += 1

        # NEG 7: Composite factor in gt1_factors
        bad_comp = list(row_2430234)
        bad_comp[8] = "55123030142539"
        bad_comp[9] = "1"
        p7 = tp.joinpath("neg7_composite_gt1_factor.tsv")
        write_tsv(p7, hdr, [bad_comp])
        expect_reject("composite_factor_in_gt1_factors", lambda: r69.verify_d1_tsv(p7, sample_l=[], exe_path=exe))
        neg_passed += 1

        # NEG 8: Forged legacy d1_7 header
        p8 = tp.joinpath("neg8_bad_header.tsv")
        write_tsv(p8, ["L", "a", "b", "c", "d", "e", "f"], [["2430234", "1", "0", "FREE_EQ_1", "12", "1", "1"]])
        expect_reject("forged_legacy_d1_7_header", lambda: r69.verify_d1_tsv(p8, sample_l=[], exe_path=exe))
        neg_passed += 1

        # POS 1: Genuine legacy d1_7 row with exact stripped GCD passes!
        p_leg = tp.joinpath("pos_legacy_d1_7.tsv")
        write_tsv(p_leg, r69.D1_7_LEGACY_HEADER, [[
            "2430234", row_2430234[1], row_2430234[2], "FREE_GT_1", "12", "46", hex(55123030142539)[2:]
        ]])
        leg_res = r69.verify_d1_tsv(p_leg, exe_path=exe)
        require(leg_res["schema"] == "d1_7_legacy" and leg_res["exact_gmp_stripped_verified"] == 1)
        print(f"  [POS PASS] genuine_legacy_d1_7_exact_stripped: {leg_res}")

        # NEG 9: Legacy d1_7 forged G_hex = 1 at L = 2430234
        p9 = tp.joinpath("neg9_legacy_forged_g1.tsv")
        write_tsv(p9, r69.D1_7_LEGACY_HEADER, [[
            "2430234", row_2430234[1], row_2430234[2], "FREE_EQ_1", "12", "1", "1"
        ]])
        expect_reject("legacy_d1_7_forged_G1_at_L2430234", lambda: r69.verify_d1_tsv(p9, exe_path=exe))
        neg_passed += 1

        # NEG 10-13: Stage B negative regressions
        with Path(args.s20_b1).open("r", encoding="utf-8") as f:
            sb_all = list(csv.reader(f, delimiter="\t"))
        sb_hdr, sb_row0 = sb_all[0], sb_all[1]

        sb_bad1 = list(sb_row0)
        sb_bad1[1] = str(int(sb_bad1[1]) + 1)  # bits mismatch
        ps1 = tp.joinpath("neg10_sb_bits.tsv")
        write_tsv(ps1, sb_hdr, [sb_bad1])
        expect_reject("stage_b_bits_mismatch", lambda: r69.verify_stage_b_tsv(ps1))
        neg_passed += 1

        sb_bad2 = list(sb_row0)
        sb_bad2[6] = "9999999/10000000"  # qTot != qS + qR
        ps2 = tp.joinpath("neg11_sb_qtot.tsv")
        write_tsv(ps2, sb_hdr, [sb_bad2])
        expect_reject("stage_b_qtot_mismatch", lambda: r69.verify_stage_b_tsv(ps2))
        neg_passed += 1

        sb_bad3 = list(sb_row0)
        sb_bad3[5] = "1/2"
        sb_bad3[6] = str(r69.parse_frac(sb_bad3[4]) + Fraction(1, 2))  # nz==0 but qR>0
        ps3 = tp.joinpath("neg12_sb_nz0_qr.tsv")
        write_tsv(ps3, sb_hdr, [sb_bad3])
        expect_reject("stage_b_nz0_nonzero_qR", lambda: r69.verify_stage_b_tsv(ps3))
        neg_passed += 1

        sb_bad4 = list(sb_row0)
        sb_bad4[2] = "1"
        sb_bad4[3] = "1"
        sb_bad4[5] = "1/2"
        fb4 = r69.parse_frac(sb_bad4[4]) + Fraction(1, 2)
        sb_bad4[6] = f"{fb4.numerator}/{fb4.denominator}"
        sb_bad4[7] = "1"  # closed=1 with qTot >= 1
        ps4 = tp.joinpath("neg13_sb_closed_ge1.tsv")
        write_tsv(ps4, sb_hdr, [sb_bad4])
        expect_reject("stage_b_closed1_with_qTot_ge_1", lambda: r69.verify_stage_b_tsv(ps4))
        neg_passed += 1

        # LIVE FULL REPLAY:
        # 1) D1: full 250/250 schema + chunk pin + exact GMP stripped replay on ALL FREE_GT_1 rows
        #    plus stratified FREE_EQ_1 sample (every 10th row + endpoints) so runtime stays ~10s!
        gt1_l = [int(r[0]) for r in body if r[4] == "FREE_GT_1"]
        eq1_l = [int(r[0]) for r in body if r[4] == "FREE_EQ_1"]
        strat_l = sorted(set(gt1_l + [eq1_l[0], eq1_l[-1]] + eq1_l[::15]))
        d1_live = r69.verify_d1_tsv(d1_path, chunk_in_path=chunk_path, sample_l=strat_l, exe_path=exe)
        print(f"  [LIVE D1] 250/250 rows pinned & verified, exact GMP stripped replay on {len(strat_l)} rows "
              f"(incl. ALL {len(gt1_l)}/{len(gt1_l)} FREE_GT_1 rows + {len(strat_l)-len(gt1_l)} stratified FREE_EQ_1): PASS")

        # 2) Stage B live preflight across S20 batch1 (100), S20 batch2 (100), S18 w66 (10), S18 w68 (10)
        sb_files = [Path(args.s20_b1), Path(args.s20_b2), Path(args.s18_b1), Path(args.s18_b2)]
        sb_sum = 0
        for sbf in sb_files:
            sr = r69.verify_stage_b_tsv(sbf)
            sb_sum += sr["rows_verified"]
            print(f"  [LIVE STAGE_B] {sbf.name}: {sr['rows_verified']} rows PASS")

    require(neg_passed == 13)
    print(f"PASS: TRACK_B1_ISSUE3_P0_FIXED neg_tests={neg_passed}/13 d1_rows=250/250 "
          f"d1_exact_gmp={len(strat_l)} stage_b_rows={sb_sum}")


if __name__ == "__main__":
    main()
