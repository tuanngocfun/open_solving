#!/usr/bin/env python3
"""
Wave 70 Track B1 Regression & Live Verification Suite for replay_d1_strict_w70.py.

Verifies:
  1. Pins d1_strict_corrected_w66_250.tsv, chunk_2m_w66_250_in.tsv, and archived
     7-column decimal legacy gl_2M_2p5M_w66_250_raw.tsv by SHA-256.
  2. Full live verification of all 250/250 rows of d1_strict_corrected_w66_250.tsv
     under exact 1/e_p weighting (confirming worst charge 796123552721/1000000000000 < 1
     at L=2433600, and L=2430234 exact sum 5/2430234) + exact GMP stripped-GCD replay
     on 78 rows (ALL 64/64 FREE_GT_1 rows + 14 stratified FREE_EQ_1 rows).
  3. Full live verification of genuine archived 7-column decimal legacy table
     gl_2M_2p5M_w66_250_raw.tsv (250/250 rows pinned + exact GMP stripped on L=2430234).
  4. 12/12 real negative regressions rejected, including:
     - Old W66 1/p misweighted table gl_2M_2p5M_w66_250_14col.tsv (BLOCKING FINDING #1!)
     - Forged G=1 at L=2430234 (Issue #3 P0)
     - Forged partial divisor 5670547 at L=2430234
     - Forged n_stripped=11 at L=2430234
     - Archived legacy decimal d1_7 forged G=1 at L=2430234
     - Fabricated G_hex legacy header rejected
     - Missing period vs 250-row chunk
     - Tampered known_sum_ceil vs chunk
     - Unstripped factor <= 5,000,000
     - Composite factor in gt1_factors
     - Duplicate prime factor in gt1_factors
     - full_bound_frac >= 1 claimed closed
AST 0/0/0 compliant.
"""

import argparse
import csv
import tempfile
from fractions import Fraction
from pathlib import Path

import replay_d1_strict_w70 as r70


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def expect_reject(name: str, fn) -> None:
    try:
        fn()
    except ValueError as err:
        print(f"  [NEG PASS] {name}: rejected ({str(err)[:105]})")
        return
    raise RuntimeError(f"[NEG FAIL] {name} was NOT rejected!")


def write_tsv(path: Path, header, rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--d1-corrected", required=True)
    ap.add_argument("--d1-old-1overp", required=True)
    ap.add_argument("--d1-raw-legacy", required=True)
    ap.add_argument("--d1-chunk", required=True)
    args = ap.parse_args()

    corr_p = Path(args.d1_corrected)
    old_p = Path(args.d1_old_1overp)
    raw_p = Path(args.d1_raw_legacy)
    chunk_p = Path(args.d1_chunk)

    print("=== WAVE 70 TRACK B1: CONSOLIDATED STRICT D1 (1/e_p + EXACT STRIPPED GCD) ===")
    require(r70.sha256_file(corr_p) == r70.PIN_D1_CORRECTED_SHA, "d1_strict_corrected SHA mismatch")
    require(r70.sha256_file(raw_p) == r70.PIN_D1_RAW_LEGACY_SHA, "d1_raw_legacy SHA mismatch")
    require(r70.sha256_file(chunk_p) == r70.PIN_CHUNK_250_SHA, "chunk_250 SHA mismatch")
    print("[1] PINS: 3/3 D1 upstream artifacts SHA-256 VERIFIED (corrected 14-col, archived decimal 7-col, chunk 250)")

    with corr_p.open("r", encoding="utf-8") as f:
        all_rows = list(csv.reader(f, delimiter="\t"))
    hdr, body = all_rows[0], all_rows[1:]
    row_2430234 = [r for r in body if r[0] == "2430234"][0]
    require(row_2430234[10] == "5/2430234", f"Expected 5/2430234 at L=2430234, got {row_2430234[10]}")

    with tempfile.TemporaryDirectory() as tmpd:
        exe = r70.compile_d1_stripper(tmpd)
        tp = Path(tmpd)

        # LIVE 1: Full 250/250 corrected 1/e_p table + exact GMP stripped on all 64 FREE_GT_1 + 14 FREE_EQ_1 = 78 rows
        gt1_l = [int(r[0]) for r in body if r[4] == "FREE_GT_1"]
        eq1_l = [int(r[0]) for r in body if r[4] == "FREE_EQ_1"]
        strat_l = sorted(set(gt1_l + [eq1_l[0], eq1_l[-1]] + eq1_l[::15]))
        live_res = r70.verify_d1_strict(corr_p, chunk_in_path=chunk_p, sample_l=strat_l, exe_path=exe)
        require(live_res["rows_verified"] == 250 and live_res["worst_charge"] == "796123552721/1000000000000"
                and live_res["worst_L"] == 2433600, f"Unexpected live D1 result: {live_res}")
        print(f"[2] LIVE_D1_CORRECTED: 250/250 exact 1/e_p PASS, worst={live_res['worst_charge']} (L={live_res['worst_L']}), "
              f"exact_gmp_stripped={len(strat_l)} (incl. {len(gt1_l)}/64 FREE_GT_1) PASS")

        # LIVE 2: Genuine archived 7-col decimal legacy table
        leg_res = r70.verify_d1_strict(raw_p, chunk_in_path=chunk_p, sample_l=[2430234], exe_path=exe)
        require(leg_res["schema"] == "d1_7_legacy_decimal" and leg_res["rows_verified"] == 250,
                f"Unexpected legacy result: {leg_res}")
        print(f"[3] LIVE_ARCHIVED_LEGACY_7COL: 250/250 decimal G_L_free schema + exact GMP at L=2430234 PASS")

        # 12/12 Real Negative Regressions
        # NEG 1: Reject old W66 misweighted 1/p table
        expect_reject("w66_misweighted_1_over_p_table", lambda: r70.verify_d1_strict(old_p, chunk_in_path=chunk_p, sample_l=[]))

        # NEG 2: Forged G=1 at L=2430234 (Issue #3 P0)
        forged_g1 = list(row_2430234)
        forged_g1[4], forged_g1[6], forged_g1[7], forged_g1[8], forged_g1[9] = "FREE_EQ_1", "1", "1", "1", "0"
        forged_g1[10], forged_g1[11], forged_g1[12], forged_g1[13] = (
            "0/1", forged_g1[3], "762388793279/1000000000000", "CLOSED_FREE_EQ_1"
        )
        p2 = tp.joinpath("neg2.tsv")
        write_tsv(p2, hdr, [forged_g1])
        expect_reject("issue3_p0_forged_G1_at_L2430234", lambda: r70.verify_d1_strict(p2, exe_path=exe))

        # NEG 3: Forged partial divisor 5670547 at L=2430234 (with exact 1/e_p = 1/810078)
        forged_div = list(row_2430234)
        forged_div[6] = str((5670547).bit_length())
        forged_div[7] = "5670547"
        forged_div[8] = "5670547"
        forged_div[9] = "1"
        ks = r70.parse_frac(forged_div[3])
        fs = Fraction(1, 810078)
        fb = ks + fs
        mg = Fraction(1) - fb
        forged_div[10] = f"{fs.numerator}/{fs.denominator}"
        forged_div[11] = f"{fb.numerator}/{fb.denominator}"
        forged_div[12] = f"{mg.numerator}/{mg.denominator}"
        p3 = tp.joinpath("neg3.tsv")
        write_tsv(p3, hdr, [forged_div])
        expect_reject("forged_partial_divisor_5670547", lambda: r70.verify_d1_strict(p3, exe_path=exe))

        # NEG 4: Forged n_stripped = 11 (exact is 12)
        forged_ns = list(row_2430234)
        forged_ns[5] = "11"
        p4 = tp.joinpath("neg4.tsv")
        write_tsv(p4, hdr, [forged_ns])
        expect_reject("forged_n_stripped_11", lambda: r70.verify_d1_strict(p4, exe_path=exe))

        # NEG 5: Archived legacy decimal d1_7 forged G=1 at L=2430234
        p5 = tp.joinpath("neg5.tsv")
        write_tsv(p5, r70.D1_7_LEGACY_HEADER, [["2430234", row_2430234[1], row_2430234[2], "FREE_EQ_1", "12", "1", "1"]])
        expect_reject("legacy_decimal_forged_G1", lambda: r70.verify_d1_strict(p5, exe_path=exe))

        # NEG 6: Fabricated G_hex legacy header rejected
        p6 = tp.joinpath("neg6.tsv")
        write_tsv(p6, r70.D1_7_LEGACY_HEADER[:6] + ["G_hex"],
                  [["2430234", row_2430234[1], row_2430234[2], "FREE_GT_1", "12", "46", "3222b2f582cb"]])
        expect_reject("fabricated_G_hex_legacy_header", lambda: r70.verify_d1_strict(p6, sample_l=[]))

        # NEG 7: Missing row vs pinned 250 chunk
        p7 = tp.joinpath("neg7.tsv")
        write_tsv(p7, hdr, body[:-1])
        expect_reject("missing_row_vs_pinned_250_chunk", lambda: r70.verify_d1_strict(p7, chunk_in_path=chunk_p, sample_l=[]))

        # NEG 8: Tampered known_sum_ceil vs chunk
        bad_ks = [list(r) for r in body]
        bad_ks[0][1] = str(int(bad_ks[0][1]) + 1)
        p8 = tp.joinpath("neg8.tsv")
        write_tsv(p8, hdr, bad_ks)
        expect_reject("tampered_known_sum_ceil_vs_chunk", lambda: r70.verify_d1_strict(p8, chunk_in_path=chunk_p, sample_l=[]))

        # NEG 9: Unstripped factor <= 5,000,000
        bad_u = list(row_2430234)
        bad_u[6], bad_u[7], bad_u[8], bad_u[9] = "3", "5", "5", "1"
        p9 = tp.joinpath("neg9.tsv")
        write_tsv(p9, hdr, [bad_u])
        expect_reject("unstripped_factor_le_5M", lambda: r70.verify_d1_strict(p9, sample_l=[]))

        # NEG 10: Composite factor in gt1_factors
        bad_c = list(row_2430234)
        bad_c[8], bad_c[9] = "55123030142539", "1"
        p10 = tp.joinpath("neg10.tsv")
        write_tsv(p10, hdr, [bad_c])
        expect_reject("composite_factor_in_gt1_factors", lambda: r70.verify_d1_strict(p10, sample_l=[]))

        # NEG 11: Duplicate prime factor in gt1_factors
        bad_d = list(row_2430234)
        bad_d[7] = str(5670547 * 5670547)
        bad_d[6] = str((5670547 * 5670547).bit_length())
        bad_d[8] = "5670547*5670547"
        bad_d[9] = "2"
        p11 = tp.joinpath("neg11.tsv")
        write_tsv(p11, hdr, [bad_d])
        expect_reject("duplicate_prime_factor_in_gt1", lambda: r70.verify_d1_strict(p11, sample_l=[]))

        # NEG 12: full_bound_frac >= 1 claimed closed
        bad_open = list(row_2430234)
        bad_open[1] = "1000000000000"
        bad_open[2] = "0"
        bad_open[3] = "1/1"
        fb_o = Fraction(1) + Fraction(5, 2430234)
        mg_o = Fraction(1) - fb_o
        bad_open[11] = f"{fb_o.numerator}/{fb_o.denominator}"
        bad_open[12] = f"{mg_o.numerator}/{mg_o.denominator}"
        p12 = tp.joinpath("neg12.tsv")
        write_tsv(p12, hdr, [bad_open])
        expect_reject("full_bound_ge_1_claimed_closed", lambda: r70.verify_d1_strict(p12, sample_l=[]))

    print("[4] NEGATIVE_REGRESSIONS: 12/12 REJECTED PASS (incl. W66 1/p table + Issue #3 P0 forged G=1)")
    print("PASS: TRACK_B1_CONSOLIDATED_D1_1_OVER_EP_VERIFIED")


if __name__ == "__main__":
    main()
