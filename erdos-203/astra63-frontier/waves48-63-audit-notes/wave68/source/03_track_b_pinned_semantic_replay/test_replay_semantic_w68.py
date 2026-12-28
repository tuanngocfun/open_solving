#!/usr/bin/env python3
"""Wave 68 Track B1: Comprehensive adversarial & real-shard test suite for replay_semantic_w68.py.
Defeats all ff87291 countermodels + all 5 new d31125f countermodels + replays 5 real tracks
(D1 strict, S19 restored, S18 regen x2, S20 W66) + reproduces the exact +1/1200 qR discrepancy
on restored S17 shard row L=10328400!
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import replay_semantic_w68 as rs


def expect_fail(name, fn):
    try:
        fn()
    except ValueError:
        return
    raise RuntimeError(f"Adversarial test unexpectedly passed: {name}")


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: test_replay_semantic_w68.py <waves48_63_audit_notes_dir>")
    base = Path(sys.argv[1])
    passed = 0

    # 1-2. AST 0/0/0 hygiene on both replay_semantic_w68.py and this test file
    for fp in (Path(rs.__file__), Path(__file__)):
        tree = ast.parse(fp.read_text(encoding="utf-8"))
        nf = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
        na = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        nd = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
        if nf or na or nd:
            raise RuntimeError(f"AST failed on {fp.name}: {nf}/{na}/{nd}")
        passed += 1

    # 3-4. Deterministic primality + above-bound fail-closed + direct composite 1105=5*13*17
    if not rs.is_prime_det(17) or rs.is_prime_det(1105) or rs.is_prime_det(561):
        raise RuntimeError("Primality check defect")
    passed += 1
    expect_fail("above_mr12_bound", lambda: rs.is_prime_det(rs.MR12_BOUND))
    passed += 1
    expect_fail("joint_order_composite_1105", lambda: rs.joint_order(1105, 48))
    passed += 1

    d1_pin = base.joinpath("wave66", "source", "03_dir1_2m_2p5m_14col", "chunk_2m_w66_250_in.tsv")
    d1_strict = base.joinpath("wave67", "review", "derived-finite", "d1_strict_corrected_w66_250.tsv")
    s17_rest = base.joinpath("wave67").joinpath("provenance-w64").joinpath("selected").joinpath("wave_64").joinpath("w64_s4").joinpath("s17_in95_100_sb_w64.tsv")
    s18_rest = base.joinpath("wave67").joinpath("provenance-w64").joinpath("selected").joinpath("wave_63").joinpath("w63_s5_S18").joinpath("s18_in95_100_sb_w63.tsv")
    s19_rest = base.joinpath("wave67").joinpath("provenance-w64").joinpath("selected").joinpath("wave_62").joinpath("w62_s5_dir2_s19").joinpath("s19_in95_100_sb_w62.tsv")
    s18_r1 = base.joinpath("wave66", "source", "02_issue3_replay_and_s18", "s18_regen_in95_10.tsv")
    s18_r2 = base.joinpath("wave66", "source", "02_issue3_replay_and_s18", "s18_regen_w63delta_10.tsv")
    s20_b2 = base.joinpath("wave66", "source", "04_dir2_s20_100_200", "s20_sb_w66_batch2_100_200.tsv")

    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        # W67CM01: Residual composite 1105=5*13*17 in gt1_factors at L=48
        cm1 = t.joinpath("cm_composite_1105.tsv")
        cm1.write_text(
            "L\tknown_sum_ceil\tsaving\tksum_exact\tstatus\tn_stripped\tgfree_bits\tG_L_free\tgt1_factors\t"
            "gt1_prime_count\tfree_sum_frac\tfull_bound_frac\tmargin_frac\tclosed_verdict\n"
            "48\t100000000000\t0\t1/10\tFREE_GT_1\t0\t11\t1105\t1105\t1\t1/48\t29/240\t211/240\tCLOSED_GT1_FACTORED\n",
            encoding="utf-8",
        )
        expect_fail("W67CM01_composite_1105", lambda: rs.run_replay([("CM1", "d1_14", cm1)], allow_unpinned_synthetic=True))
        passed += 1

        # W67CM02: Unpinned D1 track rejected by default
        expect_fail("W67CM02_unpinned_d1", lambda: rs.run_replay([("D1", "d1_14", d1_strict)]))
        passed += 1

        # W67CM03: Bad SHA-256 on D1 pin rejected
        expect_fail("W67CM03_bad_pin_sha", lambda: rs.run_replay([("D1", "d1_14", d1_strict)], d1_known_pin=d1_pin, d1_known_sha256="0" * 64))
        passed += 1

        # W67CM04: Tampered known_sum_ceil / saving zeroed at L=2430234 rejected against real pin
        lines = d1_strict.read_text(encoding="utf-8").splitlines()
        cols = lines[1].split("\t")
        cols[1] = "0"
        cols[2] = "0"
        lines[1] = "\t".join(cols)
        cm4 = t.joinpath("cm_tampered_known.tsv")
        cm4.write_text("\n".join(lines) + "\n", encoding="utf-8")
        expect_fail("W67CM04_tampered_known_saving", lambda: rs.run_replay([("D1", "d1_14", cm4)], d1_known_pin=d1_pin))
        passed += 1

        # W67CM05: Legacy d1_7 status mismatch (FREE_EQ_1 with G_int > 1)
        cm5 = t.joinpath("cm_legacy_d1_7.tsv")
        cm5.write_text("L\tknown_sum_ceil\tsaving\tG_L_free_bits\tstatus\tG_L_free_hex\tdt_s\n48\t0.1\t0.0\t4\tFREE_EQ_1\td\t0.01\n", encoding="utf-8")
        expect_fail("W67CM05_legacy_status_mismatch", lambda: rs.run_replay([("D1L", "d1_7", cm5)], allow_unpinned_synthetic=True))
        passed += 1

        # W67CM06: d1_14 verdict mismatch
        lines = d1_strict.read_text(encoding="utf-8").splitlines()
        cols = lines[1].split("\t")
        cols[13] = "CLOSED_FREE_EQ_1" if cols[13] == "CLOSED_GT1_FACTORED" else "CLOSED_GT1_FACTORED"
        lines[1] = "\t".join(cols)
        cm6 = t.joinpath("cm_verdict_mismatch.tsv")
        cm6.write_text("\n".join(lines) + "\n", encoding="utf-8")
        expect_fail("W67CM06_d1_14_verdict_mismatch", lambda: rs.run_replay([("D1", "d1_14", cm6)], d1_known_pin=d1_pin))
        passed += 1

        # W67CM07: Unsampled middle malformed row in stage_b (nz=0 with qR>0) caught by 100% preflight
        sb_lines = s20_b2.read_text(encoding="utf-8").splitlines()
        mid_cols = sb_lines[50].split("\t")
        mid_cols[2] = "0"
        mid_cols[3] = "0"
        mid_cols[5] = "1/100"
        sb_lines[50] = "\t".join(mid_cols)
        cm7 = t.joinpath("cm_unsampled_mid.tsv")
        cm7.write_text("\n".join(sb_lines) + "\n", encoding="utf-8")
        expect_fail("W67CM07_unsampled_malformed_row", lambda: rs.run_replay([("S20", "stage_b", cm7)], per_track=2))
        passed += 1

        # W67CM08: Duplicated --track name rejected
        expect_fail("W67CM08_dup_track_name", lambda: rs.run_replay([("S18", "stage_b", s18_r1), ("S18", "stage_b", s18_r2)]))
        passed += 1

        # W67CM09: Duplicated --track path rejected
        expect_fail("W67CM09_dup_track_path", lambda: rs.run_replay([("S18A", "stage_b", s18_r1), ("S18B", "stage_b", s18_r1)]))
        passed += 1

        # W67CM10: Unreduced fraction in stage_b rejected
        sb_lines = s18_r1.read_text(encoding="utf-8").splitlines()
        c0 = sb_lines[1].split("\t")
        c0[4] = "2/4"
        sb_lines[1] = "\t".join(c0)
        cm10 = t.joinpath("cm_unreduced_frac.tsv")
        cm10.write_text("\n".join(sb_lines) + "\n", encoding="utf-8")
        expect_fail("W67CM10_unreduced_fraction", lambda: rs.run_replay([("S18", "stage_b", cm10)]))
        passed += 1

        # W67CM11: Non-canonical leading-zero hex rejected
        sb_lines = s18_r1.read_text(encoding="utf-8").splitlines()
        c0 = sb_lines[1].split("\t")
        c0[9] = "0" + c0[9]
        sb_lines[1] = "\t".join(c0)
        cm11 = t.joinpath("cm_bad_hex.tsv")
        cm11.write_text("\n".join(sb_lines) + "\n", encoding="utf-8")
        expect_fail("W67CM11_leading_zero_hex", lambda: rs.run_replay([("S18", "stage_b", cm11)]))
        passed += 1

    # 16. 100% structural preflight on all 3 restored W64 shards (S17=191, S18=187, S19=106)
    s17_rows = rs.parse_track_file("S17_RESTORED", "stage_b", s17_rest)
    s18_rows = rs.parse_track_file("S18_RESTORED", "stage_b", s18_rest)
    s19_rows = rs.parse_track_file("S19_RESTORED", "stage_b", s19_rest)
    if len(s17_rows) != 191 or len(s18_rows) != 187 or len(s19_rows) != 106:
        raise RuntimeError(f"Unexpected restored shard row counts: {len(s17_rows)}/{len(s18_rows)}/{len(s19_rows)}")
    passed += 1

    # 17. Live 5-track unified replay (D1 strict 250 + S19 restored 106 + S18 regen 10+10 + S20 W66 100 = 476 rows)
    res5 = rs.run_replay(
        [
            ("D1_W66_STRICT", "d1_14", d1_strict),
            ("S19_RESTORED_IN95", "stage_b", s19_rest),
            ("S18_REGEN_IN95", "stage_b", s18_r1),
            ("S18_REGEN_W63D", "stage_b", s18_r2),
            ("S20_W66_B2", "stage_b", s20_b2),
        ],
        per_track=2,
        d1_known_pin=d1_pin,
    )
    if res5["preflight"] != 476 or res5["exact_gmp"] != 10:
        raise RuntimeError(f"Unexpected 5-track replay result: {res5}")
    passed += 1

    # 18. Live S17 restored shard audit: reproduce exact +1/1200 qR discrepancy at L=10328400
    s17_fail_msg = ""
    try:
        rs.run_replay([("S17_RESTORED_IN95", "stage_b", s17_rest)], per_track=2)
    except ValueError as exc:
        s17_fail_msg = str(exc)
    if "L=10328400" not in s17_fail_msg or "qR=1/3442800" not in s17_fail_msg or "qR=287/344280" not in s17_fail_msg:
        raise RuntimeError(f"Did not reproduce S17 L=10328400 discrepancy: {s17_fail_msg}")
    diff_s17 = Fraction(287, 344280) - Fraction(1, 3442800)
    if diff_s17 != Fraction(1, 1200):
        raise RuntimeError(f"Unexpected S17 diff: {diff_s17}")
    passed += 1

    print(f"TEST_REPLAY_SEMANTIC_W68: {passed}/{passed} PASS")
    print(f"UNIFIED_5_TRACK_REPLAY: preflight={res5['preflight']}/476 exact_gmp={res5['exact_gmp']}/476 tracks=5 PASS")
    print(f"RESTORED_SHARDS_PREFLIGHT: S17={len(s17_rows)}/191 S18={len(s18_rows)}/187 S19={len(s19_rows)}/106 PASS")
    print(f"S17_GENUINE_FINDING_REPRODUCED: L=10328400 exact_qR=1/3442800 vs claimed_qR=287/344280 (diff=+{diff_s17})")
    print("SEMANTIC_REPLAY_W68_SUMMARY: PASS | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
