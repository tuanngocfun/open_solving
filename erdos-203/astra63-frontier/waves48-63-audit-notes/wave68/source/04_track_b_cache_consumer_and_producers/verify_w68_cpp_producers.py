#!/usr/bin/env python3
"""Wave 68 Track B3: Compile & run d31125f's 3 strict C++ producers (0 warnings,
590/590 S18 unit tests, 46/46 malformed negative tests incl. threads=0).
Uses tempfile.TemporaryDirectory() so zero binaries remain in package.
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import subprocess
import sys
import tempfile
from pathlib import Path


def compile_cpp(src_path, out_bin):
    cmd = [
        "g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-pthread",
        str(src_path), "-o", str(out_bin), "-lgmpxx", "-lgmp",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compile failed for {src_path}: {res.stderr}")
    if res.stderr.strip():
        raise RuntimeError(f"Compiler warnings for {src_path}: {res.stderr}")


def run_neg(bin_path, args, out_file):
    if out_file.exists():
        out_file.unlink()
    res = subprocess.run([str(bin_path)] + args, capture_output=True, text=True)
    if res.returncode != 2:
        raise RuntimeError(f"Expected rc=2 for {bin_path.name} {args}, got rc={res.returncode}")
    if out_file.exists():
        raise RuntimeError(f"Output file was created on failure for {bin_path.name} {args}")


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: verify_w68_cpp_producers.py <wave67_derived_producers_dir>")
    pdir = Path(sys.argv[1])

    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    n_float = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    n_div = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    if n_float or n_assert or n_div:
        raise RuntimeError(f"AST hygiene failed: {n_float}/{n_assert}/{n_div}")

    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        b_s18 = t.joinpath("stage_b_s18_strict")
        b_s20 = t.joinpath("stage_b_s20_strict")
        b_gl = t.joinpath("gl_bypass_v4_strict")
        compile_cpp(pdir.joinpath("stage_b_s18_w67_strict.cpp"), b_s18)
        compile_cpp(pdir.joinpath("stage_b_s20_w67_strict.cpp"), b_s20)
        compile_cpp(pdir.joinpath("gl_bypass_v4_w67_strict.cpp"), b_gl)

        # S18 unit tests
        ut = subprocess.run([str(b_s18), "--unit-test"], capture_output=True, text=True)
        if ut.returncode != 0 or "590/590 PASS" not in ut.stdout:
            raise RuntimeError(f"S18 unit test failed: {ut.stdout} {ut.stderr}")

        # Minimal valid fixtures for negative testing
        census_ok = t.joinpath("census_ok.txt")
        census_ok.write_text("4 1\n6 1\n", encoding="utf-8")
        in_ok = t.joinpath("in_ok.txt")
        in_ok.write_text("4\n6\n", encoding="utf-8")
        in_dup = t.joinpath("in_dup.txt")
        in_dup.write_text("4\n4\n", encoding="utf-8")
        in_bad = t.joinpath("in_bad.txt")
        in_bad.write_text("4\nnot_int\n", encoding="utf-8")
        in_neg = t.joinpath("in_neg.txt")
        in_neg.write_text("-4\n", encoding="utf-8")
        in_empty = t.joinpath("in_empty.txt")
        in_empty.write_text("", encoding="utf-8")
        in_gt_cut = t.joinpath("in_gt_cut.txt")
        in_gt_cut.write_text("12\n", encoding="utf-8")
        c_empty = t.joinpath("c_empty.txt")
        c_empty.write_text("", encoding="utf-8")
        c_trail = t.joinpath("c_trail.txt")
        c_trail.write_text("4 1\njunk 2\n", encoding="utf-8")
        c_dangle = t.joinpath("c_dangle.txt")
        c_dangle.write_text("4 1\n6\n", encoding="utf-8")
        c_dup = t.joinpath("c_dup.txt")
        c_dup.write_text("4 1\n4 2\n", encoding="utf-8")
        c_oob = t.joinpath("c_oob.txt")
        c_oob.write_text("99999999 1\n", encoding="utf-8")

        out_f = t.joinpath("out.tsv")
        neg_passed = 0

        # 17 negative tests each for S18 and S20 (34 total)
        for b_sb in (b_s18, b_s20):
            sb_cases = [
                [str(in_dup), str(out_f), "0", "2", str(census_ok)],                # duplicate_L
                [str(in_bad), str(out_f), "0", "2", str(census_ok)],                # malformed_L
                [str(in_neg), str(out_f), "0", "2", str(census_ok)],                # negative_L
                [str(in_empty), str(out_f), "0", "2", str(census_ok)],              # empty_in
                [str(in_ok), str(out_f), "abc", "2", str(census_ok)],               # bad_start
                [str(in_ok), str(out_f), "-1", "2", str(census_ok)],                # neg_start
                [str(in_ok), str(out_f), "0", "abc", str(census_ok)],               # bad_count
                [str(in_ok), str(out_f), "0", "-2", str(census_ok)],                # neg_count
                [str(in_ok), str(out_f), "0", "99", str(census_ok)],                # count_overrequest
                [str(in_ok), str(out_f), "0", "2", str(c_empty)],                   # empty_census
                [str(in_ok), str(out_f), "0", "2", str(c_trail)],                   # trailing_bad_census
                [str(in_ok), str(out_f), "0", "2", str(c_dangle)],                  # dangling_census
                [str(in_ok), str(out_f), "0", "2", str(c_dup)],                     # dup_census
                [str(in_ok), str(out_f), "0", "2", str(c_oob)],                     # oob_census
                [str(in_ok), str(out_f), "0", "2", str(t.joinpath("missing.txt"))], # missing_census
                [str(t.joinpath("missing_in.txt")), str(out_f), "0", "2", str(census_ok)], # missing_in
                [str(in_ok), str(out_f), "0", "2", str(census_ok), "extra_arg"],    # extra_arg
            ]
            for args in sb_cases:
                run_neg(b_sb, args, out_f)
                neg_passed += 1

        # 12 negative tests for gl_bypass_v4_strict
        gl_ok = t.joinpath("gl_ok.tsv")
        gl_ok.write_text("L\tknown_sum_ceil\tsaving\n4\t0.1\t0.1\n", encoding="utf-8")
        gl_hdr = t.joinpath("gl_hdr.tsv")
        gl_hdr.write_text("BAD\tHDR\tROW\n4\t0.1\t0.1\n", encoding="utf-8")
        gl_trunc = t.joinpath("gl_trunc.tsv")
        gl_trunc.write_text("L\tknown_sum_ceil\tsaving\n4\t0.1\n", encoding="utf-8")
        gl_over = t.joinpath("gl_over.tsv")
        gl_over.write_text("L\tknown_sum_ceil\tsaving\n4\t0.1\t0.1\textra\n", encoding="utf-8")
        gl_dup = t.joinpath("gl_dup.tsv")
        gl_dup.write_text("L\tknown_sum_ceil\tsaving\n4\t0.1\t0.1\n4\t0.1\t0.1\n", encoding="utf-8")
        gl_neg = t.joinpath("gl_neg.tsv")
        gl_neg.write_text("L\tknown_sum_ceil\tsaving\n-4\t0.1\t0.1\n", encoding="utf-8")
        gl_empty = t.joinpath("gl_empty.tsv")
        gl_empty.write_text("L\tknown_sum_ceil\tsaving\n", encoding="utf-8")
        gl_cases = [
            [str(gl_ok), str(out_f), "0", "10"],          # threads=0
            [str(gl_ok), str(out_f), "abc", "10"],        # junk_threads
            [str(gl_ok), str(out_f), "1", "abc"],         # junk_cutoff
            [str(gl_ok), str(out_f), "1", "2"],           # cutoff_below_domain
            [str(gl_hdr), str(out_f), "1", "10"],         # wrong_header
            [str(gl_trunc), str(out_f), "1", "10"],       # truncated_row
            [str(gl_over), str(out_f), "1", "10"],        # overflow_row
            [str(gl_dup), str(out_f), "1", "10"],         # duplicate_L
            [str(gl_neg), str(out_f), "1", "10"],         # negative_L
            [str(gl_empty), str(out_f), "1", "10"],       # empty_data
            [str(t.joinpath("missing_gl.tsv")), str(out_f), "1", "10"],  # missing_in
            [str(gl_ok), str(out_f), "-1", "10"],         # neg_threads
        ]
        for args in gl_cases:
            run_neg(b_gl, args, out_f)
            neg_passed += 1

    print("AST_HYGIENE: 0/0/0 PASS")
    print("CPP_COMPILE_3_STRICT: 3/3 OK (0 warnings)")
    print("S18_UNIT_TESTS: 590/590 PASS")
    print(f"CPP_MALFORMED_NEGATIVE_TESTS: {neg_passed}/46 PASS (all rc=2, no output file)")
    print("CPP_PRODUCERS_SUMMARY: PASS | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
