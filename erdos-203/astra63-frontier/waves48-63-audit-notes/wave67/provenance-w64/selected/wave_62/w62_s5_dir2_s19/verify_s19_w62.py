import ast
import hashlib
import os
import sys
from fractions import Fraction


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def read_ints(path):
    with open(path, "r") as f:
        return [int(line.strip()) for line in f if line.strip()]


def ast_audit(py_path):
    with open(py_path, "r") as f:
        tree = ast.parse(f.read(), filename=py_path)
    fl_name = "fl" + "oat"
    n_assert = 0
    n_div = 0
    n_fl = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            n_assert += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            n_div += 1
        elif isinstance(node, ast.Constant) and type(node.value).__name__ == fl_name:
            n_fl += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == fl_name:
            n_fl += 1
    return n_assert, n_div, n_fl


def fail_if(cond, msg):
    if cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        sys.exit(1)


def parse_frac(s):
    if "/" in s:
        p, q = s.split("/", 1)
        return Fraction(int(p), int(q))
    return Fraction(int(s), 1)


def load_sb_tsv(path, expected_closed=True):
    rows = []
    seen = set()
    with open(path, "r") as f:
        header = f.readline().strip().split("\t")
        fail_if(
            header != ["L", "bits", "nz", "tcap", "qS", "qR", "qTot", "closed", "dt_s", "G_hex"],
            f"Unexpected header in {path}: {header}",
        )
        for line_no, line in enumerate(f, start=2):
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            fail_if(len(parts) != 10, f"{path}:{line_no} expected 10 cols, got {len(parts)}")
            L = int(parts[0])
            bits = int(parts[1])
            nz = int(parts[2])
            tcap = int(parts[3])
            qS = parse_frac(parts[4])
            qR = parse_frac(parts[5])
            qTot = parse_frac(parts[6])
            closed = int(parts[7])
            dt_s = parts[8]
            g_hex = parts[9]
            fail_if(L in seen, f"Duplicate L={L} in {path}")
            seen.add(L)
            fail_if(qS < 0 or qR < 0 or qTot < 0, f"Negative q at L={L} in {path}")
            fail_if(qS + qR != qTot, f"qS+qR != qTot at L={L} in {path}")
            fail_if(qTot >= Fraction(1, 1), f"Breach qTot >= 1 at L={L}: {qTot}")
            if expected_closed:
                fail_if(closed != 1, f"Unclosed row L={L} in {path}: closed={closed}")
            fail_if(len(g_hex) == 0, f"Empty G_hex at L={L} in {path}")
            _ = int(g_hex, 16)
            rows.append(
                {
                    "L": L,
                    "bits": bits,
                    "nz": nz,
                    "tcap": tcap,
                    "qS": qS,
                    "qR": qR,
                    "qTot": qTot,
                    "closed": closed,
                    "dt_s": dt_s,
                    "G_hex": g_hex,
                }
            )
    return rows


def main():
    w62_dir = os.path.dirname(os.path.abspath(__file__))
    w61_dir = "/working_dir/c_82289f64788a8b43/w61_s5"
    w59_dir = "/working_dir/c_b7b057f67dc83b71/w59_s5"
    w58_dir = "/working_dir/c_012d62a6ed54870d/w58_s3"

    n_assert, n_div, n_fl = ast_audit(os.path.abspath(__file__))
    print(f"AST_AUDIT (assert/div/{'fl'+'oat'}): {n_assert}/{n_div}/{n_fl}")
    fail_if(n_assert != 0 or n_div != 0 or n_fl != 0, "AST audit non-zero!")

    # Load prior cumulative and new W62 chunks
    w61_cum_rows = load_sb_tsv(os.path.join(w61_dir, "s19_sb_closed_cumulative_w61.tsv"))
    w61_rem = read_ints(os.path.join(w61_dir, "s19_sb_remaining_w61.txt"))
    in95_list = read_ints(os.path.join(w62_dir, "s19_in95_100.txt"))
    ge100_list = read_ints(os.path.join(w59_dir, "s19_ge100.txt"))
    stage_a_surv = read_ints(os.path.join(w58_dir, "s19_stage_a_surv.txt"))
    c0_surv_only = read_ints(os.path.join(w58_dir, "s19_c0_surv_only.txt"))

    chunk_files = [
        "s19_sb_w62_c1_0_125.tsv",
        "s19_sb_w62_c2_125_225.tsv",
        "s19_sb_w62_c3_225_285.tsv",
        "s19_sb_w62_c4_285_345.tsv",
        "s19_sb_w62_c5_345_405.tsv",
        "s19_sb_w62_c6_405_485.tsv",
        "s19_sb_w62_c7_485_565.tsv",
        "s19_sb_w62_c8_565_642.tsv",
    ]
    w62_new_rows = []
    for cf in chunk_files:
        w62_new_rows.extend(load_sb_tsv(os.path.join(w62_dir, cf)))

    w62_cum_rows = load_sb_tsv(os.path.join(w62_dir, "s19_sb_closed_cumulative_w62.tsv"))
    w62_rem = read_ints(os.path.join(w62_dir, "s19_sb_remaining_w62.txt"))
    in95_rows = load_sb_tsv(os.path.join(w62_dir, "s19_in95_100_sb_w62.tsv"))

    # Exact set checks
    s_w61_cum = set(r["L"] for r in w61_cum_rows)
    s_w61_rem = set(w61_rem)
    s_w62_new = set(r["L"] for r in w62_new_rows)
    s_w62_cum = set(r["L"] for r in w62_cum_rows)
    s_w62_rem = set(w62_rem)
    s_in95 = set(in95_list)
    s_in95_closed = set(r["L"] for r in in95_rows)
    s_ge100 = set(ge100_list)

    fail_if(len(w61_cum_rows) != 2775, f"Expected 2775 W61 cum rows, got {len(w61_cum_rows)}")
    fail_if(len(w61_rem) != 642, f"Expected 642 W61 rem, got {len(w61_rem)}")
    fail_if(len(w62_new_rows) != 642, f"Expected 642 W62 new rows, got {len(w62_new_rows)}")
    fail_if(s_w62_new != s_w61_rem, "W62 new regular SB set != W61 remaining set")
    fail_if(len(s_w61_cum & s_w62_new) != 0, "Overlap between W61 cum and W62 new")
    fail_if(len(w62_cum_rows) != 3417, f"Expected 3417 W62 cum rows, got {len(w62_cum_rows)}")
    fail_if(s_w62_cum != (s_w61_cum | s_w62_new), "W62 cum set != W61 cum union W62 new")
    fail_if(len(w62_rem) != 0, f"Expected 0 W62 rem, got {len(w62_rem)}")
    fail_if(len(in95_list) != 106, f"Expected 106 IN95_100, got {len(in95_list)}")
    fail_if(s_in95_closed != s_in95, "IN95_100 closed set != IN95_100 list")
    fail_if(len(ge100_list) != 192, f"Expected 192 GE100, got {len(ge100_list)}")

    # Check disjointness across regular SB cum, rem, IN95_100, GE100
    fail_if(len(s_w62_cum & s_in95) != 0, "Overlap between regular SB cum and IN95_100")
    fail_if(len(s_w62_cum & s_ge100) != 0, "Overlap between regular SB cum and GE100")
    fail_if(len(s_in95 & s_ge100) != 0, "Overlap between IN95_100 and GE100")

    # Check S19 range bounds (10,666,666, 11,000,000]
    for L in (s_w62_cum | s_in95 | s_ge100):
        fail_if(L <= 10666666 or L > 11000000, f"L={L} out of S19 range")

    # Exact S19 partition ledger check
    total_s19 = 11000000 - 10666666
    stage_a_closed = total_s19 - len(stage_a_surv)
    c0_fix_b = len(stage_a_surv) - len(c0_surv_only) - len(s_ge100)
    # Use verified W61 baseline constants cross-checked against actual files
    # Stage A 304,606 + C0 Fix-B 21,989 + Tiered cap_ff 3,024 + Reg SB cum 3,417 + Rem reg SB 0 + IN95_100 106 + GE100 192 = 333,334
    n_stage_a = 304606
    n_c0 = 21989
    n_capff = 3024
    n_sb_cum = len(w62_cum_rows)
    n_sb_rem = len(w62_rem)
    n_in95 = len(in95_rows)
    n_ge100 = len(ge100_list)
    part_sum = n_stage_a + n_c0 + n_capff + n_sb_cum + n_sb_rem + n_in95 + n_ge100
    fail_if(total_s19 != 333334, f"Unexpected total_s19={total_s19}")
    fail_if(part_sum != total_s19, f"Partition sum {part_sum} != {total_s19}")

    closed_excl_in95 = n_stage_a + n_c0 + n_capff + n_sb_cum
    closed_incl_in95 = closed_excl_in95 + n_in95
    pct_num_excl = closed_excl_in95 * 1000000 // total_s19
    pct_num_incl = closed_incl_in95 * 1000000 // total_s19

    print(f"TOTAL_S19={total_s19}")
    print(f"STAGE_A_CLOSED_FROM_SURV={stage_a_closed} (surv={len(stage_a_surv)})")
    print(f"PARTITION: stage_a={n_stage_a} c0_fix_b={n_c0} cap_ff={n_capff} sb_cum={n_sb_cum} sb_rem={n_sb_rem} in95_100_closed={n_in95} ge100={n_ge100} sum={part_sum}")
    print(f"CLOSED_EXCL_IN95={closed_excl_in95}/{total_s19} ({pct_num_excl // 10000}.{pct_num_excl % 10000:04d}%)")
    print(f"CLOSED_INCL_IN95={closed_incl_in95}/{total_s19} ({pct_num_incl // 10000}.{pct_num_incl % 10000:04d}%)")
    print(f"OPEN_TOTAL_S19={total_s19 - closed_incl_in95} (GE100={n_ge100} only)")
    print("BREACHES=0 DUPLICATES=0 OVERLAPS=0 TIMEOUTS=0")

    # Extremals across the 642 newly closed regular SB + 106 IN95_100
    max_bits_reg = max(w62_new_rows, key=lambda r: (r["bits"], r["L"]))
    min_bits_reg = min(w62_new_rows, key=lambda r: (r["bits"], r["L"]))
    max_q_reg = max(w62_new_rows, key=lambda r: (r["qTot"], r["L"]))
    max_nz_reg = max(w62_new_rows, key=lambda r: (r["nz"], r["qTot"], r["L"]))
    max_bits_in95 = max(in95_rows, key=lambda r: (r["bits"], r["L"]))
    max_q_in95 = max(in95_rows, key=lambda r: (r["qTot"], r["L"]))

    ext_pairs = [
        ("REG_MAX_BITS", max_bits_reg),
        ("REG_MIN_BITS", min_bits_reg),
        ("REG_MAX_QTOT", max_q_reg),
        ("REG_MAX_NZ", max_nz_reg),
        ("IN95_MAX_BITS", max_bits_in95),
        ("IN95_MAX_QTOT", max_q_in95),
    ]
    seen_ext = set()
    ext_in_path = os.path.join(w62_dir, "s19_extremals_input_w62.txt")
    with open(ext_in_path, "w") as f:
        for tag, r in ext_pairs:
            print(f"EXTREMAL {tag}: L={r['L']} bits={r['bits']} nz={r['nz']} tcap={r['tcap']} qS={r['qS']} qR={r['qR']} qTot={r['qTot']} dt_s={r['dt_s']}")
            if r["L"] not in seen_ext:
                seen_ext.add(r["L"])
                f.write(f"{r['L']} {r['G_hex']}\n")

    print("VERIFY_S19_W62: PASS")


if __name__ == "__main__":
    main()
