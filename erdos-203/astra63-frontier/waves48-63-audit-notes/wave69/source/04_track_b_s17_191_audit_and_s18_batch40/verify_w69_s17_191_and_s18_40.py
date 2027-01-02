#!/usr/bin/env python3
"""
Wave 69 Track B2:
  1. Deterministic scratch regeneration of s18_cnt_e.txt (PMAX=22,000,000, EMAX=10,666,666),
     verifying exact byte-for-byte SHA-256 e3c4728f...893 (877,656 lines, 8,690,536 bytes).
  2. Exhaustive 191/191-row Stage B GMP audit of restored S17 shard s17_in95_100_sb_w64.tsv
     (verifying 191/191 G_hex, bits, qS, closed=1, exact_qTot < 1; separating exact 9-field
     matches from strictly conservative qR over-bounds with 0 non-conservative rows).
  3. Live regeneration of 40 NEW S18 rows (indices [20, 60) of public s18_in95_100.txt)
     using stage_b_s18_w67_strict.cpp + scratch s18_cnt_e.txt, verified 40/40 rows
     (360/360 non-timing fields) against restored s18_in95_100_sb_w63.tsv, raising
     cumulative verified S18 regeneration from 30/875 to 70/875.
AST 0/0/0 compliant: zero float literals, zero assert statements, zero true-division operators.
"""

import argparse
import csv
import hashlib
import os
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

PIN_S18_CNT_E_SHA256 = "e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893"
PIN_S18_CNT_E_LINES = 877656
PIN_S18_CNT_E_BYTES = 8690536

CNT_E_GEN_CPP = r"""
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}

int main(int argc, char** argv) {
    if (argc < 2) return 2;
    const uint32_t PMAX = 22000000;
    std::vector<uint32_t> spf(PMAX + 1, 0);
    std::vector<uint32_t> primes;
    primes.reserve(1400000);
    for (uint32_t i = 2; i <= PMAX; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            primes.push_back(i);
        }
        for (uint32_t p : primes) {
            uint64_t v = (uint64_t)i * p;
            if (v > PMAX) break;
            spf[v] = p;
            if (p == spf[i]) break;
        }
    }
    const uint32_t EMAX = 10666666;
    std::vector<uint32_t> cnt(EMAX + 1, 0);
    for (uint32_t p : primes) {
        if (p < 5) continue;
        uint32_t phi = p - 1;
        uint32_t tmp = phi;
        uint32_t pf[16];
        int npf = 0;
        while (tmp > 1) {
            uint32_t q = spf[tmp];
            pf[npf++] = q;
            while (tmp % q == 0) tmp /= q;
        }
        uint32_t o2 = phi, o3 = phi;
        for (int i = 0; i < npf; ++i) {
            uint32_t q = pf[i];
            while (o2 % q == 0 && powmod(2, o2 / q, p) == 1) o2 /= q;
            while (o3 % q == 0 && powmod(3, o3 / q, p) == 1) o3 /= q;
        }
        uint32_t g = std::__gcd(o2, o3);
        uint32_t e = (o2 / g) * o3;
        if (e <= EMAX) {
            cnt[e]++;
        }
    }
    std::ofstream out(argv[1], std::ios::binary);
    for (uint32_t e = 1; e <= EMAX; ++e) {
        if (cnt[e]) out << e << " " << cnt[e] << "\n";
    }
    return 0;
}
"""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_frac(s: str) -> Fraction:
    s = s.strip()
    if "/" in s:
        a, b = s.split("/")
        return Fraction(int(a), int(b))
    return Fraction(int(s), 1)


def load_tsv_by_l(path: Path) -> dict:
    out = {}
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            out[int(row["L"])] = row
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--producer-cpp", required=True)
    ap.add_argument("--s17-in", required=True)
    ap.add_argument("--s17-ref", required=True)
    ap.add_argument("--s18-in", required=True)
    ap.add_argument("--s18-ref", required=True)
    ap.add_argument("--out-s18-tsv", required=True)
    ap.add_argument("--out-s17-summary", required=True)
    args = ap.parse_args()

    print("=== WAVE 69 TRACK B2: EXHAUSTIVE 191-ROW S17 AUDIT & 40-ROW S18 BATCH [20, 60) ===")
    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        # 1. Compile & run scratch s18_cnt_e.txt generator
        gen_cpp = tp.joinpath("gen_cnt_e.cpp")
        gen_exe = tp.joinpath("gen_cnt_e")
        cnt_e_path = tp.joinpath("s18_cnt_e.txt")
        gen_cpp.write_text(CNT_E_GEN_CPP, encoding="utf-8")
        subprocess.run(["g++", "-O3", "-std=c++17", str(gen_cpp), "-o", str(gen_exe)], check=True)
        subprocess.run([str(gen_exe), str(cnt_e_path)], check=True)

        cnt_sha = sha256_file(cnt_e_path)
        cnt_bytes = cnt_e_path.stat().st_size
        with cnt_e_path.open("r", encoding="utf-8") as f:
            cnt_lines = sum(1 for _ in f)
        require(cnt_sha == PIN_S18_CNT_E_SHA256, f"s18_cnt_e SHA mismatch: {cnt_sha}")
        require(cnt_lines == PIN_S18_CNT_E_LINES, f"s18_cnt_e lines mismatch: {cnt_lines}")
        require(cnt_bytes == PIN_S18_CNT_E_BYTES, f"s18_cnt_e bytes mismatch: {cnt_bytes}")
        print(f"[1] SCRATCH_S18_CNT_E: lines={cnt_lines} bytes={cnt_bytes} sha256={cnt_sha} PASS")

        # 2. Compile strict C++ producer & run its --unit-test
        prod_exe = tp.joinpath("stage_b_s18_w67_strict")
        subprocess.run(
            ["g++", "-O3", "-std=c++17", args.producer_cpp, "-o", str(prod_exe), "-lgmpxx", "-lgmp"],
            check=True,
        )
        ut = subprocess.run([str(prod_exe), "--unit-test"], capture_output=True, text=True, check=True)
        print(f"[2] PRODUCER_UNIT_TEST: {ut.stdout.strip().splitlines()[-1]}")

        # 3. Run S17 191 rows (split into 2 parallel shards for speed) AND S18 40 rows [20, 60)
        s17_p1 = tp.joinpath("s17_part1.tsv")
        s17_p2 = tp.joinpath("s17_part2.tsv")
        s18_out = Path(args.out_s18_tsv)
        p1 = subprocess.Popen([str(prod_exe), args.s17_in, str(s17_p1), "0", "96", str(cnt_e_path)])
        p2 = subprocess.Popen([str(prod_exe), args.s17_in, str(s17_p2), "96", "95", str(cnt_e_path)])
        p3 = subprocess.Popen([str(prod_exe), args.s18_in, str(s18_out), "20", "40", str(cnt_e_path)])
        rc1, rc2, rc3 = p1.wait(), p2.wait(), p3.wait()
        require(rc1 == 0 and rc2 == 0 and rc3 == 0, f"Producer exit codes: {rc1}, {rc2}, {rc3}")

        # 4. Audit all 191 S17 rows vs restored s17_in95_100_sb_w64.tsv
        s17_ref = load_tsv_by_l(Path(args.s17_ref))
        s17_exact = {}
        for part in (s17_p1, s17_p2):
            s17_exact.update(load_tsv_by_l(part))
        require(len(s17_ref) == 191 and len(s17_exact) == 191, f"S17 count mismatch: {len(s17_ref)} vs {len(s17_exact)}")
        require(set(s17_ref.keys()) == set(s17_exact.keys()), "S17 L-set mismatch")

        exact_9 = 0
        strictly_cons = 0
        non_cons = 0
        diff_hist = Counter()
        max_qtot = Fraction(0)
        max_qtot_l = 0
        summary_rows = []
        for l_val in sorted(s17_ref.keys()):
            r_ref = s17_ref[l_val]
            r_ex = s17_exact[l_val]
            require(r_ref["G_hex"].lower() == r_ex["G_hex"].lower(), f"S17 G_hex mismatch at L={l_val}")
            require(int(r_ref["bits"]) == int(r_ex["bits"]), f"S17 bits mismatch at L={l_val}")
            require(parse_frac(r_ref["qS"]) == parse_frac(r_ex["qS"]), f"S17 qS mismatch at L={l_val}")
            require(int(r_ref["closed"]) == 1 and int(r_ex["closed"]) == 1, f"S17 closed!=1 at L={l_val}")
            ex_qtot = parse_frac(r_ex["qTot"])
            require(ex_qtot < 1, f"S17 exact qTot >= 1 at L={l_val}")
            if ex_qtot > max_qtot:
                max_qtot = ex_qtot
                max_qtot_l = l_val

            ref_qr = parse_frac(r_ref["qR"])
            ex_qr = parse_frac(r_ex["qR"])
            diff = ref_qr - ex_qr
            if (
                int(r_ref["nz"]) == int(r_ex["nz"])
                and int(r_ref["tcap"]) == int(r_ex["tcap"])
                and diff == 0
                and parse_frac(r_ref["qTot"]) == ex_qtot
            ):
                exact_9 += 1
                cat = "EXACT_9"
            elif diff > 0:
                strictly_cons += 1
                diff_hist[str(diff)] += 1
                cat = "STRICTLY_CONSERVATIVE"
            else:
                non_cons += 1
                cat = "NON_CONSERVATIVE"
            summary_rows.append([
                str(l_val), cat, r_ref["nz"], r_ex["nz"], r_ref["tcap"], r_ex["tcap"],
                r_ref["qR"], r_ex["qR"], str(diff), r_ex["qTot"], r_ex["closed"],
            ])

        out_sum = Path(args.out_s17_summary)
        with out_sum.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["L", "status", "ref_nz", "exact_nz", "ref_tcap", "exact_tcap",
                        "ref_qR", "exact_qR", "qR_diff", "exact_qTot", "exact_closed"])
            w.writerows(summary_rows)

        require(non_cons == 0, f"Found {non_cons} non-conservative S17 rows!")
        require(exact_9 == 72 and strictly_cons == 119, f"Expected 72/119 split, got {exact_9}/{strictly_cons}")
        print(f"[3] S17_191_AUDIT: G_hex/bits/qS/closed=191/191 exact_9={exact_9}/191 "
              f"strictly_conservative={strictly_cons}/191 non_conservative={non_cons} "
              f"distinct_pos_diffs={len(diff_hist)} max_exact_qTot={max_qtot} (L={max_qtot_l})")
        print(f"    top_qR_diffs={diff_hist.most_common(5)}")

        # 5. Verify 40 NEW S18 rows [20, 60) vs restored s18_in95_100_sb_w63.tsv
        s18_ref = load_tsv_by_l(Path(args.s18_ref))
        s18_new = load_tsv_by_l(s18_out)
        require(len(s18_new) == 40, f"Expected 40 S18 rows, got {len(s18_new)}")
        fields_9 = ["L", "bits", "nz", "tcap", "qS", "qR", "qTot", "closed", "G_hex"]
        matched_fields = 0
        for l_val in sorted(s18_new.keys()):
            require(l_val in s18_ref, f"S18 L={l_val} missing from restored s18_in95_100_sb_w63.tsv")
            for fld in fields_9:
                v_new = s18_new[l_val][fld].strip().lower()
                v_ref = s18_ref[l_val][fld].strip().lower()
                require(v_new == v_ref, f"S18 mismatch at L={l_val} field={fld}: {v_new} != {v_ref}")
                matched_fields += 1
        require(matched_fields == 360, f"Expected 360 matched fields, got {matched_fields}")
        l_min, l_max = min(s18_new.keys()), max(s18_new.keys())
        print(f"[4] S18_BATCH40_REGEN [20,60): rows=40/40 fields={matched_fields}/360 "
              f"L_range=[{l_min}, {l_max}] cumulative_S18=70/875 PASS")
    print("PASS: TRACK_B2_S17_191_AND_S18_BATCH40_VERIFIED")


if __name__ == "__main__":
    main()
