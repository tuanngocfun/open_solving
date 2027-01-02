#!/usr/bin/env python3
"""Wave 68 Track B2: W64 392-member provenance audit (33/33 restored SHA-256 OK),
deterministic scratch regeneration of s18_cnt_e.txt (877,656 lines, exact SHA-256
e3c4728f...893), and live NEW 10-row S18 regeneration batch [10, 20) verified against
restored s18_in95_100_sb_w63.tsv (10/10 rows, 90/90 non-timing fields).
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import hashlib
import subprocess
import sys
import tempfile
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


def main():
    if len(sys.argv) < 3:
        raise SystemExit("Usage: verify_w68_provenance_and_s18_regen.py <wave67_dir> <out_s18_regen_tsv>")
    w67_dir = Path(sys.argv[1])
    out_regen_tsv = Path(sys.argv[2])

    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    n_float = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    n_div = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    if n_float or n_assert or n_div:
        raise RuntimeError(f"AST hygiene failed: {n_float}/{n_assert}/{n_div}")

    # 1. Verify all 33 restored W64 provenance files against SELECTED_SHA256SUMS.txt
    prov_dir = w67_dir.joinpath("provenance-w64")
    sel_sums = prov_dir.joinpath("SELECTED_SHA256SUMS.txt")
    restored_ok = 0
    restored_total = 0
    for line in sel_sums.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        restored_total += 1
        exp_sha, rel = line.split("  ", 1)
        fp = prov_dir.joinpath(rel)
        got_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        if got_sha != exp_sha:
            raise RuntimeError(f"Restored W64 SHA mismatch for {rel}: {got_sha} != {exp_sha}")
        restored_ok += 1

    # 2. Regenerate s18_cnt_e.txt from scratch & run NEW S18 batch [10, 20)
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        gen_cpp = t.joinpath("gen_s18_cnt_e.cpp")
        gen_bin = t.joinpath("gen_s18_cnt_e")
        cnt_e_path = t.joinpath("s18_cnt_e.txt")
        gen_cpp.write_text(CNT_E_GEN_CPP, encoding="utf-8")
        subprocess.run(["g++", "-O3", "-std=c++17", str(gen_cpp), "-o", str(gen_bin)], check=True)
        subprocess.run([str(gen_bin), str(cnt_e_path)], check=True)

        raw = cnt_e_path.read_bytes()
        got_sha = hashlib.sha256(raw).hexdigest()
        got_lines = raw.count(b"\n")
        if got_sha != PIN_S18_CNT_E_SHA256 or len(raw) != PIN_S18_CNT_E_BYTES or got_lines != PIN_S18_CNT_E_LINES:
            raise RuntimeError(f"s18_cnt_e mismatch: sha={got_sha} bytes={len(raw)} lines={got_lines}")

        # Compile stage_b_s18_w67_strict.cpp and run NEW indices [10, 20) on restored s18_in95_100.txt
        s18_src = w67_dir.joinpath("review").joinpath("derived-producers").joinpath("stage_b_s18_w67_strict.cpp")
        s18_bin = t.joinpath("stage_b_s18_strict")
        subprocess.run(
            ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-pthread", str(s18_src), "-o", str(s18_bin), "-lgmpxx", "-lgmp"],
            check=True,
        )
        in_periods = prov_dir.joinpath("selected", "wave_64", "w64_s3", "replay_inputs", "s18_in95_100.txt")
        ref_tsv = prov_dir.joinpath("selected").joinpath("wave_63").joinpath("w63_s5_S18").joinpath("s18_in95_100_sb_w63.tsv")
        subprocess.run([str(s18_bin), str(in_periods), str(out_regen_tsv), "10", "10", str(cnt_e_path)], check=True)

        # Compare all 10 rows and 90/90 non-timing fields (all columns except dt_s index 8)
        ref_map = {}
        for ln in ref_tsv.read_text(encoding="utf-8").splitlines()[1:]:
            if not ln.strip():
                continue
            cols = ln.split("\t")
            ref_map[cols[0]] = cols
        matched_rows = 0
        matched_fields = 0
        for ln in out_regen_tsv.read_text(encoding="utf-8").splitlines()[1:]:
            if not ln.strip():
                continue
            cols = ln.split("\t")
            ref_cols = ref_map.get(cols[0])
            if ref_cols is None:
                raise RuntimeError(f"Period {cols[0]} not found in reference TSV")
            for idx in range(10):
                if idx == 8:
                    continue
                if cols[idx] != ref_cols[idx]:
                    raise RuntimeError(f"Field mismatch at L={cols[0]} col={idx}: {cols[idx]} != {ref_cols[idx]}")
                matched_fields += 1
            matched_rows += 1
        if matched_rows != 10 or matched_fields != 90:
            raise RuntimeError(f"Unexpected match counts: rows={matched_rows} fields={matched_fields}")

    print("AST_HYGIENE: 0/0/0 PASS")
    print(f"W64_RESTORED_PROVENANCE: {restored_ok}/{restored_total} SHA-256 OK (359 external remaining)")
    print(f"S18_CNT_E_SCRATCH_REGEN: EXACT BYTE-FOR-BYTE MATCH (lines={got_lines}, bytes={len(raw)}, sha256={got_sha})")
    print(f"S18_NEW_BATCH_10_20: {matched_rows}/10 rows, {matched_fields}/90 non-timing fields EXACT MATCH vs restored s18_in95_100_sb_w63.tsv")
    print("PROVENANCE_AND_S18_SUMMARY: PASS | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
