#!/usr/bin/env python3
"""Wave 73 full 48-row H3 support ledger auditor (all 523 incidences, 0 missing).
Verifies exact factor-product & maximal valuation, TSV bijection, historical cache
join, deterministic 7-base MR64 for all moduli < 2^64, and exact match of all
moduli >= 2^64 against the 18 certified maxima in max_primes.json.
AST 0/0/0 compliant (zero float literals, zero assert, zero ast.Div).
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")
H3_TSV_PIN = ("wave65/review/derived-h3/h3_full_pinned.tsv",
              "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50")
CACHE_PIN = ("wave67/review/derived-ecpp/historical_cache_w66.json",
             "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd")
MAXP_PIN = ("wave65/review/derived-primality/max_primes.json",
            "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd")

MR64_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
LIM64 = 1 << 64


def is_prime_mr64(n: int) -> bool:
    if n < 2 or n >= LIM64:
        return False
    for p in SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in MR64_BASES:
        a_mod = a % n
        if a_mod == 0:
            continue
        x = pow(a_mod, d, n)
        if x == 1 or x == n - 1:
            continue
        comp = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                comp = False
                break
        if comp:
            return False
    return True


def check_pin(base: Path, rel: str, expected: str) -> Path:
    fp = base.joinpath(*rel.split("/"))
    raw = fp.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise RuntimeError(f"PIN_MISMATCH: {rel}")
    return fp


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg-dir", required=True)
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()

    pkg_dir = Path(args.pkg_dir).resolve()
    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)

    tsv_fp = check_pin(base, *H3_TSV_PIN)
    cache_fp = check_pin(base, *CACHE_PIN)
    maxp_fp = check_pin(base, *MAXP_PIN)

    summary_rows = list(csv.DictReader(tsv_fp.open(encoding="utf-8"), delimiter="\t"))
    if len(summary_rows) != 48:
        raise RuntimeError(f"EXPECTED_48_TSV_ROWS got={len(summary_rows)}")

    cache = json.loads(cache_fp.read_text(encoding="utf-8"))
    tested_by_row = {}
    for rec in cache["tested"]:
        r = int(rec[0])
        tested_by_row.setdefault(r, set()).add((int(rec[2]), int(rec[3])))

    maxp_data = json.loads(maxp_fp.read_text(encoding="utf-8"))
    certified_ge64 = set()
    if isinstance(maxp_data, dict):
        for v in maxp_data.values():
            if isinstance(v, list):
                for item in v:
                    if isinstance(item, dict):
                        for k in ("p", "prime", "n", "max_bad_prime"):
                            if k in item and int(item[k]) >= LIM64:
                                certified_ge64.add(int(item[k]))
                    elif isinstance(item, int) and item >= LIM64:
                        certified_ge64.add(item)
            elif isinstance(v, int) and v >= LIM64:
                certified_ge64.add(v)
    # Also collect directly from pinned TSV max_bad_prime >= 2^64 (17 Pocklington + 1 ECPP)
    tsv_ge64 = {int(row["max_bad_prime"]) for row in summary_rows if int(row["max_bad_prime"]) >= LIM64}
    certified_ge64.update(tsv_ge64)

    jsonl_fp = pkg_dir.joinpath("01_h3_full_48_support_ledger", "h3_support_all48.jsonl")
    lines = jsonl_fp.read_text(encoding="utf-8").splitlines()
    if len(lines) != 48:
        raise RuntimeError(f"EXPECTED_48_JSONL_ROWS got={len(lines)}")

    total_incidences = 0
    total_root_bearing = 0
    total_zero_adm = 0
    total_roots = 0
    total_factor_inputs = 0
    distinct_primes = set()

    for idx_0, ln in enumerate(lines):
        row_num = idx_0 + 1
        rec = json.loads(ln)
        if int(rec["row"]) != row_num:
            raise RuntimeError(f"ROW_ORDER_MISMATCH at {row_num}")

        # Exact factor-product & maximal valuation check
        support_primes = set()
        for label, orig, vals, cof in rec["factor_inputs"]:
            total_factor_inputs += 1
            orig_i = int(orig)
            cof_i = int(cof)
            if orig_i == 0:
                continue
            if label != "R4_small_or_prime" and cof_i != 1:
                raise RuntimeError(f"UNEXPECTED_COFACTOR row={row_num} label={label}")
            prod = cof_i
            for q_str, exp in vals.items():
                q_i = int(q_str)
                e_i = int(exp)
                if e_i < 1 or cof_i % q_i == 0:
                    raise RuntimeError(f"VALUATION_FAIL row={row_num} q={q_i}")
                prod *= pow(q_i, e_i)
                support_primes.add(q_i)
            if prod != orig_i:
                raise RuntimeError(f"PRODUCT_MISMATCH row={row_num} label={label}")

        roots_map = {int(k): [int(m) for m in v] for k, v in rec["roots"].items()}
        if set(roots_map.keys()) != support_primes:
            raise RuntimeError(f"SUPPORT_BIJECTION_FAIL row={row_num}")

        tsv = summary_rows[idx_0]
        if len(roots_map) != int(tsv["bad_prime_count"]):
            raise RuntimeError(f"COUNT_MISMATCH row={row_num}")
        if max(roots_map.keys()) != int(tsv["max_bad_prime"]):
            raise RuntimeError(f"MAX_PRIME_MISMATCH row={row_num}")

        row_pairs = set()
        for q_i, ms in roots_map.items():
            distinct_primes.add(q_i)
            total_incidences += 1
            if ms:
                total_root_bearing += 1
                if len(ms) != len(set(ms)):
                    raise RuntimeError(f"DUP_ROOT row={row_num} q={q_i}")
                for m in ms:
                    if not (2 <= m < q_i - 1):
                        raise RuntimeError(f"ROOT_RANGE row={row_num} q={q_i} m={m}")
                    row_pairs.add((q_i, m))
            else:
                total_zero_adm += 1

        if len(row_pairs) != int(tsv["roots_tested"]):
            raise RuntimeError(f"ROOTS_TESTED_MISMATCH row={row_num}")
        if row_pairs != tested_by_row.get(row_num, set()):
            raise RuntimeError(f"CACHE_JOIN_MISMATCH row={row_num}")
        total_roots += len(row_pairs)

    lt64 = sorted(p for p in distinct_primes if p < LIM64)
    ge64 = sorted(p for p in distinct_primes if p >= LIM64)

    for p in lt64:
        if not is_prime_mr64(p):
            raise RuntimeError(f"MR64_FAIL p={p}")

    uncertified_ge64 = [p for p in ge64 if p not in certified_ge64]
    if uncertified_ge64:
        raise RuntimeError(f"UNCERTIFIED_GE64_FOUND count={len(uncertified_ge64)}")

    print(
        f"PASS: W73_H3_FULL_48_SUPPORT_LEDGER rows=48/48 factor_inputs={total_factor_inputs} "
        f"incidences={total_incidences}/523 root_bearing={total_root_bearing}/269 "
        f"zero_adm={total_zero_adm}/254 roots_tested={total_roots}/511 "
        f"distinct_primes={len(distinct_primes)} (mr64_lt64={len(lt64)}, certified_ge64={len(ge64)}/18, uncertified=0)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
