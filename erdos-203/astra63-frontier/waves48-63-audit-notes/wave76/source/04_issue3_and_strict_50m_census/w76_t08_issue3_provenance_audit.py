#!/usr/bin/env python3
"""Wave 76 Track 8: Issue #3 Inherited Finite-Period Provenance & Live Replay Audit.

Fail-closed, AST 0/0/0 compliant verifier honoring ERDOS_REPO_DIR (or --repo-dir).
Separates [LIVE_REPLAYED] arithmetic/GMP checks from [PIN_ONLY / STILL_OPEN_FOR_ISSUE_3]
obligations across D1, S18 (678 residual delta targets), S17, and S19.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")
STAGE_B_HEADER = "L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex"
DET_COLS = (0, 1, 2, 3, 4, 5, 6, 7, 9)

PRIMALITY_PINS: Tuple[Tuple[str, str], ...] = (
    ("wave67/source/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py",
     "b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318"),
    ("wave65/review/derived-primality/verify_max_primes.py",
     "4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d"),
    ("wave67/review/derived-ecpp/historical_cache_w66.json",
     "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd"),
    ("wave65/review/derived-h3/h3_full_pinned.tsv",
     "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50"),
    ("wave65/review/derived-primality/max_primes.json",
     "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd"),
    ("wave66/source/01_issue4_live_and_primality/p173_ecpp_cert.json",
     "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e"),
    ("wave70/source/02_track_a_consolidated_strict_primality_and_geometry/run_w70_strict_primality_and_geometry.py",
     "ad399279a1ee7d72680b5d450d8629bb1142c97d6cfb026bdd28002c615a26ac"),
)

D1_PINS: Tuple[Tuple[str, str], ...] = (
    ("wave67/review/derived-finite/d1_strict_corrected_w66_250.tsv",
     "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e"),
    ("wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_14col.tsv",
     "bea5052c7f2ec7c2b96bf7059c4958fb5225e9dce37576387fc7c46e0fb057d5"),
    ("wave66/source/03_dir1_2m_2p5m_14col/gl_2M_2p5M_w66_250_raw.tsv",
     "2bf30c797151dde559f3b5e443c15c01ed1d5fe3e249b9f18ed0ba33b9830111"),
    ("wave66/source/03_dir1_2m_2p5m_14col/chunk_2m_w66_250_in.tsv",
     "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"),
    ("wave70/review/d1/independent_d1_full.py",
     "9860ea7ba32faa58efcac37cf2fbbb62f6e811f4a15688f30553284fbc5ec6a0"),
)

S18_SLICES: Tuple[Tuple[str, str, int], ...] = (
    ("wave66/source/02_issue3_replay_and_s18/s18_regen_in95_10.tsv",
     "55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0", 10),
    ("wave68/source/05_track_b_w64_provenance_and_s18_regen/s18_regen_in95_10_20_w68.tsv",
     "363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c", 10),
    ("wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s18_regen_in95_20_60_w69.tsv",
     "424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5", 40),
    ("wave71/source/04_s18_fresh_replay_and_union/s18_fresh_in95_60_187_w71.tsv",
     "6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62", 127),
)

S18_REF = (
    "wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv",
    "3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610",
)
S18_TARGET = (
    "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s18_in95_100.txt",
    "5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb",
)
S18_DELTA10 = (
    "wave66/source/02_issue3_replay_and_s18/s18_regen_w63delta_10.tsv",
    "25a1c38063a5b5c00ec07f387ef2deedb2896b8bcf171d2ec23f2b04399459d7",
)
S18_GE100 = (
    "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s18_ge100.txt",
    "05d7ae8c06f9a3182de200fefe4ff7453d178b955580c5bff7e32e108f4d59eb",
)
S18_W70_CRLF = "wave70/source/04_track_b_s18_complete_public_in95_and_gmp_stage_b/s18_regen_in95_60_187_w70.tsv"
S18_REMAINING_EMPTY = "wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_sb_remaining_w63.txt"

S17_IN95 = (
    "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s17_in95_100.txt",
    "dc61642ab3826db08bbfe4e763832eff7cc0c999f93846528a3e074862605986",
)
S17_GE100 = (
    "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s17_ge100.txt",
    "563981f151b39b70ef0484d30436ac6ff7d1cc083e6ba0a7b5829ec045b481d9",
)
S17_TSV = (
    "wave67/provenance-w64/selected/wave_64/w64_s4/s17_in95_100_sb_w64.tsv",
    "f0fcd20667cf9ce3860e7fa59dbbe25c1781e94f5d0f56f3dd5c0150a0b0bdfc",
)
S17_AUDIT_W69 = "wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s17_191_audit_summary.tsv"

S19_W62_IN95 = (
    "wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100.txt",
    "668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8",
)
S19_W62_TSV = (
    "wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100_sb_w62.tsv",
    "0de3212e6db150ad1d5ce0c306a00501c68196100bd8deef5c83454aaa65e5af",
)
S19_W64_IN95 = (
    "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s19_in95_100.txt",
    "89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d",
)
S19_W64_GE100 = (
    "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s19_ge100.txt",
    "813b616714d23d41a3dd6e7c70009293c528183eef86df233dcde21a38cdccf4",
)
S19_REMAINING_EMPTY = "wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_sb_remaining_w62.txt"

HISTORICAL_S18_MISSING_SHARDS = 875
HISTORICAL_S18_PUBLIC_IN95 = 187
HISTORICAL_S18_DELTA_TOTAL = 688
D1_CUTOFF = 5_000_000


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def verify_pin_lf(base: Path, rel: str, expected_sha256: str) -> bytes:
    fp = base.joinpath(*rel.split("/"))
    require(fp.is_file(), f"MISSING_FILE: {rel}")
    raw = fp.read_bytes()
    require(raw.count(b"\r\n") == 0, f"CRLF_FOUND: {rel}")
    actual = hashlib.sha256(raw).hexdigest()
    require(actual == expected_sha256, f"PIN_MISMATCH: {rel} actual={actual} expected={expected_sha256}")
    return raw


def parse_int_queue(raw: bytes, label: str) -> List[int]:
    vals = [int(x) for x in raw.decode("utf-8").split()]
    require(len(vals) == len(set(vals)), f"DUPLICATE_IDS_IN_QUEUE: {label}")
    require(vals == sorted(vals), f"UNSORTED_QUEUE: {label}")
    return vals


def parse_stage_b_tsv(raw: bytes, expected_rows: int, label: str) -> Tuple[List[List[str]], Fraction, int]:
    lines = raw.decode("utf-8").splitlines()
    require(len(lines) == expected_rows + 1, f"ROW_COUNT_MISMATCH: {label} got={len(lines)-1} exp={expected_rows}")
    require(lines[0] == STAGE_B_HEADER, f"HEADER_MISMATCH: {label}")
    rows: List[List[str]] = []
    worst_qtot = Fraction(0)
    worst_l = 0
    seen_l: Set[int] = set()
    for idx, line in enumerate(lines[1:]):
        cols = line.split("\t")
        require(len(cols) == 10, f"COL_WIDTH_MISMATCH: {label} row={idx} cols={len(cols)}")
        l_val = int(cols[0])
        bits = int(cols[1])
        nz = int(cols[2])
        tcap = int(cols[3])
        q_s = Fraction(cols[4])
        q_r = Fraction(cols[5])
        q_tot = Fraction(cols[6])
        closed = cols[7]
        g_val = int(cols[9], 16)
        require(l_val not in seen_l, f"DUPLICATE_L: {label} L={l_val}")
        seen_l.add(l_val)
        require(g_val >= 1 and g_val.bit_length() == bits, f"G_BITS_FAIL: {label} L={l_val}")
        require(0 <= nz <= tcap, f"NZ_TCAP_FAIL: {label} L={l_val}")
        require(q_s >= 0 and q_r >= 0 and q_s + q_r == q_tot, f"CHARGE_SUM_FAIL: {label} L={l_val}")
        require(q_tot < 1 and closed == "1", f"CLOSURE_FAIL: {label} L={l_val}")
        if q_tot > worst_qtot:
            worst_qtot = q_tot
            worst_l = l_val
        rows.append(cols)
    return rows, worst_qtot, worst_l


def divisors(n: int) -> List[int]:
    out: List[int] = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
    out.sort()
    return out


def is_prime_trial(n: int) -> bool:
    if n < 2:
        return False
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def verify_d1_arithmetic(base: Path) -> Dict[str, Any]:
    t0 = time.monotonic()
    raw_by_name: Dict[str, bytes] = {}
    keys = ("corrected", "old", "raw", "known", "checker")
    for key, (rel, exp) in zip(keys, D1_PINS):
        raw_by_name[key] = verify_pin_lf(base, rel, exp)

    corr = list(csv.DictReader(raw_by_name["corrected"].decode("utf-8").splitlines(), delimiter="\t"))
    old = list(csv.DictReader(raw_by_name["old"].decode("utf-8").splitlines(), delimiter="\t"))
    raw = list(csv.DictReader(raw_by_name["raw"].decode("utf-8").splitlines(), delimiter="\t"))
    known = list(csv.DictReader(raw_by_name["known"].decode("utf-8").splitlines(), delimiter="\t"))

    corr_ids = {r["L"] for r in corr}
    require(len(corr) == len(corr_ids) == 250, "D1_CORR_ROW_COUNT_FAIL")
    for name, table in (("old", old), ("raw", raw), ("known", known)):
        require(len(table) == 250 and {r["L"] for r in table} == corr_ids, f"D1_TABLE_SYNC_FAIL: {name}")

    old_map = {r["L"]: r for r in old}
    raw_map = {r["L"]: r for r in raw}
    known_map = {r["L"]: r for r in known}
    prime_cache: Dict[int, bool] = {}
    n_eq = 0
    n_gt = 0
    n_fixed = 0
    n_div = 0
    worst_total = Fraction(0)
    worst_l = 0
    witness_sumfree = ""

    for r in corr:
        l_str = r["L"]
        l_val = int(l_str)
        g_free = int(r["G_L_free"])
        facs = [] if g_free == 1 else [int(p) for p in r["gt1_factors"].split("*")]
        require(len(facs) == len(set(facs)) == int(r["gt1_prime_count"]), f"D1_FAC_COUNT: {l_val}")
        require(prod(facs) == g_free, f"D1_FAC_PROD: {l_val}")
        if g_free == 1:
            n_eq += 1
            require(r["status"] == "FREE_EQ_1", f"D1_STATUS: {l_val}")
        else:
            n_gt += 1
            require(r["status"] == "FREE_GT_1", f"D1_STATUS: {l_val}")
        charge = Fraction(0)
        for p in facs:
            if p not in prime_cache:
                require(p > D1_CUTOFF and is_prime_trial(p), f"D1_PRIME_FAIL: {p}")
                prime_cache[p] = True
            ds = divisors(gcd(l_val, p - 1))
            n_div += len(ds)
            es = [e for e in ds if pow(2, e, p) == 1 and pow(3, e, p) == 1]
            require(bool(es), f"D1_NON_PERIOD: p={p} L={l_val}")
            charge += Fraction(1, min(es))
        ks = Fraction(int(r["known_sum_ceil"]) - int(r["saving"]), 10**12)
        total = ks + charge
        require(ks == Fraction(r["ksum_exact"]), f"D1_KSUM_FAIL: {l_val}")
        require(charge == Fraction(r["free_sum_frac"]), f"D1_CHARGE_FAIL: {l_val}")
        require(total == Fraction(r["full_bound_frac"]) and total < 1, f"D1_TOTAL_FAIL: {l_val}")
        require(1 - total == Fraction(r["margin_frac"]), f"D1_MARGIN_FAIL: {l_val}")
        require(all(r[k] == raw_map[l_str][k] for k in raw_map[l_str]), f"D1_RAW_DIFF: {l_val}")
        require(all(r[k] == known_map[l_str][k] for k in ("L", "known_sum_ceil", "saving")), f"D1_KNOWN_DIFF: {l_val}")
        if Fraction(old_map[l_str]["free_sum_frac"]) != charge:
            n_fixed += 1
        if l_val == 2430234:
            witness_sumfree = str(charge)
        if total > worst_total:
            worst_total = total
            worst_l = l_val

    return {
        "pins_passed": len(D1_PINS),
        "rows": 250,
        "eq1": n_eq,
        "gt1": n_gt,
        "fixed_vs_old_1_over_p": n_fixed,
        "unique_residual_primes": len(prime_cache),
        "divisors_checked": n_div,
        "witness_2430234_sumfree": witness_sumfree,
        "worst_total": str(worst_total),
        "worst_L": worst_l,
        "elapsed_s": round(time.monotonic() - t0, 3),
    }


def verify_s18(base: Path) -> Dict[str, Any]:
    t0 = time.monotonic()
    target = parse_int_queue(verify_pin_lf(base, *S18_TARGET), "s18_in95_100")
    ge100 = parse_int_queue(verify_pin_lf(base, *S18_GE100), "s18_ge100")
    ref_rows, ref_worst, ref_worst_l = parse_stage_b_tsv(verify_pin_lf(base, *S18_REF), 187, "s18_ref")
    require(len(target) == 187 and [int(r[0]) for r in ref_rows] == target, "S18_REF_TARGET_MISMATCH")

    union_rows: List[List[str]] = []
    slice_counts: List[int] = []
    for rel, exp, n_exp in S18_SLICES:
        rows, _, _ = parse_stage_b_tsv(verify_pin_lf(base, rel, exp), n_exp, rel)
        union_rows.extend(rows)
        slice_counts.append(len(rows))
    require(len(union_rows) == 187, "S18_UNION_LEN_FAIL")
    require([int(r[0]) for r in union_rows] == target, "S18_UNION_ORDER_FAIL")

    matched_fields = 0
    for i in range(187):
        for c in DET_COLS:
            require(union_rows[i][c] == ref_rows[i][c], f"S18_FIELD_MISMATCH row={i} col={c}")
            matched_fields += 1

    delta10_rows, d10_worst, d10_worst_l = parse_stage_b_tsv(verify_pin_lf(base, *S18_DELTA10), 10, "s18_delta10")
    delta10_ids = [int(r[0]) for r in delta10_rows]
    target_set = set(target)
    ge100_set = set(ge100)
    delta10_set = set(delta10_ids)
    require(len(target_set & ge100_set) == 0, "S18_IN95_GE100_OVERLAP")
    require(len(delta10_set & target_set) == 0, "S18_DELTA10_IN95_OVERLAP")
    require(len(delta10_set & ge100_set) == 0, "S18_DELTA10_GE100_OVERLAP")

    w70_crlf = base.joinpath(*S18_W70_CRLF.split("/")).read_bytes().count(b"\r\n")
    rem_bytes = base.joinpath(*S18_REMAINING_EMPTY.split("/")).read_bytes()
    require(len(rem_bytes) == 0, "S18_REMAINING_NONEMPTY_UNEXPECTED")

    residual_unreplayed = HISTORICAL_S18_DELTA_TOTAL - len(delta10_ids)
    require(HISTORICAL_S18_PUBLIC_IN95 + HISTORICAL_S18_DELTA_TOTAL == HISTORICAL_S18_MISSING_SHARDS, "S18_MATH_FAIL")
    return {
        "slice_counts": slice_counts,
        "public_in95_rows": len(union_rows),
        "public_det_fields_matched": matched_fields,
        "public_worst_qTot": str(ref_worst),
        "public_worst_L": ref_worst_l,
        "delta10_rows": len(delta10_ids),
        "delta10_range": [min(delta10_ids), max(delta10_ids)],
        "delta10_worst_qTot": str(d10_worst),
        "delta10_worst_L": d10_worst_l,
        "ge100_rows": len(ge100),
        "w70_superseded_crlf_count": w70_crlf,
        "s18_sb_remaining_w63_bytes": len(rem_bytes),
        "historical_missing_shards": HISTORICAL_S18_MISSING_SHARDS,
        "historical_delta_total": HISTORICAL_S18_DELTA_TOTAL,
        "historical_delta_unreplayed": residual_unreplayed,
        "elapsed_s": round(time.monotonic() - t0, 3),
    }


def verify_s17(base: Path) -> Dict[str, Any]:
    in95 = parse_int_queue(verify_pin_lf(base, *S17_IN95), "s17_in95_100")
    ge100 = parse_int_queue(verify_pin_lf(base, *S17_GE100), "s17_ge100")
    require(len(set(in95) & set(ge100)) == 0, "S17_OVERLAP")
    rows, worst_q, worst_l = parse_stage_b_tsv(verify_pin_lf(base, *S17_TSV), 191, "s17_tsv")
    require([int(r[0]) for r in rows] == in95, "S17_ORDER_MISMATCH")

    audit_raw = base.joinpath(*S17_AUDIT_W69.split("/")).read_bytes()
    audit_crlf = audit_raw.count(b"\r\n")
    audit_rows = list(csv.DictReader(audit_raw.decode("utf-8").splitlines(), delimiter="\t"))
    status_counts: Dict[str, int] = {}
    for r in audit_rows:
        st = r["status"]
        status_counts[st] = status_counts.get(st, 0) + 1
    return {
        "in95_rows": len(in95),
        "ge100_rows": len(ge100),
        "worst_qTot": str(worst_q),
        "worst_L": worst_l,
        "w69_audit_rows": len(audit_rows),
        "w69_audit_crlf_count": audit_crlf,
        "w69_audit_status_counts": status_counts,
    }


def verify_s19(base: Path) -> Dict[str, Any]:
    w62_in95 = parse_int_queue(verify_pin_lf(base, *S19_W62_IN95), "s19_w62_in95")
    w64_in95 = parse_int_queue(verify_pin_lf(base, *S19_W64_IN95), "s19_w64_in95")
    w64_ge100 = parse_int_queue(verify_pin_lf(base, *S19_W64_GE100), "s19_w64_ge100")
    require(set(w62_in95).issubset(set(w64_in95)), "S19_W62_NOT_SUBSET_OF_W64")
    require(len(set(w64_in95) & set(w64_ge100)) == 0, "S19_W64_OVERLAP")
    rows, worst_q, worst_l = parse_stage_b_tsv(verify_pin_lf(base, *S19_W62_TSV), 106, "s19_w62_tsv")
    require([int(r[0]) for r in rows] == w62_in95, "S19_W62_ORDER_MISMATCH")
    missing_from_w62 = sorted(set(w64_in95) - set(w62_in95))
    rem_bytes = base.joinpath(*S19_REMAINING_EMPTY.split("/")).read_bytes()
    require(len(rem_bytes) == 0, "S19_REMAINING_NONEMPTY_UNEXPECTED")
    return {
        "w62_in95_rows": len(w62_in95),
        "w64_in95_rows": len(w64_in95),
        "missing_from_w62_count": len(missing_from_w62),
        "missing_from_w62_range": [missing_from_w62[0], missing_from_w62[-1]] if missing_from_w62 else [],
        "ge100_rows": len(w64_ge100),
        "w62_worst_qTot": str(worst_q),
        "w62_worst_L": worst_l,
        "s19_sb_remaining_w62_bytes": len(rem_bytes),
    }


def run_d1_gmp_subprocess(base: Path, workers: int) -> Dict[str, Any]:
    t0 = time.monotonic()
    cmd = [
        sys.executable, "-B", "-O",
        str(base.joinpath("wave70", "review", "d1", "independent_d1_full.py")),
        "--corrected", str(base.joinpath(*D1_PINS[0][0].split("/"))),
        "--old", str(base.joinpath(*D1_PINS[1][0].split("/"))),
        "--raw", str(base.joinpath(*D1_PINS[2][0].split("/"))),
        "--known", str(base.joinpath(*D1_PINS[3][0].split("/"))),
        "--workers", str(workers),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    require(proc.returncode == 0, f"D1_GMP_FAILED rc={proc.returncode} stderr={proc.stderr[-400:]}")
    require("complete 186 64" in proc.stdout, "D1_GMP_SUMMARY_MISSING")
    return {"status": "PASS", "elapsed_s": round(time.monotonic() - t0, 2), "tail": proc.stdout.splitlines()[-1]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-dir", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w76"))
    ap.add_argument("--run-d1-gmp", action="store_true", help="Also run full 250/250 GMP replay (~85s)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--json", action="store_true", help="Emit JSON report")
    args = ap.parse_args()

    t_start = time.monotonic()
    base = Path(args.repo_dir).resolve().joinpath(BASE_REL)
    require(base.is_dir(), f"BASE_DIR_MISSING: {base}")

    for rel, exp in PRIMALITY_PINS:
        verify_pin_lf(base, rel, exp)
    d1_arith = verify_d1_arithmetic(base)
    s18_info = verify_s18(base)
    s17_info = verify_s17(base)
    s19_info = verify_s19(base)
    d1_gmp: Dict[str, Any] = {"status": "NOT_RUN_THIS_INVOCATION"}
    if args.run_d1_gmp:
        d1_gmp = run_d1_gmp_subprocess(base, args.workers)

    report = {
        "repo_dir": str(Path(args.repo_dir).resolve()),
        "primality_pins_passed": len(PRIMALITY_PINS),
        "live_replayed": {
            "d1_exact_arithmetic": d1_arith,
            "d1_full_gmp": d1_gmp,
        },
        "supplied_certificate_and_queue_accounting": {
            "s18": s18_info,
            "s17": s17_info,
            "s19": s19_info,
        },
        "still_open_for_issue_3": {
            "s18_historical_delta_unreplayed": s18_info["historical_delta_unreplayed"],
            "s18_ge100_unreplayed": s18_info["ge100_rows"],
            "s17_ge100_unreplayed": s17_info["ge100_rows"],
            "s19_in95_missing_from_w62": s19_info["missing_from_w62_count"],
            "s19_ge100_unreplayed": s19_info["ge100_rows"],
            "inherited_known_savings_pin_only": True,
        },
        "total_elapsed_s": round(time.monotonic() - t_start, 3),
        "verdict": "STRUCTURAL_AUDIT_PASS__ISSUE_3_STILL_OPEN",
    }

    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(f"OK PRIMALITY_PINS: {len(PRIMALITY_PINS)}/{len(PRIMALITY_PINS)} SHA-256 & CRLF=0 (pin only)")
        print(
            f"OK [LIVE_REPLAYED] D1_ARITHMETIC: {d1_arith['rows']}/250 "
            f"({d1_arith['eq1']} EQ1, {d1_arith['gt1']} GT1, {d1_arith['fixed_vs_old_1_over_p']} fixed, "
            f"{d1_arith['unique_residual_primes']} primes, {d1_arith['divisors_checked']} divisors, "
            f"worst={d1_arith['worst_total']}@L={d1_arith['worst_L']}, {d1_arith['elapsed_s']}s)"
        )
        print(f"OK [LIVE_REPLAYED] D1_FULL_GMP: {d1_gmp['status']}")
        print(
            f"OK S18_UNION: slices={s18_info['slice_counts']} total={s18_info['public_in95_rows']}/187 "
            f"fields={s18_info['public_det_fields_matched']}/1683 worst={s18_info['public_worst_qTot']}@L={s18_info['public_worst_L']} "
            f"| delta10={s18_info['delta10_rows']} range={s18_info['delta10_range']} "
            f"| remaining_w63_bytes={s18_info['s18_sb_remaining_w63_bytes']} "
            f"| w70_crlf={s18_info['w70_superseded_crlf_count']}"
        )
        print(
            f"OK S17_LEDGER: in95={s17_info['in95_rows']} ge100={s17_info['ge100_rows']} "
            f"worst={s17_info['worst_qTot']}@L={s17_info['worst_L']} "
            f"| w69_audit={s17_info['w69_audit_rows']} crlf={s17_info['w69_audit_crlf_count']} "
            f"statuses={s17_info['w69_audit_status_counts']}"
        )
        print(
            f"OK S19_LEDGER: w62_in95={s19_info['w62_in95_rows']} w64_in95={s19_info['w64_in95_rows']} "
            f"missing_in_w62={s19_info['missing_from_w62_count']} range={s19_info['missing_from_w62_range']} "
            f"ge100={s19_info['ge100_rows']} | remaining_w62_bytes={s19_info['s19_sb_remaining_w62_bytes']}"
        )
        print(
            f"OPEN [STILL_OPEN_FOR_ISSUE_3]: S18_delta_unreplayed={s18_info['historical_delta_unreplayed']} "
            f"(of {s18_info['historical_delta_total']}; {s18_info['historical_missing_shards']} total missing shards), "
            f"S18_ge100={s18_info['ge100_rows']}, S17_ge100={s17_info['ge100_rows']}, "
            f"S19_in95_gap={s19_info['missing_from_w62_count']}, S19_ge100={s19_info['ge100_rows']}"
        )
        print(f"PASS: W76_T08_ISSUE3_PROVENANCE_AUDIT ({report['total_elapsed_s']}s) -> ISSUE_3_STILL_OPEN")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
