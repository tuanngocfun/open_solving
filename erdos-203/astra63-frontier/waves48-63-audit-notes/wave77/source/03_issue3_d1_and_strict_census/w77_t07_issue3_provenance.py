#!/usr/bin/env python3
"""Wave 77 Track 7: Issue #3 Public Provenance Audit & 3 Direct Public Samples.

Fail-closed, AST 0/0/0 compliant (0 float literals, 0 assert, 0 ast.Div).
Honors ERDOS_REPO_DIR (or --repo-dir). Does NOT access, reconstruct, or
publish any private W62 688 queue. Keeps ISSUE_3 = OPEN.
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
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

BASE_REL = Path("erdos-203").joinpath("astra63-frontier", "waves48-63-audit-notes")
STAGE_B_HEADER = "L\tbits\tnz\ttcap\tqS\tqR\tqTot\tclosed\tdt_s\tG_hex"
DET_COLS = (0, 1, 2, 3, 4, 5, 6, 7, 9)

HISTORICAL_S18_MISSING_SHARDS = 875
HISTORICAL_S18_PUBLIC_IN95 = 187
HISTORICAL_S18_DELTA_TOTAL = 688

EXPECTED_DIRECT_SAMPLE_LINES: Tuple[str, ...] = (
    "S17 10000800 full GCD and direct joint orders PASS exact qS 2413867/2500200 exact qR 1/2000160 historical qR 17599/10000800 qTot 3218491/3333600 strict margin 115109/3333600 bins 144",
    "S18 10547460 full GCD and direct joint orders PASS exact qS 527041/527373 exact qR 0 historical qR 0 qTot 527041/527373 strict margin 332/527373 bins 144",
    "S19 10843560 full GCD and direct joint orders PASS exact qS 5417471/5421780 exact qR 0 historical qR 0 qTot 5417471/5421780 strict margin 4309/5421780 bins 192",
    "PASS 3/3 public samples, distinct divisor bins 420",
)

# (relative_path_under_BASE_REL, expected_bytes, expected_crlf, expected_sha256)
ARTIFACT_PINS: Dict[str, Tuple[str, int, int, str]] = {
    "s17_in95": (
        "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s17_in95_100.txt",
        1719, 0, "dc61642ab3826db08bbfe4e763832eff7cc0c999f93846528a3e074862605986",
    ),
    "s17_ge100": (
        "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s17_ge100.txt",
        1647, 0, "563981f151b39b70ef0484d30436ac6ff7d1cc083e6ba0a7b5829ec045b481d9",
    ),
    "s17_tsv": (
        "wave67/provenance-w64/selected/wave_64/w64_s4/s17_in95_100_sb_w64.tsv",
        51910, 0, "f0fcd20667cf9ce3860e7fa59dbbe25c1781e94f5d0f56f3dd5c0150a0b0bdfc",
    ),
    "s17_w69_audit": (
        "wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s17_191_audit_summary.tsv",
        13675, 192, "ebc6040255376b9ef4de4e3ff92356e899bf74650d53b03c046c6ef3e97f8e32",
    ),
    "s18_in95": (
        "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s18_in95_100.txt",
        1683, 0, "5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb",
    ),
    "s18_ge100": (
        "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s18_ge100.txt",
        1638, 0, "05d7ae8c06f9a3182de200fefe4ff7453d178b955580c5bff7e32e108f4d59eb",
    ),
    "s18_ref": (
        "wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_in95_100_sb_w63.tsv",
        51615, 0, "3413714d49bfa8d55967c305f835a6d6f9437b00c7b9c796b1f06acf2b1da610",
    ),
    "s18_slice_0_10": (
        "wave66/source/02_issue3_replay_and_s18/s18_regen_in95_10.tsv",
        2614, 0, "55934b36fd007fb7e6e756fd7b4af648f0129e5d1e443a053db36f0535bd1ad0",
    ),
    "s18_slice_10_20": (
        "wave68/source/05_track_b_w64_provenance_and_s18_regen/s18_regen_in95_10_20_w68.tsv",
        2708, 0, "363af894ef14fdd795e4ccddd9fdf53d3ce8323a905a78b8089945f8e7d66b2c",
    ),
    "s18_slice_20_60": (
        "wave69/source/04_track_b_s17_191_audit_and_s18_batch40/s18_regen_in95_20_60_w69.tsv",
        11482, 0, "424cacf5f03f196bf58ff13768c3461eb2d0c4eeb003f8e963c6e479aeb279e5",
    ),
    "s18_slice_60_187": (
        "wave71/source/04_s18_fresh_replay_and_union/s18_fresh_in95_60_187_w71.tsv",
        34943, 0, "6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62",
    ),
    "s18_delta10": (
        "wave66/source/02_issue3_replay_and_s18/s18_regen_w63delta_10.tsv",
        1826, 0, "25a1c38063a5b5c00ec07f387ef2deedb2896b8bcf171d2ec23f2b04399459d7",
    ),
    "s18_w70_superseded": (
        "wave70/source/04_track_b_s18_complete_public_in95_and_gmp_stage_b/s18_regen_in95_60_187_w70.tsv",
        35071, 128, "b61b47f243229543f64f67edb1cba6eae6c14b012c5eebe5250ac2b583a9c9d6",
    ),
    "s18_remaining_empty": (
        "wave67/provenance-w64/selected/wave_63/w63_s5_S18/s18_sb_remaining_w63.txt",
        0, 0, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    ),
    "s19_w62_in95": (
        "wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100.txt",
        954, 0, "668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8",
    ),
    "s19_w62_tsv": (
        "wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100_sb_w62.tsv",
        29179, 0, "0de3212e6db150ad1d5ce0c306a00501c68196100bd8deef5c83454aaa65e5af",
    ),
    "s19_w64_in95": (
        "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s19_in95_100.txt",
        1719, 0, "89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d",
    ),
    "s19_w64_ge100": (
        "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs/s19_ge100.txt",
        1728, 0, "813b616714d23d41a3dd6e7c70009293c528183eef86df233dcde21a38cdccf4",
    ),
    "s19_remaining_empty": (
        "wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_sb_remaining_w62.txt",
        0, 0, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    ),
    "w76_direct_samples_script": (
        "wave76/review/issue3/check_public_direct_samples.py",
        3903, 0, "38c2c505d4d55019bf6d3becc03b73d9b7b1424ebf1b46ad672e4708626045e6",
    ),
    "w76_s17_summary_script": (
        "wave76/review/issue3/check_public_s17_summary.py",
        1818, 0, "b4f22859342e67e81f1f3b224359e2603d886d93b7c9062dabefb9e80fdcc8cb",
    ),
    "w76_review_md": (
        "wave76/review/issue3/REVIEW.md",
        7917, 0, "949ad880b5d0d1b344bd87b0656b442d72b0e3d4045840d607888f8b6a7f3fbd",
    ),
}

S18_SLICE_SPECS: Tuple[Tuple[str, int], ...] = (
    ("s18_slice_0_10", 10),
    ("s18_slice_10_20", 10),
    ("s18_slice_20_60", 40),
    ("s18_slice_60_187", 127),
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def verify_artifact(base: Path, key: str) -> bytes:
    rel, exp_bytes, exp_crlf, exp_sha = ARTIFACT_PINS[key]
    fp = base.joinpath(*rel.split("/"))
    require(fp.is_file(), f"MISSING_FILE: {rel}")
    raw = fp.read_bytes()
    require(len(raw) == exp_bytes, f"BYTE_LEN_MISMATCH: {key} got={len(raw)} exp={exp_bytes}")
    crlf = raw.count(b"\r\n")
    require(crlf == exp_crlf, f"CRLF_MISMATCH: {key} got={crlf} exp={exp_crlf}")
    sha = hashlib.sha256(raw).hexdigest()
    require(sha == exp_sha, f"SHA256_MISMATCH: {key} got={sha} exp={exp_sha}")
    return raw


def parse_int_queue(raw: bytes, label: str) -> List[int]:
    vals = [int(x) for x in raw.decode("utf-8").split()]
    require(len(vals) == len(set(vals)), f"DUPLICATE_IDS: {label}")
    require(vals == sorted(vals), f"UNSORTED_QUEUE: {label}")
    return vals


def parse_stage_b_tsv(raw: bytes, expected_rows: int, label: str) -> Tuple[List[List[str]], Fraction, int]:
    lines = raw.decode("utf-8").splitlines()
    require(len(lines) == expected_rows + 1, f"ROW_COUNT_MISMATCH: {label} got={len(lines) - 1} exp={expected_rows}")
    require(lines[0] == STAGE_B_HEADER, f"HEADER_MISMATCH: {label}")
    rows: List[List[str]] = []
    worst_qtot = Fraction(0)
    worst_l = 0
    seen: Set[int] = set()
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
        require(l_val not in seen, f"DUPLICATE_L: {label} L={l_val}")
        seen.add(l_val)
        require(g_val >= 1 and g_val.bit_length() == bits, f"G_BITS_FAIL: {label} L={l_val}")
        require(0 <= nz <= tcap, f"NZ_TCAP_FAIL: {label} L={l_val}")
        require(q_s >= 0 and q_r >= 0 and q_s + q_r == q_tot, f"CHARGE_SUM_FAIL: {label} L={l_val}")
        require(q_tot < 1 and closed == "1", f"CLOSURE_FAIL: {label} L={l_val}")
        if q_tot > worst_qtot:
            worst_qtot = q_tot
            worst_l = l_val
        rows.append(cols)
    return rows, worst_qtot, worst_l


def run_script_checked(script_path: Path, base: Path) -> List[str]:
    proc = subprocess.run(
        [sys.executable, "-B", "-O", str(script_path), str(base)],
        capture_output=True,
        text=True,
        check=False,
    )
    require(proc.returncode == 0, f"SUBPROCESS_FAIL: {script_path.name} rc={proc.returncode} err={proc.stderr[-300:]}")
    return [line.strip() for line in proc.stdout.splitlines() if line.strip()]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-dir", default=os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    args = ap.parse_args()

    t0_ns = time.monotonic_ns()
    repo_dir = Path(args.repo_dir).resolve()
    base = repo_dir.joinpath(BASE_REL)
    require(base.is_dir(), f"BASE_DIR_MISSING: {base}")

    blobs: Dict[str, bytes] = {}
    for key in ARTIFACT_PINS:
        blobs[key] = verify_artifact(base, key)

    # S17 ledger & W69 audit reconciliation
    s17_in95 = parse_int_queue(blobs["s17_in95"], "s17_in95")
    s17_ge100 = parse_int_queue(blobs["s17_ge100"], "s17_ge100")
    require(len(set(s17_in95) & set(s17_ge100)) == 0, "S17_OVERLAP")
    s17_rows, s17_worst_q, s17_worst_l = parse_stage_b_tsv(blobs["s17_tsv"], 191, "s17_tsv")
    require([int(r[0]) for r in s17_rows] == s17_in95, "S17_ORDER_MISMATCH")
    s17_audit_rows = list(csv.DictReader(blobs["s17_w69_audit"].decode("utf-8").splitlines(), delimiter="\t"))
    s17_status_counts: Dict[str, int] = {}
    for row in s17_audit_rows:
        st = row["status"]
        s17_status_counts[st] = s17_status_counts.get(st, 0) + 1
    require(s17_status_counts == {"EXACT_9": 72, "STRICTLY_CONSERVATIVE": 119}, "S17_AUDIT_STATUS_MISMATCH")

    # S18 ledger & 187-row union reconciliation
    s18_in95 = parse_int_queue(blobs["s18_in95"], "s18_in95")
    s18_ge100 = parse_int_queue(blobs["s18_ge100"], "s18_ge100")
    s18_ref, s18_worst_q, s18_worst_l = parse_stage_b_tsv(blobs["s18_ref"], 187, "s18_ref")
    require(len(s18_in95) == 187 and [int(r[0]) for r in s18_ref] == s18_in95, "S18_REF_ORDER_MISMATCH")
    s18_union: List[List[str]] = []
    slice_counts: List[int] = []
    for key, exp_n in S18_SLICE_SPECS:
        part, _, _ = parse_stage_b_tsv(blobs[key], exp_n, key)
        s18_union.extend(part)
        slice_counts.append(len(part))
    require(len(s18_union) == 187 and [int(r[0]) for r in s18_union] == s18_in95, "S18_UNION_ORDER_MISMATCH")
    matched_fields = 0
    for i in range(187):
        for c in DET_COLS:
            require(s18_union[i][c] == s18_ref[i][c], f"S18_DET_FIELD_MISMATCH: row={i} col={c}")
            matched_fields += 1
    s18_d10_rows, s18_d10_worst_q, s18_d10_worst_l = parse_stage_b_tsv(blobs["s18_delta10"], 10, "s18_delta10")
    s18_d10_ids = [int(r[0]) for r in s18_d10_rows]
    require(len(set(s18_in95) & set(s18_ge100)) == 0, "S18_IN95_GE100_OVERLAP")
    require(len(set(s18_d10_ids) & set(s18_in95)) == 0, "S18_DELTA10_IN95_OVERLAP")
    require(len(set(s18_d10_ids) & set(s18_ge100)) == 0, "S18_DELTA10_GE100_OVERLAP")
    s18_delta_unreplayed = HISTORICAL_S18_DELTA_TOTAL - len(s18_d10_ids)
    require(HISTORICAL_S18_PUBLIC_IN95 + HISTORICAL_S18_DELTA_TOTAL == HISTORICAL_S18_MISSING_SHARDS, "S18_SHARD_MATH_FAIL")
    require(s18_delta_unreplayed == 678, "S18_DELTA_UNREPLAYED_MISMATCH")

    # S19 ledger (no private queue access)
    s19_w62_in95 = parse_int_queue(blobs["s19_w62_in95"], "s19_w62_in95")
    s19_w64_in95 = parse_int_queue(blobs["s19_w64_in95"], "s19_w64_in95")
    s19_ge100 = parse_int_queue(blobs["s19_w64_ge100"], "s19_ge100")
    require(set(s19_w62_in95).issubset(set(s19_w64_in95)), "S19_SUBSET_FAIL")
    require(len(set(s19_w64_in95) & set(s19_ge100)) == 0, "S19_OVERLAP")
    s19_rows, s19_worst_q, s19_worst_l = parse_stage_b_tsv(blobs["s19_w62_tsv"], 106, "s19_w62_tsv")
    require([int(r[0]) for r in s19_rows] == s19_w62_in95, "S19_ORDER_MISMATCH")
    s19_gap_ids = sorted(set(s19_w64_in95) - set(s19_w62_in95))
    require(len(s19_gap_ids) == 85, "S19_GAP_COUNT_MISMATCH")
    require([s19_gap_ids[0], s19_gap_ids[-1]] == [10668000, 10813680], "S19_GAP_RANGE_MISMATCH")

    # Live run of W76 S17 summary checker
    s17_script = base.joinpath(*ARTIFACT_PINS["w76_s17_summary_script"][0].split("/"))
    s17_lines = run_script_checked(s17_script, base)
    require(any("PASS 191/191 ordered unique rows" in ln for ln in s17_lines), "S17_SUMMARY_CHECK_FAIL")

    # Live run of 3 direct public samples (S17 L=10000800, S18 L=10547460, S19 L=10843560)
    direct_script = base.joinpath(*ARTIFACT_PINS["w76_direct_samples_script"][0].split("/"))
    direct_lines = run_script_checked(direct_script, base)
    for exp_line in EXPECTED_DIRECT_SAMPLE_LINES:
        require(exp_line in direct_lines, f"DIRECT_SAMPLE_LINE_MISSING: {exp_line}")

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    summary: Dict[str, Any] = {
        "track": "T07",
        "status": "PASS",
        "issue_3": "OPEN",
        "artifact_pins_verified": len(ARTIFACT_PINS),
        "private_w62_688_accessed": False,
        "direct_public_samples_replayed": {
            "count": 3,
            "distinct_divisor_bins": 420,
            "S17": {"L": 10000800, "exact_qS": "2413867/2500200", "exact_qR": "1/2000160", "historical_qR": "17599/10000800", "qTot": "3218491/3333600", "bins": 144},
            "S18": {"L": 10547460, "exact_qS": "527041/527373", "exact_qR": "0", "qTot": "527041/527373", "bins": 144},
            "S19": {"L": 10843560, "exact_qS": "5417471/5421780", "exact_qR": "0", "qTot": "5417471/5421780", "bins": 192},
        },
        "s17": {
            "in95_rows": len(s17_in95),
            "ge100_rows": len(s17_ge100),
            "worst_qTot": str(s17_worst_q),
            "worst_L": s17_worst_l,
            "w69_audit_status_counts": s17_status_counts,
        },
        "s18": {
            "slice_counts": slice_counts,
            "public_in95_rows": len(s18_union),
            "det_fields_matched": matched_fields,
            "public_worst_qTot": str(s18_worst_q),
            "public_worst_L": s18_worst_l,
            "delta10_rows": len(s18_d10_ids),
            "delta10_range": [min(s18_d10_ids), max(s18_d10_ids)],
            "delta10_worst_qTot": str(s18_d10_worst_q),
            "delta10_worst_L": s18_d10_worst_l,
            "ge100_rows": len(s18_ge100),
            "historical_missing_shards": HISTORICAL_S18_MISSING_SHARDS,
            "historical_delta_total": HISTORICAL_S18_DELTA_TOTAL,
            "historical_delta_unreplayed": s18_delta_unreplayed,
        },
        "s19": {
            "w62_in95_rows": len(s19_w62_in95),
            "w64_in95_rows": len(s19_w64_in95),
            "in95_gap_count": len(s19_gap_ids),
            "in95_gap_range": [s19_gap_ids[0], s19_gap_ids[-1]],
            "ge100_rows": len(s19_ge100),
            "w62_worst_qTot": str(s19_worst_q),
            "w62_worst_L": s19_worst_l,
        },
        "open_issue_3_ledger": {
            "s18_historical_delta_targets_unreplayed": s18_delta_unreplayed,
            "s18_ge100_unreplayed": len(s18_ge100),
            "s17_ge100_unreplayed": len(s17_ge100),
            "s19_in95_gap": len(s19_gap_ids),
            "s19_ge100_unreplayed": len(s19_ge100),
        },
        "elapsed_ms": elapsed_ms,
    }
    print(json.dumps(summary, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
