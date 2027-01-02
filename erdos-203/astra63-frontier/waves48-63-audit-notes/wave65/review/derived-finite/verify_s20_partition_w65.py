#!/usr/bin/env python3
"""Wave65 S20 ID/ledger partition check, conditional on Wave64 input files."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_ids(path):
    data = list(map(int, path.read_text(encoding="ascii").splitlines()))
    require(len(data) == len(set(data)), f"duplicate ID: {path.name}")
    return data


def load_rows(path):
    with path.open(encoding="ascii", newline="") as fp:
        rows = list(csv.DictReader(fp, delimiter="\t"))
    require(all(None not in row and all(v is not None for v in row.values()) for row in rows),
            f"malformed row: {path.name}")
    ids = [int(r["L"]) for r in rows]
    require(len(ids) == len(set(ids)), f"duplicate ID: {path.name}")
    return rows, ids


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("wave64_s20", type=Path)
    ap.add_argument("wave65_tsv", type=Path)
    args = ap.parse_args()
    root = args.wave64_s20
    queue = load_ids(root / "s20_sb_queue.txt")
    remaining = load_ids(root / "s20_sb_remaining_w64.txt")
    old, old_ids = load_rows(root / "s20_sb_w64_closed.tsv")
    new, new_ids = load_rows(args.wave65_tsv)
    ge = set(load_ids(root / "s20_ge100.txt"))
    in95 = set(load_ids(root / "s20_in95_100.txt"))
    require(len(queue) == 6376 and queue == old_ids + remaining, "old queue partition mismatch")
    require(len(old_ids) == 200 and len(remaining) == 6176, "old ledger cardinality mismatch")
    require(len(new_ids) == 100 and new_ids == remaining[:100], "new batch not remaining prefix")
    require(not ge & in95 and not set(queue) & (ge | in95), "S20 class overlap")
    require(len(ge) == 181 and len(in95) == 194, "class counts mismatch")
    require(all(11000000 < L <= 11333333 for L in queue + list(ge | in95)), "out-of-range ID")
    for r in new:
        qS, qR, qTot = (Fraction(r[x]) for x in ("qS", "qR", "qTot"))
        require(qS >= 0 and qR >= 0 and qS + qR == qTot < 1, f"bound mismatch L={r['L']}")
        require(r["closed"] == "1" and int(r["G_hex"], 16).bit_length() == int(r["bits"])
                and 0 <= int(r["nz"]) <= int(r["tcap"]), f"structural inconsistency L={r['L']}")
    r = max(new, key=lambda row: Fraction(row["qTot"]))
    print(f"PASS 100/100 new stored-row and partition checks; worst L={r['L']} qTot={r['qTot']}")
    print(f"closed inherited Stage A+C0 + old/new Stage B: {304490+22092+len(old_ids)+len(new_ids)}")
    print("Stage B remaining:", len(remaining) - len(new_ids))
    print("all S20 unresolved:", len(remaining) - len(new_ids) + len(ge) + len(in95))


if __name__ == "__main__":
    main()
