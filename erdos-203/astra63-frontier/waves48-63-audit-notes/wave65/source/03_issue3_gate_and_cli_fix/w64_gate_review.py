#!/usr/bin/env python3
"""Independent Wave64 input/identity gate; NOT a mathematical proof checker."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import re
import unittest

MANIFEST = "REPLAY_INPUTS_SHA256SUMS.txt"
MANIFEST_SHA256 = "5b29a38b4ffae55a4dc310a36cce9c545710dfe2173d8a89e890508e83b15b8d"
EXPECTED = frozenset(
    [f"chunk_2m_{n}_{s}.tsv" for n in (16, 17, 18) for s in ("a", "b")]
    + [f"chunk_2p5m_{n}.tsv" for n in (14, 15, 16)]
    + [f"s{n}_{s}.txt" for n in (17, 18, 19) for s in ("cnt_e", "ge100", "in95_100")]
)
ROW = re.compile(r"([0-9a-f]{64})  ([A-Za-z0-9_.-]+)  # lines=([0-9]+) bytes=([0-9]+)")

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def manifest_entries(text, expected):
    entries = {}
    for line in text.splitlines():
        m = ROW.fullmatch(line)
        require(m is not None, f"malformed manifest line: {line[:80]}")
        digest, name, lines, size = m.groups()
        require(name in expected and name not in entries, f"unexpected/duplicate: {name}")
        entries[name] = (digest, int(lines), int(size))
    require(entries.keys() == expected, "manifest file set mismatch")
    return entries

def unique_l_tsv(text):
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    require(reader.fieldnames is not None and reader.fieldnames.count("L") == 1
            and len(set(reader.fieldnames)) == len(reader.fieldnames), "missing L or duplicate field")
    ids = set()
    for row in reader:
        require(None not in row and all(v is not None for v in row.values()), "malformed row")
        x = row["L"]
        require(x.isdecimal() and int(x) > 0 and str(int(x)) == x, "invalid L")
        L = int(x)
        require(L not in ids, f"duplicate period: {L}")
        ids.add(L)
    require(bool(ids), "empty ledger")
    return ids

def verify_inputs(root):
    raw = (root / MANIFEST).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == MANIFEST_SHA256, "manifest digest mismatch")
    entries = manifest_entries(raw.decode("utf-8"), EXPECTED)
    require({p.name for p in root.iterdir()} == EXPECTED | {MANIFEST}, "input directory set mismatch")
    for name, (digest, lines, size) in entries.items():
        path = root / name
        require(path.is_file() and not path.is_symlink(), f"not regular input: {name}")
        payload = path.read_bytes()
        require(len(payload) == size and len(payload.splitlines()) == lines, f"size/line mismatch: {name}")
        require(hashlib.sha256(payload).hexdigest() == digest, f"SHA256 mismatch: {name}")
        if name.endswith(".tsv"):
            unique_l_tsv(payload.decode("utf-8"))
    return len(entries)

class GateTests(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(len(manifest_entries("0"*64+"  x.tsv  # lines=1 bytes=1", {"x.tsv"})), 1)
    def test_empty_manifest(self):
        with self.assertRaises(ValueError):
            manifest_entries("", {"x.tsv"})
    def test_malformed(self):
        for text in ("# comment", "bogus", "Z"*64+"  x.tsv  # lines=1 bytes=1", "0"*64+"  ../x.tsv  # lines=1 bytes=1"):
            with self.assertRaises(ValueError):
                manifest_entries(text, {"x.tsv"})
    def test_duplicate_manifest(self):
        row = "0"*64+"  x.tsv  # lines=1 bytes=1"
        with self.assertRaises(ValueError):
            manifest_entries(row+"\n"+row, {"x.tsv"})
    def test_extra_or_missing(self):
        row = "0"*64+"  x.tsv  # lines=1 bytes=1"
        for expected in ({"y.tsv"}, {"x.tsv", "y.tsv"}):
            with self.assertRaises(ValueError):
                manifest_entries(row, expected)
    def test_duplicate_period(self):
        with self.assertRaises(ValueError):
            unique_l_tsv("L\tq\n123\t1\n123\t2\n")
    def test_valid_ledger(self):
        self.assertEqual(unique_l_tsv("L\tq\n123\t1\n124\t2\n"), {123, 124})
    def test_noncanonical_and_empty(self):
        for text in ("L\tq\n", "L\tq\n0123\t1\n", "L\tq\n123\n", "L\tL\n123\t124\n"):
            with self.assertRaises(ValueError):
                unique_l_tsv(text)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, action="append", default=[])
    args = parser.parse_args()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(GateTests)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise SystemExit(1)
    print(f"{verify_inputs(args.inputs)} pinned inputs verified")
    for ledger in args.ledger:
        print(ledger.name, len(unique_l_tsv(ledger.read_text(encoding="utf-8"))), "unique period IDs")
