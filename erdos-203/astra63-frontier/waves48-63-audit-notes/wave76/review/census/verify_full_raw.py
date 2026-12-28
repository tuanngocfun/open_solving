#!/usr/bin/env python3
"""Check independent live C++ output against original W76 verifier and pinned W75/W74 logs."""
from pathlib import Path
from hashlib import sha256
import json
import runpy
import sys

def req(x, why):
    if not x:
        raise ValueError(why)

def main():
    if len(sys.argv) != 4:
        raise ValueError("usage: verify_full_raw.py REPO_ROOT PACKAGE_ROOT RAW_LOG")
    repo, pkg, raw = map(Path, sys.argv[1:])
    base = repo / "erdos-203/astra63-frontier/waves48-63-audit-notes"
    track = pkg / "04_issue3_and_strict_50m_census"
    current_cpp = track / "w75_mixed_pools_and_alld2.cpp"
    previous_cpp = base / "wave75/source/02_corrected_escape_and_strict_66_census/w75_mixed_pools_and_alld2.cpp"
    expected_hash = "a5f6614cb7e4f0a7b1018d266c5b4ef5026174bf06628fa1eea9ece327f544fc"
    for filename in (current_cpp, previous_cpp):
        req(sha256(filename.read_bytes()).hexdigest() == expected_hash, f"CPP checksum: {filename.name}")
    mod = runpy.run_path(str(track / "w76_t09_census_and_parser_neg.py"))
    old74 = runpy.run_path(str(base / "wave74/source/02_incidence_peeling_and_escape/verify_w74_incidence_and_escape.py"))["EXPECTED_50M"]
    old73 = json.loads((base / "wave73/review/peeling/mixed_floor_corrections.json").read_text())["primes_q"]
    raw_text = raw.read_text()
    got = mod["parse_and_verify_output"](raw_text, old74, old73)
    req(len(got) == 66, "W76 parsed row count")
    # Second implementation: directly reconstruct canonical key universe and compare
    # all ordered fields with Wave75's independent expected-table schema.
    old75 = runpy.run_path(str(base / "wave75/source/02_corrected_escape_and_strict_66_census/w75_t08_strict_census.py"))
    expected = old75["EXPECTED_66"]
    fields = old75["NUM_FIELDS"]
    records = raw_text.splitlines()
    req(records[0] == "CENSUS 3001132" and len(records) == 67, "raw count")
    keys = set()
    for line in records[1:]:
        tokens = line.split()
        req(tokens[0] == "RES", "prefix")
        pairs = [tuple(token.split("=")) for token in tokens[1:]]
        row = dict(pairs)
        req(len(pairs) == len(row) == len(fields)+3, "fields")
        key = (int(row["q"]), row["pool"], row["mode"])
        req(key not in keys and key in expected, "duplicate/unexpected key")
        keys.add(key)
        req(tuple(int(row[k]) for k in fields) == expected[key], "W75 tuple mismatch")
    req(keys == set(expected), "missing keys")
    print(f"PASS_LIVE_RAW 66/66 W76 parser values and W75 table, {66*len(fields)}/858 integer fields; raw SHA-256 {sha256(raw.read_bytes()).hexdigest()}")
    print("25/25 W74 published tuples and 12/12 W73 B/C baselines verified")
    for q in (5,7,11,13,17,19):
        old=got[(q,"ALL_D2","W73_STRONGER")]
        new=got[(q,"ALL_D2","W74_T2")]
        print(f"q={q} ALL_D2 {old['surv']} -> {new['surv']}; charge {old['ch2']} -> {new['ch2']}")
if __name__ == "__main__":
    main()
