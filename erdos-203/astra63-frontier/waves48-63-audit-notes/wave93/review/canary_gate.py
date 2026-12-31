#!/usr/bin/env python3
"""W92 eight-proof canary only. Requires completed fresh W92 REPLAY.md upstream.

Usage: python3 -B canary_gate.py PATH_TO_WAVES REGENERATED_CENSUS [--self-test]
This does not recompute GCDs, attest their freshness, or certify a new cohort.
It verifies pinned peer.py and stored folded/batch tables against the regenerated
census and eight endpoint proofs. It never modifies the repository.
"""
import argparse
import copy
import hashlib
import json
import pathlib
import subprocess
import sys
import tempfile

IDS = [10701600,10920000,10299960,10225800,10322400,10474200,10867500,10909800]
PEER_SHA = "c66ba42827cff94a9639f94f59d0a6f58cfb90ca97bbfeaaab410c91c3bed56c"
GCD_SHA = "631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9"
DIRECTION_SHA = "7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96"
CENSUS_SHA = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
REJECTIONS = ["normal","selected_primes","bound","margin","tail","c","first",
              "residual_hex","known","L","passed"]
SUMMARY = "PASS 8 known 768 residual 6 bins 6 worst 209171/234600 10322400"

def check(condition, message):
    if not condition:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def run_gate(review, census, expected_direction_sha):
    direction = review / "direction.json"
    check(sha(direction) == expected_direction_sha, "direction checksum mismatch")
    check(sha(review/"peer.py") == PEER_SHA, "unexpected peer code")
    check(sha(census) == CENSUS_SHA, "unexpected regenerated census")
    fold = (review/"fold.tsv").read_bytes()
    check(fold == (review/"batch.tsv").read_bytes(), "fold/batch mismatch")
    check(hashlib.sha256(fold).hexdigest() == GCD_SHA, "unexpected GCD table")
    result = subprocess.run(
        [sys.executable, "-IBO", str(review/"peer.py"), str(census), str(direction)],
        capture_output=True, text=True, timeout=60)
    check(result.returncode == 0 and not result.stderr,
          "peer arithmetic rejected direction: " + result.stderr.strip().splitlines()[-1]
          if result.stderr.strip() else "peer returned nonzero")
    rows = json.loads(direction.read_text())["rows"]
    check([r["L"] for r in rows] == IDS, "unexpected ordered eight IDs")
    check(all(r["passed"] is True for r in rows), "unexpected proof status")
    expected_fold = "".join(f"{r['L']}\t{int(r['gcd_hex'],16):x}\n"
                           for r in sorted(rows,key=lambda r:r["L"])).encode()
    check(expected_fold == fold, "proof GCD mismatch")
    lines = result.stdout.splitlines()
    check(len(lines) == 8+1+len(REJECTIONS), "unexpected peer output length")
    check([int(line.split()[0]) for line in lines[:8]] == IDS, "peer output IDs mismatch")
    check(lines[8] == SUMMARY, "unexpected arithmetic summary")
    check(lines[9:] == ["REJECT "+key for key in REJECTIONS],
          "peer negative controls incomplete")
    return SUMMARY

def self_test(review,census):
    obj = json.loads((review/"direction.json").read_text())
    mutations = {
        "residual": lambda d: d["rows"][0].update(residual_hex="0x1"),
        "endpoint": lambda d: d["rows"][0].update(bound="1", margin="0"),
        "IDs": lambda d: d["rows"][0].update(L=10920000),
        "status": lambda d: d["rows"][0].update(passed=False),
    }
    with tempfile.TemporaryDirectory(prefix="w92-canary-") as tmp:
        work = pathlib.Path(tmp)
        for name in ("peer.py","fold.tsv","batch.tsv"):
            (work/name).write_bytes((review/name).read_bytes())
        for label, mutate in mutations.items():
            modified = copy.deepcopy(obj)
            mutate(modified)
            direction = work/"direction.json"
            direction.write_text(json.dumps(modified))
            # Simulate a legitimately refreshed direction checksum: no stale-hash
            # rejection should mask the arithmetic failure.
            new_sha = sha(direction)
            try:
                run_gate(work,census,new_sha)
            except ValueError as exc:
                check(str(exc).startswith("peer arithmetic rejected direction:"),
                      f"{label} did not reach peer arithmetic: {exc}")
                print(f"REJECT updated-hash {label}: {exc}")
            else:
                raise ValueError(f"{label} mutation accepted")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("waves",type=pathlib.Path)
    parser.add_argument("census",type=pathlib.Path)
    parser.add_argument("--self-test",action="store_true")
    args = parser.parse_args()
    review = args.waves.resolve()/"wave92/review"
    census = args.census.resolve()
    manifest = dict((name,digest) for digest,name in
                    (line.split() for line in (review/"SHA256SUMS.txt").read_text().splitlines()))
    check(manifest["direction.json"] == DIRECTION_SHA, "unexpected pinned direction hash")
    print(run_gate(review,census,DIRECTION_SHA))
    if args.self_test:
        self_test(review,census)
    print("SCOPED PASS W92 eight-proof canary; fresh upstream REPLAY.md required, not attested here.")

if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, TypeError, IndexError, subprocess.TimeoutExpired) as exc:
        print("FAIL:",exc,file=sys.stderr)
        sys.exit(1)
