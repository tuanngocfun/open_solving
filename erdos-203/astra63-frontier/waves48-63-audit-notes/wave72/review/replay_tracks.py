#!/usr/bin/env python3
"""Run scoped independent Wave 72 tracks; NOT a proof or release authorization."""
import argparse
import ast
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

BASE = Path("erdos-203/astra63-frontier/waves48-63-audit-notes")
TRACKS = ("census", "primality", "d1", "s18")
PINS = {
    "source/01_weighted_fiber_and_dual/w72_exact_fiber_summary.json": "b8b9b01af0028d8a1d8f2c811ea238109f30bce0f28a9f1ee471c8b02aeef802",
    "source/02_primality_7_of_7_locked/run_w72_primality_7pin_check.py": "db278eab5387c64c41e413a049abe34cc61452f62a746c7744336927e48e2ae6",
    "source/03_d1_locked_250_gmp/run_w72_d1_5pin_check.py": "94a6bb92245dbcb1f6bdacc711c015f4b3ba8cfd09fa34a5a5757f804744365a",
    "review/census/independent_census.cpp": "a9f6ec7e09710c2ad6fa72a613fb5c05c656d5306a31964251f4253611a3d057",
    "review/census/independent_aggregate.py": "de54bd7a8f28b8bf45ebb760c3963bbf2e229c60dcdd6ab1bc251795c80ccc01",
    "review/check_s18_scope.py": "1ed449bd5716a909db71a3137c4a16a0562c0cb684666d2a035f9f34087f0518",
    "review/d1/independent_arithmetic.py": "ffe0598bedfe15ebbd0d1ec2db3bfdc25160b23ae1a17e2bab829befc160c669",
}


def pinned(path, digest):
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise RuntimeError(f"PIN_MISMATCH {path}")
    return path


def source(wave, rel):
    return pinned(wave / rel, PINS[rel])


def literal_pins(path, name, expected_count, base):
    # Parse only the pinned original's literal data; do not import a checker
    # to obtain a list of files that must be verified before executing it.
    assignments = [n.value for n in ast.parse(path.read_text()).body
                   if isinstance(n, ast.Assign) and len(n.targets) == 1
                   and isinstance(n.targets[0], ast.Name) and n.targets[0].id == name]
    if len(assignments) != 1:
        raise RuntimeError(f"PIN_LIST_MISSING {name}")
    values = ast.literal_eval(assignments[0])
    if len(values) != expected_count or len({x[0] for x in values}) != expected_count:
        raise RuntimeError(f"PIN_LIST_LENGTH {name}")
    return [pinned(base / rel, digest) for rel, digest in values]


def run(label, cmd, markers=()):
    print(f"START {label}", flush=True)
    result = subprocess.run([str(c) for c in cmd], check=True, capture_output=True, text=True)
    print(result.stdout, end="", flush=True)
    if result.stderr:
        print(result.stderr, end="", file=sys.stderr, flush=True)
    if not all(marker in result.stdout for marker in markers):
        raise RuntimeError(f"EXPECTED_OUTPUT_MISSING {label}")
    print(f"DONE {label}", flush=True)


def py(path, *args):
    return [sys.executable, "-B", "-O", path, *args]


def census(wave, _repo, _workers):
    cpp = source(wave, "review/census/independent_census.cpp")
    aggregate = source(wave, "review/census/independent_aggregate.py")
    summary = source(wave, "source/01_weighted_fiber_and_dual/w72_exact_fiber_summary.json")
    with tempfile.TemporaryDirectory() as tmp:
        exe, hits = Path(tmp) / "census", Path(tmp) / "hits.tsv"
        subprocess.run(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(cpp), "-o", str(exe)], check=True)
        with hits.open("wb") as f:
            subprocess.run([str(exe)], stdout=f, check=True)
        # Additional pinned byte stream identity is separate from the actual
        # arithmetic aggregation performed freshly below.
        pinned(hits, "92753cfa9638117a14a97aa0919f633228fc0b64fc6e0d4ad7771565dda745f6")
        run("50M census exact aggregation", py(aggregate, hits, summary),
            ("total/odd 3001132 388513",
             "PASS 6/6: exact K=1 and outward-rounded all-hit intervals",
             "Odd floor agrees 5/6; discrepancies=[(5, 91828776, 91828777)]"))
    print("Scope: finite restricted G1/G2; source q5 odd floor correction confirmed; not global.")


def primality(wave, repo, _workers):
    checker = source(wave, "source/02_primality_7_of_7_locked/run_w72_primality_7pin_check.py")
    ecpp, pock, cache, h3, pock_data, ecpp_data, runner = literal_pins(checker, "PRIMALITY_PINS", 7, repo / BASE)
    run("primality seven pinned files", py(checker, "--repo-dir", repo),
        ("PASS: W72_PRIMALITY_7_OF_7_PINS_VERIFIED 7/7",))
    run("actual W70 proof and geometry runner",
        py(runner, "--strict-ecpp", ecpp, "--strict-pock", pock, "--cache", cache,
           "--h3-summary", h3, "--pock-json", pock_data, "--ecpp-json", ecpp_data),
        ("155/155 PRIME PASS", "3/3 dual-MR64 PRIME", "PASS: TRACK_A3_A4_CONSOLIDATED_STRICT_VERIFIED"))
    print("Scope: 158 distinct prime moduli; support ledger not exhaustive.")


def d1(wave, repo, workers):
    checker = source(wave, "source/03_d1_locked_250_gmp/run_w72_d1_5pin_check.py")
    corrected, old, raw, known, independent = literal_pins(checker, "D1_PINS", 5, repo / BASE)
    wrapper = pinned(repo / BASE / "wave71/source/03_d1_locked_250_gmp/run_w71_d1_locked.py",
                     "1d12bd3b53e577d358d3018ac7420e80a2066bd30e651e1fc8a5b2335c8ef93d")
    arithmetic = source(wave, "review/d1/independent_arithmetic.py")
    run("D1 five pinned files", py(checker, "--repo-dir", repo),
        ("PASS: W72_D1_5_OF_5_PINS_AND_250_ROWS_VERIFIED",))
    run("D1 independent divisor arithmetic", py(arithmetic, corrected),
        ("250 rows, 186 EQ1, 64 GT1, 76 distinct residual primes, 4590 divisors checked.",
         "Worst total=796123552721/1000000000000 at L=2433600"))
    run("D1 fresh 250 full-power GMP", py(wrapper, "--checker", independent,
        "--corrected", corrected, "--old", old, "--raw", raw, "--known", known,
        "--p-cutoff", "5000000", "--workers", str(workers)),
        ("complete 186 64", "PASS: W71_D1_LOCKED_250_OF_250_FULL_GMP_VERIFIED"))
    print("Scope: 250 specified rows; inherited known/saving terms not independently derived.")


def s18(wave, repo, _workers):
    checker = source(wave, "review/check_s18_scope.py")
    run("S18 public union closure and identity", py(checker, "--repo-dir", repo),
        ("PASS: 187/187 public targets, sorted distinct; 1683/1683 non-timing fields; exact closure 187/187; G bit lengths 187/187",
         "Worst exact qTot=527041/527373, L=10547460"))
    print("Scope: public supplied certificates only; not fresh S18 producer or exhaustive GCD.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo-dir", type=Path, required=True)
    p.add_argument("--wave-dir", type=Path, required=True)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--tracks", choices=TRACKS, nargs="+", default=list(TRACKS),
                   help="explicit subset for a partial run; default is all four")
    a = p.parse_args()
    if a.workers < 1 or len(set(a.tracks)) != len(a.tracks):
        p.error("workers must be positive and tracks unique")
    wave, repo = a.wave_dir.resolve(), a.repo_dir.resolve()
    funcs = dict(zip(TRACKS, (census, primality, d1, s18)))
    for name in a.tracks:
        funcs[name](wave, repo, a.workers)
    missing = [t for t in TRACKS if t not in a.tracks]
    print(f"COMPLETED scoped tracks: {', '.join(a.tracks)}")
    print("NOT RUN: " + (", ".join(missing) if missing else "none of these four scoped tracks"))
    print("No global Erdős claim; no issue closure or release authorization implied.")


if __name__ == "__main__":
    main()
