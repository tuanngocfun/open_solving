#!/usr/bin/env python3
"""Wave 77 Track 6: D1 250/250 Zero-Saving Audit & Unavoidable 1/24 Overlap Check.

Fail-closed, AST 0/0/0 (0 float literals, 0 assert, 0 ast.Div).
Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w77).
Emits a single structured JSON summary line on stdout.
"""
from collections import Counter
import csv
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

EXPECTED_CHUNK_SHA256 = "52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c"
EXPECTED_CORR_SHA256 = "af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e"
EXPECTED_PRIMES_COUNT = 348511
EXPECTED_ORDER_BINS = 341029
EXPECTED_TOTAL_ROWS = 250
EXPECTED_NO_SAVING_COUNT = 248
EXPECTED_BOUNDARY_L = (2431440, 2433600)
SCALE_S = 10 ** 12


def fail(msg):
    out = {
        "track": "T06",
        "status": "FAIL",
        "error": str(msg),
    }
    sys.stdout.write(json.dumps(out, sort_keys=False) + "\n")
    sys.exit(1)


def divisors(n):
    lo = []
    hi = []
    limit = math.isqrt(n)
    d = 1
    while d <= limit:
        if n % d == 0:
            lo.append(d)
            q = n // d
            if q != d:
                hi.append(q)
        d += 1
    hi.reverse()
    return lo + hi


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def verify_p5_p7_overlap():
    # Verify primitive roots and exponent representations for p=5 and p=7.
    specs = (
        (5, 2, 4, 1, 3),
        (7, 3, 6, 2, 1),
    )
    for p, g, e, a, b in specs:
        powers = set()
        for k in range(e):
            powers.add(pow(g, k, p))
        if len(powers) != e:
            fail("primitive root order mismatch for p=" + str(p))
        if pow(g, e, p) != 1:
            fail("g^e != 1 mod p for p=" + str(p))
        if pow(g, a, p) != (2 % p):
            fail("g^a != 2 mod p for p=" + str(p))
        if pow(g, b, p) != (3 % p):
            fail("g^b != 3 mod p for p=" + str(p))

    fibers = Counter()
    for x in range(12):
        for y in range(12):
            u = (x + 3 * y) % 4
            v = (2 * x + y) % 6
            fibers[(u, v)] += 1

    expected_keys = set()
    for u in range(4):
        for v in range(6):
            expected_keys.add((u, v))

    if set(fibers.keys()) != expected_keys:
        fail("residue pair set mismatch on (Z/12)^2")
    counts = set(fibers.values())
    if counts != {6}:
        fail("non-uniform fiber counts on (Z/12)^2: " + str(sorted(counts)))

    overlap = Fraction(6, 144)
    if overlap != Fraction(1, 24):
        fail("overlap fraction != 1/24")
    return overlap, len(fibers), 144, 6


def main():
    t0 = time.monotonic_ns()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    if not repo_dir.is_dir():
        fail("repo dir does not exist: " + str(repo_dir))

    notes_base = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes"
    )
    census_cpp = notes_base.joinpath(
        "wave76", "review", "issue3", "d1_known_order_census.cpp"
    )
    chunk_tsv = notes_base.joinpath(
        "wave66", "source", "03_dir1_2m_2p5m_14col", "chunk_2m_w66_250_in.tsv"
    )
    corr_tsv = notes_base.joinpath(
        "wave67", "review", "derived-finite", "d1_strict_corrected_w66_250.tsv"
    )

    for p in (census_cpp, chunk_tsv, corr_tsv):
        if not p.is_file():
            fail("missing required file: " + str(p))

    chunk_raw = chunk_tsv.read_bytes()
    chunk_sha = hashlib.sha256(chunk_raw).hexdigest()
    if chunk_sha != EXPECTED_CHUNK_SHA256:
        fail("chunk TSV sha256 mismatch: " + chunk_sha)

    corr_raw = corr_tsv.read_bytes()
    corr_sha = hashlib.sha256(corr_raw).hexdigest()
    if corr_sha != EXPECTED_CORR_SHA256:
        fail("corrected TSV sha256 mismatch: " + corr_sha)

    t_census_start = time.monotonic_ns()
    with tempfile.TemporaryDirectory() as td:
        binary = Path(td).joinpath("d1_known_order_census")
        compile_res = subprocess.run(
            ["g++", "-std=c++17", "-O3", str(census_cpp), "-o", str(binary)],
            capture_output=True,
            text=True,
        )
        if compile_res.returncode != 0:
            fail("g++ compile failed: " + compile_res.stderr.strip())
        run_res = subprocess.run(
            [str(binary)],
            capture_output=True,
            text=True,
        )
        if run_res.returncode != 0:
            fail("census binary failed: " + run_res.stderr.strip())
        census_stdout = run_res.stdout
    t_census_end = time.monotonic_ns()

    cnt = {}
    for line in census_stdout.splitlines():
        parts = line.split()
        if len(parts) != 2:
            fail("malformed census output line: " + line)
        e_val = int(parts[0])
        c_val = int(parts[1])
        if e_val in cnt:
            fail("duplicate order bin: " + str(e_val))
        cnt[e_val] = c_val

    prime_count = sum(cnt.values())
    order_bins = len(cnt)
    if prime_count != EXPECTED_PRIMES_COUNT:
        fail("unexpected prime count: " + str(prime_count))
    if order_bins != EXPECTED_ORDER_BINS:
        fail("unexpected order bins: " + str(order_bins))

    rows = list(csv.DictReader(chunk_raw.decode("utf-8").splitlines(), delimiter="\t"))
    if len(rows) != EXPECTED_TOTAL_ROWS:
        fail("unexpected row count: " + str(len(rows)))

    corr_rows = list(csv.DictReader(corr_raw.decode("utf-8").splitlines(), delimiter="\t"))
    corr = {}
    for r in corr_rows:
        l_val = int(r["L"])
        if l_val in corr:
            fail("duplicate L in corrected table: " + str(l_val))
        corr[l_val] = r

    row_ls = {int(r["L"]) for r in rows}
    if set(corr.keys()) != row_ls:
        fail("L key mismatch between chunk and corrected TSVs")

    no_saving_count = 0
    worst_nosave_val = Fraction(0, 1)
    worst_nosave_l = 0
    boundary = []
    valid_upper_count = 0
    under_count = 0

    for r in rows:
        l_val = int(r["L"])
        ds = divisors(l_val)
        known_exact = Fraction(0, 1)
        for e_val in ds:
            c_e = cnt.get(e_val, 0)
            if c_e:
                known_exact += Fraction(c_e, e_val)

        archived_ceil = int(r["known_sum_ceil"])
        archived_frac = Fraction(archived_ceil, SCALE_S)
        if archived_frac >= known_exact:
            valid_upper_count += 1
        else:
            under_count += 1

        residual_exact = Fraction(corr[l_val]["free_sum_frac"])
        raw_total = known_exact + residual_exact
        if raw_total < Fraction(1, 1):
            no_saving_count += 1
            if raw_total > worst_nosave_val:
                worst_nosave_val = raw_total
                worst_nosave_l = l_val
        else:
            boundary.append((l_val, known_exact, residual_exact, raw_total))

    if under_count != 0 or valid_upper_count != EXPECTED_TOTAL_ROWS:
        fail("archived known_sum_ceil not valid upper bound on all rows")

    if no_saving_count != EXPECTED_NO_SAVING_COUNT:
        fail("expected 248 no-saving closures, got " + str(no_saving_count))

    boundary.sort(key=lambda item: item[0])
    boundary_ls = tuple(item[0] for item in boundary)
    if boundary_ls != EXPECTED_BOUNDARY_L:
        fail("unexpected boundary L set: " + str(boundary_ls))

    overlap, residue_pairs, grid_points, fiber_size = verify_p5_p7_overlap()

    boundary_records = []
    worst_overall_val = worst_nosave_val
    worst_overall_l = worst_nosave_l
    for l_val, known_exact, residual_exact, raw_total in boundary:
        if l_val % 12 != 0:
            fail("boundary period not divisible by 12: " + str(l_val))
        excess_over_1 = raw_total - Fraction(1, 1)
        corrected_bound = raw_total - overlap
        margin = Fraction(1, 1) - corrected_bound
        if not (corrected_bound < Fraction(1, 1)):
            fail("overlap insufficient to close L=" + str(l_val))
        if corrected_bound > worst_overall_val:
            worst_overall_val = corrected_bound
            worst_overall_l = l_val
        boundary_records.append(
            {
                "L": l_val,
                "known_exact": str(known_exact),
                "residual_exact": str(residual_exact),
                "raw_total": str(raw_total),
                "excess_over_1": str(excess_over_1),
                "overlap_subtracted": str(overlap),
                "corrected_bound": str(corrected_bound),
                "strict_margin": str(margin),
            }
        )

    t1 = time.monotonic_ns()
    census_ms = (t_census_end - t_census_start) // 1000000
    total_ms = (t1 - t0) // 1000000

    out = {
        "track": "T06",
        "status": "PASS",
        "repo_dir": str(repo_dir),
        "chunk_tsv_sha256": chunk_sha,
        "corrected_tsv_sha256": corr_sha,
        "primes_5_to_5m": prime_count,
        "order_bins": order_bins,
        "total_periods": len(rows),
        "valid_known_upper_bounds": valid_upper_count,
        "saving_zero_closed": no_saving_count,
        "worst_saving_zero": {
            "L": worst_nosave_l,
            "raw_total": str(worst_nosave_val),
        },
        "boundary_count": len(boundary_records),
        "p5_p7_overlap": {
            "grid_modulus": 12,
            "grid_points": grid_points,
            "residue_pairs": residue_pairs,
            "fiber_size_each": fiber_size,
            "overlap_fraction": str(overlap),
        },
        "boundary_periods": boundary_records,
        "worst_overall_bound": {
            "L": worst_overall_l,
            "corrected_bound": str(worst_overall_val),
        },
        "all_250_closed": (no_saving_count + len(boundary_records) == EXPECTED_TOTAL_ROWS),
        "timings_ms": {
            "census_compile_and_run_ms": census_ms,
            "total_ms": total_ms,
        },
    }
    sys.stdout.write(json.dumps(out, sort_keys=False) + "\n")


if __name__ == "__main__":
    main()
