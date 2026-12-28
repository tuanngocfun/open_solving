#!/usr/bin/env python3
"""Wave 74 Track 01: Live H3 Algebraic Completeness, 8/8 Regressions & 511-Root Local Cover Audit.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

W65_GEN_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py",
)
W65_GEN_SHA256 = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"

W73_BASE_REL = ("erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave73")
CACHE_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave67", "review", "derived-ecpp", "historical_cache_w66.json",
)
CACHE_SHA256 = "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd"


def fail(msg: str) -> int:
    print(f"FAIL: {msg}")
    return 1


def run_sub(cmd):
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return proc.returncode == 0, proc.stdout.strip()


def compute_k0_mod_q(a: int, b: int, c: int, d: int, m: int, q: int) -> int:
    """Exact bivariate Lagrange obstruction K0(a-1, b-1, c, d, m) mod q."""
    # K0 = sum_{j=0}^{a-1} C(c, j) * C(d, a-1-j) ... use exact polynomial coeff of x^(a-1) y^(b-1) in (x+y)^c (x+my)^d
    # Wait: c + d = a + b - 2, so total degree is (a-1)+(b-1) = c + d!
    # Coefficient of x^(a-1) y^(b-1) in (x + y)^c (x + m y)^d mod q:
    # = sum_{i=0}^{c} C(c, i) * C(d, a - 1 - i) * m^(d - (a - 1 - i)) mod q
    if a <= 0 or b <= 0 or c < 0 or d < 0:
        return 0
    if c + d != a + b - 2:
        return 0
    n_max = max(c, d)
    # Build Pascal triangle mod q (handles q <= n_max cleanly without division by q!)
    binom = [[0] * (n_max + 1) for _ in range(n_max + 1)]
    for n in range(n_max + 1):
        binom[n][0] = 1 % q
        for k in range(1, n + 1):
            binom[n][k] = (binom[n - 1][k - 1] + binom[n - 1][k]) % q
    total = 0
    target_x = a - 1
    for i in range(c + 1):
        j = target_x - i
        if 0 <= j <= d:
            term = (binom[c][i] * binom[d][j]) % q
            exp_m = d - j
            term = (term * pow(m % q, exp_m, q)) % q
            total = (total + term) % q
    return total


def verify_row4_exact_cover() -> bool:
    """Verify exact local sharp-grid cover at Row 4 (4,11,7,6), q=13, m=2."""
    q = 13
    m = 2
    A = {1, 2, 11, 12}
    B = set(range(q)) - {6, 7}
    C = {0, 1, 2, 6, 7, 11, 12}
    D = {4, 5, 6, 7, 8, 9}
    if (len(A), len(B), len(C), len(D)) != (4, 11, 7, 6):
        return False
    uncovered = 0
    for x in A:
        for y in B:
            s1 = (x + y) % q
            s2 = (x + m * y) % q
            if s1 not in C and s2 not in D:
                uncovered += 1
    return uncovered == 0


def audit_511_roots(jsonl_path: Path, cache_path: Path):
    actual_sha = hashlib.sha256(cache_path.read_bytes()).hexdigest()
    if actual_sha != CACHE_SHA256:
        return False, f"historical_cache_w66.json sha256 mismatch: {actual_sha}"

    ledger_keys = set()
    rows_seen = 0
    for line in jsonl_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        rows_seen += 1
        ridx = int(rec["row"])
        tup = tuple(rec["tup"])
        for q_str, rlist in rec["roots"].items():
            q = int(q_str)
            for m in rlist:
                ledger_keys.add((ridx, tup, q, int(m)))

    if rows_seen != 48 or len(ledger_keys) != 511:
        return False, f"Expected 48 rows / 511 roots, got {rows_seen} / {len(ledger_keys)}"

    cache = json.loads(cache_path.read_text(encoding="utf-8"))
    tested = cache["tested"]
    if len(tested) != 511:
        return False, f"Expected 511 tested entries in cache, got {len(tested)}"

    cache_keys = set()
    counts = {
        "SIZE_EXCEEDS_Q": 0,
        "TRIVIAL_FULL_DIAG_SCOPE": 0,
        "FULL_AXIS_CD_EXCL": 0,
        "NEAR_FULL_DIAG_EXCL": 0,
        "K0_NONZERO_EXCL": 0,
        "SURVIVES_GEOM_AND_K0": 0,
    }
    survivors = []

    for entry in tested:
        ridx = int(entry[0])
        tup = tuple(int(v) for v in entry[1])
        q = int(entry[2])
        m = int(entry[3])
        cache_keys.add((ridx, tup, q, m))
        a, b, c, d = tup
        if max(a, b, c, d) > q:
            counts["SIZE_EXCEEDS_Q"] += 1
        elif c == q or d == q:
            counts["TRIVIAL_FULL_DIAG_SCOPE"] += 1
        elif a == q or b == q:
            counts["FULL_AXIS_CD_EXCL"] += 1
        elif c == q - 1 or d == q - 1:
            counts["NEAR_FULL_DIAG_EXCL"] += 1
        else:
            k0 = compute_k0_mod_q(a, b, c, d, m, q)
            if k0 != 0:
                counts["K0_NONZERO_EXCL"] += 1
            else:
                counts["SURVIVES_GEOM_AND_K0"] += 1
                survivors.append((ridx, tup, q, m))

    if ledger_keys != cache_keys:
        return False, f"Bijection mismatch between ledger and cache: sym_diff={len(ledger_keys ^ cache_keys)}"

    expected_counts = {
        "SIZE_EXCEEDS_Q": 77,
        "TRIVIAL_FULL_DIAG_SCOPE": 12,
        "FULL_AXIS_CD_EXCL": 9,
        "NEAR_FULL_DIAG_EXCL": 6,
        "K0_NONZERO_EXCL": 397,
        "SURVIVES_GEOM_AND_K0": 10,
    }
    if counts != expected_counts:
        return False, f"Sharp-grid + K0 partition mismatch: got {counts} expected {expected_counts}"

    if not verify_row4_exact_cover():
        return False, "Row 4 (4,11,7,6), q=13, m=2 exact local cover witness failed"

    return True, (
        "511/511 bijection PASS; sharp-grid+K0 partition "
        "77+12+9+6+397=501 handled, 10 survivors (1 exact cover Row4 q=13 m=2, 9 unresolved)"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 74 Track 01 H3 Algebraic & Local Cover Verifier")
    parser.add_argument("--repo-dir", required=True, help="Pinned PR #2 repo root")
    args = parser.parse_args()

    repo = Path(args.repo_dir)
    py = [sys.executable, "-B", "-O"]

    w65_gen = repo.joinpath(*W65_GEN_REL)
    if not w65_gen.is_file():
        return fail(f"Missing W65 generator: {w65_gen}")
    if hashlib.sha256(w65_gen.read_bytes()).hexdigest() != W65_GEN_SHA256:
        return fail("W65 generator SHA-256 mismatch")

    w73_base = repo.joinpath(*W73_BASE_REL)
    jsonl = w73_base.joinpath("source", "01_h3_full_48_support_ledger", "h3_support_all48.jsonl")
    old_audit = w73_base.joinpath("source", "01_h3_full_48_support_ledger", "run_w73_h3_full48_audit.py")
    verify_scope = w73_base.joinpath("review", "h3", "verify_all48_scope.py")
    replay_factors = w73_base.joinpath("review", "h3", "replay_factor_inputs.py")
    test_regs = w73_base.joinpath("review", "h3", "test_scope_regressions.py")
    cache_path = repo.joinpath(*CACHE_REL)

    # 1. Structural 48-row scope check
    ok, out = run_sub(py + [str(verify_scope), str(jsonl)])
    if not ok:
        return fail(f"verify_all48_scope failed: {out}")
    print(f"OK H3_SCOPE_48: {out.splitlines()[-1]}")

    # 2. Live source-arithmetic replay of all 366 factor inputs across 48 rows
    ok, out = run_sub(py + [str(replay_factors), str(w65_gen), str(jsonl)])
    if not ok:
        return fail(f"replay_factor_inputs failed: {out}")
    print(f"OK H3_FACTOR_REPLAY_366: {out.splitlines()[-1]}")

    # 3. Live 8/8 H3 scope & provenance regression suite
    ok, out = run_sub(py + [str(test_regs), str(w65_gen), str(jsonl), str(old_audit), str(repo)])
    if not ok:
        return fail(f"test_scope_regressions failed: {out}")
    print(f"OK H3_REGRESSIONS_8_OF_8: {out.splitlines()[-1]}")

    # 4. Live 511-root sharp-grid + K0 local cover partition + Row 4 witness
    ok, msg = audit_511_roots(jsonl, cache_path)
    if not ok:
        return fail(msg)
    print(f"OK H3_LOCAL_COVERS_511: {msg}")

    print("PASS: W74_TRACK_01_H3_ALGEBRAIC_AND_LOCAL_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
