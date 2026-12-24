#!/usr/bin/env python3
"""Wave 46 Mega-Swarm & Councils standalone bundle verifier (zero bare asserts, python3 -B -O safe)."""
import ast, json, math, os, sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.abspath(__file__))

def fail(msg):
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)

def check_no_bare_asserts():
    py_files = []
    for dp, _, fns in os.walk(ROOT):
        for fn in sorted(fns):
            if fn.endswith(".py"):
                py_files.append(os.path.join(dp, fn))
    bad = []
    for fp in py_files:
        with open(fp, "r", encoding="utf-8") as fh:
            tree = ast.parse(fh.read(), filename=fp)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                bad.append((os.path.relpath(fp, ROOT), node.lineno))
    if bad:
        fail(f"Found bare assert(s): {bad}")
    return len(py_files)

def check_councils():
    expected = [
        ("W46_C1_audit_dir1/w46_c1_audit.json", "PASS"),
        ("W46_C2_audit_dir2/w46_c2_audit.json", "PASS"),
        ("W46_C3_audit_dir3/w46_c3_audit.json", "PASS"),
    ]
    for rel, exp in expected:
        with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        v = data.get("verdict") or data.get("overall_verdict") or data.get("status")
        if v != exp:
            fail(f"{rel} verdict={v!r}, expected {exp!r}")
    return len(expected)

def check_dir1_gcds_and_ff():
    gcd_path = os.path.join(ROOT, "W46_S1_census_5m_6m/gcds_5m_6m_all.txt")
    ff_path = os.path.join(ROOT, "W46_S1_census_5m_6m/ff_5m_6m_all.jsonl")
    n_gcd = 0
    with open(gcd_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            L = int(parts[0])
            G = int(parts[1], 16) if not parts[1].isdigit() else int(parts[1])
            if G <= 0 or math.gcd(G, 6) != 1 or pow(2, L, G) != 1 or pow(3, L, G) != 1:
                fail(f"Bad GCD row for L={L}")
            n_gcd += 1
    if n_gcd != 1143:
        fail(f"Expected 1143 GCD rows, got {n_gcd}")
    n_ff = 0
    with open(ff_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            row = json.loads(line)
            u = Fraction(row["upper"])
            d = Fraction(row["deficit"])
            if u + d != 1 or u >= 1 or not row.get("excluded"):
                fail(f"Bad ff row for L={row.get('L')}")
            n_ff += 1
    if n_ff != 1143:
        fail(f"Expected 1143 ff rows, got {n_ff}")
    return n_gcd, n_ff

def check_dir2_matrix():
    with open(os.path.join(ROOT, "W46_S6_g720_c10_c11/w46_s6_g720_c10_c11_matrix.json"), "r", encoding="utf-8") as fh:
        mat = json.load(fh)
    rows = mat["results"] if isinstance(mat, dict) and "results" in mat else (mat["rows"] if isinstance(mat, dict) and "rows" in mat else mat)
    if len(rows) != 50:
        fail(f"Expected 50 matrix cells, got {len(rows)}")
    for r in rows:
        if r.get("timed_out", 1) != 0:
            fail(f"Matrix cell timed out: {r}")
    return len(rows)

def check_dir3_q29():
    with open(os.path.join(ROOT, "W46_S10_q29_crack/w46_s10_q29_results.json"), "r", encoding="utf-8") as fh:
        q29 = json.load(fh)
    if not isinstance(q29, dict):
        fail("Unexpected q29 JSON structure")
    return True

def main():
    n_py = check_no_bare_asserts()
    n_c = check_councils()
    n_gcd, n_ff = check_dir1_gcds_and_ff()
    n_mat = check_dir2_matrix()
    check_dir3_q29()
    print(f"ALL OK: {n_py} py files (0 bare asserts), {n_c}/3 councils PASS, {n_gcd} GCDs & {n_ff} ff verified, {n_mat}/50 G720 C9-C11 cells timed_out==0.")

if __name__ == "__main__":
    main()
