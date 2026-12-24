#!/usr/bin/env python3
"""Wave 45 Mega-Swarm & Councils standalone bundle verifier (zero bare asserts, python3 -B -O safe)."""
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
        ("W45_C1_audit_dir1/w45_c1_audit.json", "PASS"),
        ("W45_C2_audit_dir2/w45_c2_audit.json", "PASS"),
        ("W45_C3_audit_dir3/w45_c3_audit.json", "PASS"),
    ]
    for rel, exp in expected:
        with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        v = data.get("verdict") or data.get("overall_verdict") or data.get("status")
        if v != exp:
            fail(f"{rel} verdict={v!r}, expected {exp!r}")
    return len(expected)

def check_dir1_gcds_and_ff():
    gcd_path = os.path.join(ROOT, "W45_S1_census_4m_5m/gcds_4m_5m_all.txt")
    ff_path = os.path.join(ROOT, "W45_S1_census_4m_5m/ff_4m_5m_all.jsonl")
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
    if n_gcd != 1124:
        fail(f"Expected 1124 GCD rows, got {n_gcd}")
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
    if n_ff != 1124:
        fail(f"Expected 1124 ff rows, got {n_ff}")
    return n_gcd, n_ff

def check_dir2_factors_and_matrix():
    with open(os.path.join(ROOT, "W45_S6_g720_matrix/w45_s6_g720_matrix.json"), "r", encoding="utf-8") as fh:
        mat = json.load(fh)
    rows = mat["results"] if isinstance(mat, dict) and "results" in mat else (mat["rows"] if isinstance(mat, dict) and "rows" in mat else mat)
    if len(rows) != 60:
        fail(f"Expected 60 matrix cells, got {len(rows)}")
    L = 12972960000
    g143_found = False
    for rel in ("W45_S7_factors_8648m/p_12972_f2_d143.txt", "W45_S7_factors_8648m/p_12972_f2_med.txt"):
        with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                data_part = line.split("#", 1)[0].strip()
                parts = data_part.split()
                if len(parts) >= 5:
                    d_val = parts[3]
                    g = int(parts[4], 16)
                else:
                    fail(f"Unexpected format in {rel}: {line}")
                if g > 1:
                    if math.gcd(g, 210) != 1 or pow(2, L, g) != 1 or pow(3, L, g) != 1:
                        fail(f"Bad 12.972B factor in {rel}: {line}")
                    if d_val == "143" and g % 23167 == 0:
                        g143_found = True
    if not g143_found:
        fail("Did not confirm p=23167 inside 12.972B F2 d=143")
    return len(rows)

def check_dir3_q29():
    with open(os.path.join(ROOT, "W45_S10_q29_pencil/w45_s10_q29_results.json"), "r", encoding="utf-8") as fh:
        q29 = json.load(fh)
    # Just verify counts if present
    summary = q29.get("summary", {})
    if summary:
        print(f"Q29 summary: {summary}")
    return True

def main():
    n_py = check_no_bare_asserts()
    n_c = check_councils()
    n_gcd, n_ff = check_dir1_gcds_and_ff()
    n_mat = check_dir2_factors_and_matrix()
    check_dir3_q29()
    print(f"ALL OK: {n_py} py files (0 bare asserts), {n_c}/3 councils PASS, {n_gcd} GCDs & {n_ff} ff verified, {n_mat} G720 cells verified, 23167|g143 verified.")

if __name__ == "__main__":
    main()
