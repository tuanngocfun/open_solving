#!/usr/bin/env python3
"""Wave 83 Track T09: Strict cert schema (90/90, 100 nodes, 24/24 tamper),
Wave 82 source manifest (14 payload entries + manifest = 15 files),
Wave 82 review manifest (71 payload entries + manifest = 72 files),
and Wave 82 governance / 914d211 base lineage assertions.

Pure Python 3 stdlib only. Fail-closed.
AST 0/0/0 (0 float literals, 0 ast.Assert, 0 ast.Div).
0 CRLF, 0 bare CR.
"""

import argparse
import ast
import copy
import hashlib
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

EXPECTED_HEAD_SHA = "035e23d5e6073bad03737d4460c7500e370c69a0"
EXPECTED_HEAD_SHORT = "035e23d"
EXPECTED_VERDICT_PINNED_BASE = "914d2112fdab9a8c60398037a4931aeabf639b46"
EXPECTED_VERDICT_PINNED_BASE_SHORT = "914d211"

EXPECTED_W82_SOURCE_ENTRIES = 14
EXPECTED_W82_SOURCE_TOTAL_FILES = 15
EXPECTED_W82_REVIEW_ENTRIES = 71
EXPECTED_W82_REVIEW_TOTAL_FILES = 72
EXPECTED_W82_SOURCE_MANIFEST_SHA256 = "a48a6d5e2cf766a7a8f39cf684f1f6606cdbf2b106fbf72c4a21ac22c5a5428b"
EXPECTED_W82_REVIEW_MANIFEST_SHA256 = "a1d810da32986e0cc7d49264d346f8a0078cbcce565d190b2af18b50567933f0"

EXPECTED_CERT_SHA256 = "2f12827c8fdefe9292fe04ee79ab35619e53df2a180ae7388f9b0a157dc40a96"
EXPECTED_GEN_SHA256 = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"
EXPECTED_W77_LEDGER_SHA256 = "5ea000371404bc6b046c0eefc65963b63fa9f6f03499a642c6dbf52fcd0bce66"

TOP_KEYS = frozenset(("gen_sha256", "row_factorizations", "pocklington_certs_gt64"))
ROW_KEYS = frozenset(("row", "shape", "square_mult", "residual", "residual_bits", "factors"))
MR_KEYS = frozenset(("method", "n", "bits"))
POCK_KEYS = frozenset(("method", "n", "bits", "nm1_factors", "witnesses", "sub_certs"))

MANIFEST_LINE_RE = re.compile(r"^([0-9a-f]{64})  (.+)$")


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def sha256_bytes(raw):
    return hashlib.sha256(raw).hexdigest()


def sha256_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_ast_zero_zero_zero(script_path):
    tree = ast.parse(script_path.read_bytes(), filename=str(script_path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    return (floats, asserts, divs)


def strict_json_loads(text):
    def no_duplicates(pairs):
        d = {}
        for k, v in pairs:
            need(type(k) is str, "non_string_json_key")
            need(k not in d, "duplicate_json_key:" + k)
            d[k] = v
        return d

    def bad_constant(x):
        raise ValueError("non_json_constant:" + x)

    return json.loads(
        text,
        object_pairs_hook=no_duplicates,
        parse_constant=bad_constant,
    )


def exact_int(x, label):
    need(type(x) is int, "not_exact_int:" + label)
    return x


def exact_pos_int(x, label):
    n = exact_int(x, label)
    need(n > 0, "not_positive_int:" + label)
    return n


def canonical_nat_str(s, label):
    need(type(s) is str, "not_str:" + label)
    need(len(s) > 0 and s.isascii() and s.isdecimal(), "not_decimal:" + label)
    n = int(s)
    need(str(n) == s, "noncanonical_decimal:" + label)
    return n


def mr64(n):
    if not (2 <= n < (1 << 64)):
        return False
    if (n & 1) == 0:
        return n == 2
    s = ((n - 1) & -(n - 1)).bit_length() - 1
    d = (n - 1) >> s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        base = a % n
        if base == 0:
            continue
        cur = pow(base, d, n)
        if cur == 1 or cur == n - 1:
            continue
        witness = False
        for _ in range(1, s):
            cur = pow(cur, 2, n)
            if cur == n - 1:
                witness = True
                break
        if not witness:
            return False
    return True


def verify_cert_node(node, expected_n):
    need(type(node) is dict, "cert_node_not_dict")
    need("method" in node and type(node["method"]) is str, "cert_node_missing_method")
    method = node["method"]
    if method == "det_mr_64":
        need(frozenset(node.keys()) == MR_KEYS, "mr_leaf_closed_keys")
        n = canonical_nat_str(node["n"], "mr.n")
        bits = exact_pos_int(node["bits"], "mr.bits")
        need(n == expected_n, "mr_n_mismatch")
        need(bits == n.bit_length(), "mr_bits_mismatch")
        need(mr64(n), "mr_composite_leaf")
        return 1
    need(method == "pocklington_n_minus_1", "unknown_cert_method")
    need(frozenset(node.keys()) == POCK_KEYS, "pock_closed_keys")
    n = canonical_nat_str(node["n"], "pock.n")
    bits = exact_pos_int(node["bits"], "pock.bits")
    need(n == expected_n, "pock_n_mismatch")
    need(bits == n.bit_length(), "pock_bits_mismatch")
    need(n >= (1 << 64) and (n & 1) == 1, "pock_range")
    nm1_factors = node["nm1_factors"]
    witnesses = node["witnesses"]
    sub_certs = node["sub_certs"]
    need(type(nm1_factors) is dict and len(nm1_factors) > 0, "pock_nm1_factors_type")
    need(type(witnesses) is dict, "pock_witnesses_type")
    need(type(sub_certs) is dict, "pock_sub_certs_type")
    f_keys = frozenset(nm1_factors.keys())
    need(
        f_keys == frozenset(witnesses.keys()) == frozenset(sub_certs.keys()),
        "pock_keyset_mismatch",
    )
    product = 1
    nodes = 1
    for q_str, exp in nm1_factors.items():
        q = canonical_nat_str(q_str, "pock.q")
        need(2 <= q < n, "pock_q_range")
        e = exact_pos_int(exp, "pock.e")
        a = exact_pos_int(witnesses[q_str], "pock.a")
        need(1 < a < n, "pock_witness_range")
        need(pow(a, n - 1, n) == 1, "pock_fermat_fail")
        need(math.gcd(pow(a, (n - 1) // q, n) - 1, n) == 1, "pock_gcd_fail")
        product *= q ** e
        nodes += verify_cert_node(sub_certs[q_str], q)
    need(product == n - 1 and product * product > n, "pock_product_fail")
    return nodes


def validate_cert_payload(payload, logged_rows):
    need(type(payload) is dict, "top_not_dict")
    need(frozenset(payload.keys()) == TOP_KEYS, "top_closed_keys")
    need(type(payload["gen_sha256"]) is str, "gen_sha256_not_str")
    need(payload["gen_sha256"] == EXPECTED_GEN_SHA256, "gen_sha256_mismatch")

    entries = payload["row_factorizations"]
    need(type(entries) is list and len(entries) == 45, "row_factorizations_len")

    need(len(logged_rows) == 48, "w77_ledger_len")
    matches = {}
    for lr in logged_rows:
        res_int = int(lr["residual"])
        if res_int > 1:
            matches[lr["row"]] = lr
    need(len(matches) == 45, "w77_ledger_gt1_len")

    seen_rows = set()
    primes = set()
    max_row_bits = 0
    for r in entries:
        need(type(r) is dict, "row_not_dict")
        need(frozenset(r.keys()) == ROW_KEYS, "row_closed_keys")
        row_id = exact_pos_int(r["row"], "row.row")
        need(row_id not in seen_rows and row_id in matches, "row_dup_or_unexpected")
        seen_rows.add(row_id)

        shape = r["shape"]
        need(type(shape) is list and len(shape) == 4, "row_shape_type_or_len")
        for s_item in shape:
            s_val = exact_int(s_item, "row.shape_item")
            need(s_val >= 2, "row_shape_range")
        need(shape == matches[row_id]["shape"], "row_shape_ledger_mismatch")

        residual = canonical_nat_str(r["residual"], "row.residual")
        need(residual == int(matches[row_id]["residual"]), "row_residual_ledger_mismatch")
        res_bits = exact_pos_int(r["residual_bits"], "row.residual_bits")
        need(res_bits == residual.bit_length(), "row_residual_bits_mismatch")
        if res_bits > max_row_bits:
            max_row_bits = res_bits

        sq_mult = exact_int(r["square_mult"], "row.square_mult")
        expected_sq = 2 if (math.isqrt(residual) ** 2 == residual) else 1
        need(sq_mult == expected_sq, "row_square_mult_mismatch")

        factors = r["factors"]
        need(type(factors) is dict and len(factors) > 0, "row_factors_type")
        prod = 1
        for q_str, exp in factors.items():
            q = canonical_nat_str(q_str, "row.factors.q")
            need(q > 19, "row_factor_le_19")
            e = exact_pos_int(exp, "row.factors.e")
            prod *= q ** e
            primes.add(q)
        need(prod == residual, "row_product_mismatch")

    need(seen_rows == set(matches.keys()), "missing_rows")

    large = {p for p in primes if p >= (1 << 64)}
    small = primes - large
    for p in small:
        need(mr64(p), "composite_small_prime")

    certs = payload["pocklington_certs_gt64"]
    need(type(certs) is dict, "pock_map_not_dict")
    cert_keys_int = set()
    total_nodes = 0
    for k, node in certs.items():
        expected_n = canonical_nat_str(k, "pock_map.key")
        cert_keys_int.add(expected_n)
        total_nodes += verify_cert_node(node, expected_n)
    need(cert_keys_int == large, "pock_map_keys_mismatch")

    return {
        "rows": len(seen_rows),
        "distinct_primes": len(primes),
        "small_primes_mr64": len(small),
        "large_primes_pocklington": len(large),
        "pocklington_tree_nodes": total_nodes,
        "max_prime_bits": max(primes).bit_length(),
        "max_row_bits": max_row_bits,
    }


def run_negative_schema_tests(shipped_payload, logged_rows):
    def first_root(obj):
        return next(iter(obj["pocklington_certs_gt64"].values()))

    def first_mr_leaf(node):
        if node["method"] == "det_mr_64":
            return node
        for child in node["sub_certs"].values():
            found = first_mr_leaf(child)
            if found is not None:
                return found
        return None

    mutations = [
        ("top_extra_field", lambda o: o.__setitem__("unused", True)),
        ("top_missing_field", lambda o: o.pop("gen_sha256")),
        ("row_extra_field", lambda o: o["row_factorizations"][0].__setitem__("unused", True)),
        ("row_missing_field", lambda o: o["row_factorizations"][0].pop("square_mult")),
        (
            "shape_float_component",
            lambda o: o["row_factorizations"][0]["shape"].__setitem__(
                0, float(o["row_factorizations"][0]["shape"][0])
            ),
        ),
        ("shape_bool_component", lambda o: o["row_factorizations"][0]["shape"].__setitem__(0, True)),
        ("row_bool_square_mult", lambda o: o["row_factorizations"][0].__setitem__("square_mult", True)),
        ("row_bool_residual_bits", lambda o: o["row_factorizations"][0].__setitem__("residual_bits", True)),
        ("row_extra_shape_len", lambda o: o["row_factorizations"][0]["shape"].append(2)),
        ("node_extra_field_pocklington", lambda o: first_root(o).__setitem__("unused", True)),
        ("node_extra_field_mr_leaf", lambda o: first_mr_leaf(first_root(o)).__setitem__("unused", True)),
        ("node_bool_bits", lambda o: first_root(o).__setitem__("bits", True)),
        ("node_bool_witness", lambda o: first_root(o)["witnesses"].__setitem__("2", True)),
        ("node_bool_exponent", lambda o: first_root(o)["nm1_factors"].__setitem__("2", True)),
        ("row_deletion", lambda o: o["row_factorizations"].pop()),
        ("duplicate_row", lambda o: o["row_factorizations"].__setitem__(1, copy.deepcopy(o["row_factorizations"][0]))),
        (
            "factor_exponent_tamper",
            lambda o: o["row_factorizations"][0]["factors"].__setitem__(
                next(iter(o["row_factorizations"][0]["factors"])), 2
            ),
        ),
        ("witness_tamper", lambda o: first_root(o)["witnesses"].__setitem__("2", 1)),
        ("child_n_mismatch", lambda o: first_root(o)["sub_certs"]["2"].__setitem__("n", "3")),
        ("missing_sub_cert", lambda o: first_root(o)["sub_certs"].pop("2")),
        ("alias_leading_zero_key", lambda o: first_root(o)["nm1_factors"].__setitem__("02", 2)),
        ("cert_root_drop", lambda o: o["pocklington_certs_gt64"].pop(next(iter(o["pocklington_certs_gt64"])))),
    ]

    rejected = []
    for name, fn in mutations:
        mutant = copy.deepcopy(shipped_payload)
        fn(mutant)
        accepted = False
        try:
            validate_cert_payload(mutant, logged_rows)
            accepted = True
        except (ValueError, KeyError, TypeError):
            rejected.append(name)
        need(not accepted, "negative_schema_mutation_accepted:" + name)

    for name, raw_json in (
        ("json_duplicate_key", '{"a": 1, "a": 2}'),
        ("json_nan_constant", '{"a": NaN}'),
    ):
        accepted = False
        try:
            strict_json_loads(raw_json)
            accepted = True
        except ValueError:
            rejected.append(name)
        need(not accepted, "negative_json_parse_accepted:" + name)

    return rejected


def verify_manifest(base_dir, manifest_name, expected_entries, errors, prefix):
    manifest_path = base_dir.joinpath(manifest_name)
    entries = {}
    verified = 0
    manifest_sha = ""
    missing = []
    extra = []
    mismatches = 0

    if not manifest_path.is_file():
        errors.append(f"{prefix}_missing_manifest")
        return {
            "ok": False,
            "entries": 0,
            "verified": 0,
            "total_files_incl_manifest": 0,
            "manifest_sha256": "",
            "missing": [],
            "extra": [],
            "mismatches": 0,
            "entry_map": {},
        }

    manifest_raw = manifest_path.read_bytes()
    manifest_sha = sha256_bytes(manifest_raw)
    manifest_text = manifest_raw.decode("utf-8")
    for lineno, line in enumerate(manifest_text.splitlines(), 1):
        if not line:
            continue
        m = MANIFEST_LINE_RE.match(line)
        if not m:
            errors.append(f"{prefix}_parse_error_line_{lineno}")
            continue
        digest = m.group(1)
        rel = m.group(2)
        if rel.startswith("./"):
            rel = rel[2:]
        if rel in entries:
            errors.append(f"{prefix}_duplicate:{rel}")
            continue
        entries[rel] = digest

    disk_files = set()
    if base_dir.is_dir():
        for p in base_dir.rglob("*"):
            if p.is_file() and p != manifest_path:
                if "__pycache__" in p.parts or p.suffix in (".pyc", ".pyo"):
                    continue
                disk_files.add(str(p.relative_to(base_dir)))

    manifest_keys = set(entries.keys())
    missing = sorted(manifest_keys - disk_files)
    extra = sorted(disk_files - manifest_keys)
    for rel in missing:
        errors.append(f"{prefix}_missing_on_disk:{rel}")
    for rel in extra:
        errors.append(f"{prefix}_extra_on_disk:{rel}")

    for rel, expected_sha in sorted(entries.items()):
        target = base_dir.joinpath(*rel.split("/"))
        if not target.is_file():
            continue
        actual_sha = sha256_file(target)
        if actual_sha != expected_sha:
            errors.append(f"{prefix}_sha_mismatch:{rel}")
            mismatches += 1
        else:
            verified += 1

    ok = (
        len(entries) == expected_entries
        and verified == expected_entries
        and len(missing) == 0
        and len(extra) == 0
        and mismatches == 0
        and not any(e.startswith(prefix + "_") for e in errors)
    )
    return {
        "ok": ok,
        "entries": len(entries),
        "verified": verified,
        "total_files_incl_manifest": len(disk_files) + 1,
        "manifest_sha256": manifest_sha,
        "missing": missing,
        "extra": extra,
        "mismatches": mismatches,
        "entry_map": entries,
    }


def main():
    t0 = time.monotonic()
    parser = argparse.ArgumentParser(
        description="Wave 83 T09: Strict cert schema + Wave 82 source/review manifests + governance."
    )
    parser.add_argument("--repo", default="/tmp/repo_w82", help="Path to repo_w82 checkout")
    parser.add_argument("--out", default="", help="Optional path to write JSON output")
    args = parser.parse_args()

    errors = []
    script_path = Path(__file__).resolve()
    floats, asserts, divs = check_ast_zero_zero_zero(script_path)
    self_raw = script_path.read_bytes()
    self_crlf = self_raw.count(b"\r\n")
    self_bare_cr = self_raw.replace(b"\r\n", b"").count(b"\r")
    ast_ok = (floats == 0 and asserts == 0 and divs == 0 and self_crlf == 0 and self_bare_cr == 0)
    if not ast_ok:
        errors.append(
            f"ast_or_eol_violation:floats={floats},asserts={asserts},divs={divs},crlf={self_crlf},bare_cr={self_bare_cr}"
        )

    repo_dir = Path(args.repo).resolve()
    audit_root = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes"
    )
    w79_dir = audit_root.joinpath("wave79")
    w79_rev_dir = w79_dir.joinpath("review")
    w82_dir = audit_root.joinpath("wave82")
    w82_src_dir = w82_dir.joinpath("source")
    w82_rev_dir = w82_dir.joinpath("review")

    # 1. Verify wave82/source/SHA256SUMS.txt (14 payload entries; 15 files total incl. manifest)
    src_res = verify_manifest(
        w82_src_dir, "SHA256SUMS.txt", EXPECTED_W82_SOURCE_ENTRIES, errors, "w82_source"
    )
    src_ok = bool(
        src_res["ok"]
        and src_res["total_files_incl_manifest"] == EXPECTED_W82_SOURCE_TOTAL_FILES
        and src_res["manifest_sha256"] == EXPECTED_W82_SOURCE_MANIFEST_SHA256
    )

    # 2. Verify wave82/review/SHA256SUMS.txt (71 payload entries; 72 files total incl. manifest)
    rev_res = verify_manifest(
        w82_rev_dir, "SHA256SUMS.txt", EXPECTED_W82_REVIEW_ENTRIES, errors, "w82_review"
    )
    rev_ok = bool(
        rev_res["ok"]
        and rev_res["total_files_incl_manifest"] == EXPECTED_W82_REVIEW_TOTAL_FILES
        and rev_res["manifest_sha256"] == EXPECTED_W82_REVIEW_MANIFEST_SHA256
    )

    # 3. Verify VERDICT.md and council/INTEGRITY.md governance assertions + git HEAD 035e23d & 914d211 base lineage
    verdict_path = w82_rev_dir.joinpath("VERDICT.md")
    integrity_path = w82_rev_dir.joinpath("council", "INTEGRITY.md")
    git_head = ""
    verdict_checks = {}
    integrity_checks = {}
    try:
        proc = subprocess.run(
            ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            git_head = proc.stdout.strip()
        need(verdict_path.is_file(), "missing_verdict_md")
        need(integrity_path.is_file(), "missing_integrity_md")
        verdict_text = verdict_path.read_text(encoding="utf-8")
        integrity_text = integrity_path.read_text(encoding="utf-8")

        verdict_checks = {
            "has_hold": "HOLD" in verdict_text,
            "has_pr2_hold": "**HOLD** draft PR #2" in verdict_text,
            "has_open": "OPEN" in verdict_text,
            "has_issues_open": "Issues #3/#4 OPEN" in verdict_text,
            "has_erdos203_open": "Erd\u0151s #203 remains open." in verdict_text,
            "has_base_lineage_914d211": EXPECTED_VERDICT_PINNED_BASE in verdict_text,
            "sha_matches_review_manifest": rev_res["entry_map"].get("VERDICT.md") == sha256_file(verdict_path),
        }
        integrity_checks = {
            "has_scoped_pass_not_release": "Scoped PASS, not a theorem release." in integrity_text,
            "has_base_lineage_914d211": EXPECTED_VERDICT_PINNED_BASE in integrity_text,
            "has_90_primes": "90 distinct row prime factors" in integrity_text,
            "has_100_nodes": "100 counts recursive certificate nodes" in integrity_text,
            "has_24_fixtures": "24/24 schema fixtures" in integrity_text,
            "has_issues_not_closed": "do not by themselves close #3/#4" in integrity_text,
            "sha_matches_review_manifest": rev_res["entry_map"].get("council/INTEGRITY.md") == sha256_file(integrity_path),
        }
    except (ValueError, OSError) as exc:
        errors.append(f"governance_error:{exc}")

    git_lineage_ok = bool(git_head == EXPECTED_HEAD_SHA and git_head.startswith(EXPECTED_HEAD_SHORT))
    if not git_lineage_ok:
        errors.append(f"git_head_mismatch:got={git_head}")
    gov_ok = bool(
        git_lineage_ok
        and len(verdict_checks) > 0
        and all(verdict_checks.values())
        and len(integrity_checks) > 0
        and all(integrity_checks.values())
    )
    if not gov_ok and git_lineage_ok:
        errors.append("governance_assertion_failed")

    # 4. Hygiene check across wave82/ and zero __pycache__ in repo
    w82_crlf = 0
    w82_bare_cr = 0
    w82_bytecode = 0
    repo_pycache = 0
    if repo_dir.is_dir():
        for p in repo_dir.rglob("__pycache__"):
            if p.is_dir():
                repo_pycache += 1
    if w82_dir.is_dir():
        for p in w82_dir.rglob("*"):
            if "__pycache__" in p.parts or p.suffix in (".pyc", ".pyo"):
                w82_bytecode += 1
                continue
            if p.is_file():
                raw = p.read_bytes()
                if b"\r\n" in raw:
                    w82_crlf += 1
                if b"\r" in raw.replace(b"\r\n", b""):
                    w82_bare_cr += 1
    hygiene_ok = bool(
        w82_dir.is_dir()
        and w82_crlf == 0
        and w82_bare_cr == 0
        and w82_bytecode == 0
        and repo_pycache == 0
    )
    if not hygiene_ok:
        errors.append(
            f"hygiene_violation:crlf={w82_crlf},bare_cr={w82_bare_cr},bytecode={w82_bytecode},repo_pycache={repo_pycache}"
        )

    # 5. Strict closed-key cert schema & 24/24 negative tamper tests (preserved from w82_t09)
    strict_cert_ok = False
    cert_stats = {}
    neg_rejected = []
    shipped_cert_path = w79_dir.joinpath("source", "w79_t07_residual_certs.json")
    regen_cert_path = w79_rev_dir.joinpath("certs", "regenerated-certificates.json")
    ledger_path = audit_root.joinpath(
        "wave77", "review", "residual", "residual-independent.log"
    )
    gen_path = audit_root.joinpath(
        "wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py"
    )
    try:
        need(shipped_cert_path.is_file(), "missing_shipped_cert")
        need(regen_cert_path.is_file(), "missing_regen_cert")
        need(ledger_path.is_file(), "missing_w77_ledger")
        need(gen_path.is_file(), "missing_w65_gen")

        shipped_raw = shipped_cert_path.read_bytes()
        regen_raw = regen_cert_path.read_bytes()
        shipped_sha = sha256_bytes(shipped_raw)
        regen_sha = sha256_bytes(regen_raw)
        need(shipped_sha == EXPECTED_CERT_SHA256, "shipped_cert_sha_mismatch")
        need(regen_sha == EXPECTED_CERT_SHA256, "regen_cert_sha_mismatch")
        need(shipped_raw == regen_raw, "shipped_vs_regen_byte_mismatch")
        need(sha256_file(ledger_path) == EXPECTED_W77_LEDGER_SHA256, "w77_ledger_sha_mismatch")
        need(sha256_file(gen_path) == EXPECTED_GEN_SHA256, "w65_gen_sha_mismatch")

        need(not mr64(341550071728321), "mr64_pseudoprime_1")
        need(not mr64(3825123056546413051), "mr64_pseudoprime_2")
        need(mr64(18446744073709551557), "mr64_largest_64bit_prime")

        logged_rows = [
            strict_json_loads(line)
            for line in ledger_path.read_text(encoding="utf-8").splitlines()
            if line.startswith("{")
        ]
        shipped_payload = strict_json_loads(shipped_raw.decode("utf-8"))
        cert_stats = validate_cert_payload(shipped_payload, logged_rows)
        need(cert_stats["rows"] == 45, "expected_45_rows")
        need(cert_stats["distinct_primes"] == 90, "expected_90_primes")
        need(cert_stats["small_primes_mr64"] == 79, "expected_79_small_primes")
        need(cert_stats["large_primes_pocklington"] == 11, "expected_11_large_primes")
        need(cert_stats["pocklington_tree_nodes"] == 100, "expected_100_pock_nodes")
        need(cert_stats["max_prime_bits"] == 166, "expected_max_prime_166_bits")
        need(cert_stats["max_row_bits"] == 371, "expected_max_row_371_bits")

        neg_rejected = run_negative_schema_tests(shipped_payload, logged_rows)
        need(len(neg_rejected) == 24, "expected_24_negative_schema_rejections")
        strict_cert_ok = True
    except (ValueError, KeyError, TypeError) as exc:
        errors.append(f"cert_schema_error:{exc}")

    checks = {
        "ast_0_0_0": bool(ast_ok),
        "strict_cert_schema_verified": bool(strict_cert_ok),
        "wave82_source_manifest_verified": bool(src_ok),
        "wave82_review_manifest_verified": bool(rev_ok),
        "wave82_governance_verified": bool(gov_ok),
        "wave82_hygiene_verified": bool(hygiene_ok),
    }

    elapsed_ms = int((time.monotonic() - t0) * 1000)
    status = "PASS" if (not errors and all(type(v) is bool and v is True for v in checks.values())) else "FAIL"
    out = {
        "track": "T09",
        "wave": 83,
        "status": status,
        "errors": errors,
        "runtime_ms": elapsed_ms,
        "repo_head": git_head,
        "repo_head_short": EXPECTED_HEAD_SHORT,
        "base_lineage": EXPECTED_VERDICT_PINNED_BASE,
        "base_lineage_short": EXPECTED_VERDICT_PINNED_BASE_SHORT,
        "ast_counts": {"floats": floats, "asserts": asserts, "divs": divs},
        "self_eol": {"crlf": self_crlf, "bare_cr": self_bare_cr},
        "script_sha256": sha256_bytes(self_raw),
        "cert_sha256": EXPECTED_CERT_SHA256,
        "cert_stats": cert_stats,
        "primes_certified": cert_stats.get("distinct_primes", 0),
        "pocklington_nodes": cert_stats.get("pocklington_tree_nodes", 0),
        "negative_schema_tests_rejected": len(neg_rejected),
        "negative_schema_tests": neg_rejected,
        "wave82_source_manifest": {
            "payload_entries": src_res["entries"],
            "verified": src_res["verified"],
            "total_files_incl_manifest": src_res["total_files_incl_manifest"],
            "manifest_sha256": src_res["manifest_sha256"],
            "missing": src_res["missing"],
            "extra": src_res["extra"],
            "mismatches": src_res["mismatches"],
        },
        "wave82_review_manifest": {
            "payload_entries": rev_res["entries"],
            "verified": rev_res["verified"],
            "total_files_incl_manifest": rev_res["total_files_incl_manifest"],
            "manifest_sha256": rev_res["manifest_sha256"],
            "missing": rev_res["missing"],
            "extra": rev_res["extra"],
            "mismatches": rev_res["mismatches"],
        },
        "governance": {
            "git_head": git_head,
            "verdict_pinned_base": EXPECTED_VERDICT_PINNED_BASE,
            "verdict_checks": verdict_checks,
            "integrity_checks": integrity_checks,
        },
        "hygiene": {
            "w82_crlf": w82_crlf,
            "w82_bare_cr": w82_bare_cr,
            "w82_bytecode": w82_bytecode,
            "repo_pycache": repo_pycache,
        },
        "checks": checks,
    }
    encoded = json.dumps(out, indent=2, sort_keys=False) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(encoded.encode("utf-8"))
    sys.stdout.write(encoded)
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
