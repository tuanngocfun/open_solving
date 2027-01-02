#!/usr/bin/env python3
"""Wave 67 Issue #4: Fail-Closed Pinned H3 Cache Loader.

Fixes the unpinned/empty --cache-json defect caught in ff87291 VERDICT.md.
Enforces:
  - Regular non-empty file existence (never silent fallthrough on missing file).
  - Exact 64-char lowercase hex SHA-256 pinning.
  - Duplicate-key-free JSON object with 'tested' and 'live' lists.
  - Exact distinct row count (48) and tested pair count (511), zero duplicate (row, q, m).

AST hygiene: 0 float literals, 0 bare asserts, 0 true-division operators.
"""

import hashlib
import json
import re
import tempfile
from pathlib import Path

HEX64_RE = re.compile(r"^[0-9a-f]{64}$")


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def unique_pairs_hook(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError(f"Duplicate JSON key: {k}")
        obj[k] = v
    return obj


def load_pinned_h3_cache(cache_path, expected_sha256, expected_rows=48, expected_pairs=511, expected_live=None):
    require(isinstance(expected_sha256, str) and bool(HEX64_RE.match(expected_sha256)),
            "expected_sha256 must be a pinned 64-char lowercase hex SHA-256 digest")
    p = Path(cache_path)
    require(p.is_file(), f"Cache file missing or not a regular file: {p}")
    raw = p.read_bytes()
    require(len(raw) > 0, f"Cache file is empty: {p}")
    digest = hashlib.sha256(raw).hexdigest()
    require(digest == expected_sha256, f"Cache SHA-256 mismatch: expected={expected_sha256}, actual={digest}")
    data = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_pairs_hook)
    require(isinstance(data, dict), "Cache JSON root must be an object")
    require("tested" in data and "live" in data, "Cache JSON missing 'tested' or 'live'")
    tested = data["tested"]
    live = data["live"]
    require(isinstance(tested, list) and isinstance(live, list), "'tested' and 'live' must be lists")

    seen_keys = set()
    rows = set()
    for idx, entry in enumerate(tested):
        require(isinstance(entry, list) and len(entry) == 6, f"tested[{idx}] must be 6-element list")
        row_id, q_val, m_val = entry[0], entry[1], entry[2]
        require(isinstance(row_id, int) and isinstance(q_val, int) and isinstance(m_val, int),
                f"tested[{idx}] row/q/m must be ints")
        key = (row_id, q_val, m_val)
        require(key not in seen_keys, f"Duplicate (row, q, m) key in cache: {key}")
        seen_keys.add(key)
        rows.add(row_id)

    require(len(rows) == expected_rows, f"Cache row count mismatch: expected={expected_rows}, actual={len(rows)}")
    require(len(tested) == expected_pairs, f"Cache pair count mismatch: expected={expected_pairs}, actual={len(tested)}")
    if expected_live is not None:
        require(len(live) == expected_live, f"Cache live count mismatch: expected={expected_live}, actual={len(live)}")
    return {"sha256": digest, "rows": len(rows), "pairs": len(tested), "live": len(live), "data": data}


def selftest():
    with tempfile.TemporaryDirectory(prefix="w67_cache_") as td:
        base = Path(td)
        # Build valid synthetic 48-row, 511-pair cache
        tested = []
        idx = 0
        for r in range(1, 49):
            cnt = 11 if r <= 31 else 10
            for j in range(cnt):
                tested.append([r, 1000 + idx, 2 + j, "OK", 0, 0])
                idx += 1
        require(len(tested) == 511, "fixture count")
        valid_obj = {"tested": tested, "live": tested[:48]}
        valid_bytes = json.dumps(valid_obj).encode("utf-8")
        valid_sha = hashlib.sha256(valid_bytes).hexdigest()
        valid_path = base.joinpath("valid.json")
        valid_path.write_bytes(valid_bytes)

        res = load_pinned_h3_cache(valid_path, valid_sha, 48, 511, 48)
        print(f"PASS valid_pinned_cache: rows={res['rows']} pairs={res['pairs']} live={res['live']}")

        neg_cases = []
        # 1. missing file
        neg_cases.append(("missing_file", lambda: load_pinned_h3_cache(base.joinpath("missing.json"), valid_sha)))
        # 2. empty JSON even if hash pinned
        empty_bytes = json.dumps({"tested": [], "live": []}).encode("utf-8")
        empty_sha = hashlib.sha256(empty_bytes).hexdigest()
        empty_path = base.joinpath("empty.json")
        empty_path.write_bytes(empty_bytes)
        neg_cases.append(("empty_json_even_if_hash_pinned", lambda: load_pinned_h3_cache(empty_path, empty_sha)))
        # 3. wrong SHA-256 pin
        neg_cases.append(("wrong_sha256_pin", lambda: load_pinned_h3_cache(valid_path, "0" * 64)))
        # 4. unpinned empty hash string
        neg_cases.append(("unpinned_hash_empty_str", lambda: load_pinned_h3_cache(valid_path, "")))
        # 5. wrong pair count (510)
        bad_bytes = json.dumps({"tested": tested[:510], "live": []}).encode("utf-8")
        bad_sha = hashlib.sha256(bad_bytes).hexdigest()
        bad_path = base.joinpath("pairs510.json")
        bad_path.write_bytes(bad_bytes)
        neg_cases.append(("wrong_pair_count_510", lambda: load_pinned_h3_cache(bad_path, bad_sha)))

        rejected = 0
        for name, fn in neg_cases:
            try:
                fn()
            except ValueError as exc:
                print(f"PASS {name}: {exc}")
                rejected += 1
            else:
                raise RuntimeError(f"Negative test {name} unexpectedly passed!")
        print(f"CACHE_SELFTEST_SUMMARY: {rejected}/{len(neg_cases)} negative cases rejected")


if __name__ == "__main__":
    selftest()
