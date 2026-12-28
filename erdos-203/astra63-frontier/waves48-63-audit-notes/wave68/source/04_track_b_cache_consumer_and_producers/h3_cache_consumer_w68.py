#!/usr/bin/env python3
"""Wave 68 Track B3: Integrated Fail-Closed H3 Historical Cache Consumer (real 6-field schema
[row, [a,b,c,d], q, m, status, dets], 48 rows / 511 tested / 218 live) + 19 negative fixtures.
AST 0/0/0: zero floats, zero bare asserts, zero true-division operators.
"""
import ast
import copy
import hashlib
import json
import math
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path

PIN_W66_CACHE_SHA256 = "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd"
HEX64_RE = re.compile(r"^[0-9a-f]{64}\Z")
ALLOWED_STATUS = {
    "LIVE_LOW_RK1",
    "LIVE_LOW_RK3",
    "LIVE_LOW_RK4",
    "LIVE_Q_ZERO",
    "LIVE_W4_FREE",
    "LIVE_W6_SURV",
    "W4_ELIM",
    "W6_ELIM",
    "W6_ELIM_FQ",
}
EXPECTED_LIVE_COUNTS = {
    "LIVE_LOW_RK1": 172,
    "LIVE_LOW_RK3": 2,
    "LIVE_LOW_RK4": 22,
    "LIVE_Q_ZERO": 2,
    "LIVE_W4_FREE": 6,
    "LIVE_W6_SURV": 14,
}


def _unique_pairs_hook(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError(f"Duplicate JSON key: {k}")
        obj[k] = v
    return obj


def _bad_constant(val):
    raise ValueError(f"Disallowed JSON constant: {val}")


def _is_strict_int(x):
    return type(x) is int


def load_pinned_w66_cache(path, expected_sha256=PIN_W66_CACHE_SHA256):
    if not isinstance(expected_sha256, str) or not HEX64_RE.fullmatch(expected_sha256):
        raise ValueError("Invalid expected_sha256 format")
    p = Path(path)
    if not p.is_file():
        raise ValueError(f"Cache file missing: {p}")
    raw = p.read_bytes()
    if not raw:
        raise ValueError("Zero-byte cache file")
    got_sha = hashlib.sha256(raw).hexdigest()
    if got_sha != expected_sha256:
        raise ValueError(f"Cache SHA-256 mismatch: got {got_sha}")
    data = json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=_unique_pairs_hook,
        parse_constant=_bad_constant,
    )
    if not isinstance(data, dict) or set(data.keys()) != {"tested", "live"}:
        raise ValueError("Root keys must be exactly {'tested', 'live'}")
    tested = data["tested"]
    live = data["live"]
    if not isinstance(tested, list) or not isinstance(live, list):
        raise ValueError("'tested' and 'live' must be lists")
    if len(tested) != 511 or len(live) != 218:
        raise ValueError(f"Unexpected cardinalities: tested={len(tested)} live={len(live)}")

    seen_keys = set()
    row_shapes = {}
    for idx, entry in enumerate(tested):
        if not isinstance(entry, list) or len(entry) != 6:
            raise ValueError(f"tested[{idx}] must be a 6-element list")
        row_id, shape, q, m, status, dets = entry
        if not (_is_strict_int(row_id) and _is_strict_int(q) and _is_strict_int(m)):
            raise ValueError(f"tested[{idx}] row/q/m must be strict ints")
        if not (1 <= row_id <= 48):
            raise ValueError(f"tested[{idx}] row_id out of range 1..48")
        if not isinstance(shape, list) or len(shape) != 4 or not all(_is_strict_int(v) for v in shape):
            raise ValueError(f"tested[{idx}] shape must be 4 strict ints")
        a, b, c, d = shape
        if c + d != a + b - 2 or a < 1 or b < 1 or c < 1 or d < 1:
            raise ValueError(f"tested[{idx}] invalid sharp tuple")
        if row_id in row_shapes and row_shapes[row_id] != tuple(shape):
            raise ValueError(f"tested[{idx}] inconsistent shape for row {row_id}")
        row_shapes[row_id] = tuple(shape)
        if q <= 2 or q % 2 == 0:
            raise ValueError(f"tested[{idx}] q must be odd > 2")
        if not (1 < m < q):
            raise ValueError(f"tested[{idx}] m must satisfy 1 < m < q")
        if status not in ALLOWED_STATUS:
            raise ValueError(f"tested[{idx}] disallowed status {status}")
        if not isinstance(dets, str):
            raise ValueError(f"tested[{idx}] dets must be str")
        key = (row_id, q, m)
        if key in seen_keys:
            raise ValueError(f"Duplicate (row, q, m) key: {key}")
        seen_keys.add(key)

    if len(row_shapes) != 48:
        raise ValueError(f"Expected 48 distinct rows, got {len(row_shapes)}")

    expected_live = [e for e in tested if not e[4].startswith("W")]
    if live != expected_live:
        raise ValueError("'live' projection mismatch against 'tested'")
    live_counts = Counter(e[4] for e in live)
    if dict(live_counts) != EXPECTED_LIVE_COUNTS:
        raise ValueError(f"Unexpected live subgroup counts: {dict(live_counts)}")
    return {"tested": tested, "live": live, "rows": row_shapes}


def feed_h3_census_pipeline(validated_cache):
    records = []
    for row_id, shape, q, m, status, dets in validated_cache["tested"]:
        a, b, c, d = shape
        k0 = 0
        for j in range(d + 1):
            k0 = (k0 + math.comb(a - 1, d - j) * math.comb(b - 1, j) * pow(m, j, q)) % q
        det_m1 = (c * d * (m - 1)) % q
        records.append({
            "row": row_id,
            "shape": tuple(shape),
            "q": q,
            "m": m,
            "k0_mod_q": k0,
            "det_m1_mod_q": det_m1,
            "centering_ok": (a % q != 0) and (b % q != 0) and (det_m1 != 0),
            "hist_status": status,
        })
    return records


def run_negative_fixtures(authentic_path):
    raw_bytes = Path(authentic_path).read_bytes()
    base_data = json.loads(raw_bytes.decode("utf-8"))
    rejected = 0
    total = 0

    def expect_reject(name, payload_bytes=None, digest=None, missing=False):
        nonlocal rejected, total
        total += 1
        with tempfile.TemporaryDirectory() as td:
            fp = Path(td).joinpath("fixture.json")
            if not missing:
                fp.write_bytes(payload_bytes)
            exp = digest if digest is not None else hashlib.sha256(payload_bytes).hexdigest()
            try:
                load_pinned_w66_cache(fp, expected_sha256=exp)
            except ValueError:
                rejected += 1
                return
            raise RuntimeError(f"Negative fixture unexpectedly accepted: {name}")

    # 1. Wrong W67 3-field layout
    bad = copy.deepcopy(base_data)
    bad["tested"][0] = [1, 13, 2, "W4_ELIM", "rk", "extra"]
    expect_reject("wrong_schema_w67_layout", json.dumps(bad).encode("utf-8"))

    # 2. Duplicate tested entry
    bad = copy.deepcopy(base_data)
    bad["tested"][1] = copy.deepcopy(bad["tested"][0])
    expect_reject("duplicate_tested", json.dumps(bad).encode("utf-8"))

    # 3. Wrong row ID
    bad = copy.deepcopy(base_data)
    bad["tested"][0][0] = 49
    expect_reject("wrong_row_id", json.dumps(bad).encode("utf-8"))

    # 4. Malformed sharp tuple
    bad = copy.deepcopy(base_data)
    bad["tested"][0][1] = [4, 11, 10, 4]
    expect_reject("malformed_sharp_tuple", json.dumps(bad).encode("utf-8"))

    # 5. Bool in int field
    bad = copy.deepcopy(base_data)
    bad["tested"][0][0] = True
    expect_reject("wrong_bool_field", json.dumps(bad).encode("utf-8"))

    # 6. Invalid slope m=1
    bad = copy.deepcopy(base_data)
    bad["tested"][0][3] = 1
    expect_reject("invalid_slope_m_eq_1", json.dumps(bad).encode("utf-8"))

    # 7. Omitted live
    bad = copy.deepcopy(base_data)
    bad["live"] = bad["live"][:-1]
    expect_reject("omitted_live", json.dumps(bad).encode("utf-8"))

    # 8. Duplicated live
    bad = copy.deepcopy(base_data)
    bad["live"][-1] = copy.deepcopy(bad["live"][0])
    expect_reject("duplicated_live", json.dumps(bad).encode("utf-8"))

    # 9. Forged live status
    bad = copy.deepcopy(base_data)
    bad["live"][0][4] = "LIVE_FORGED"
    expect_reject("forged_live_status", json.dumps(bad).encode("utf-8"))

    # 10. Wrong detail type
    bad = copy.deepcopy(base_data)
    bad["tested"][0][5] = 123
    expect_reject("wrong_detail_type", json.dumps(bad).encode("utf-8"))

    # 11. Empty JSON hash-pinned
    expect_reject("empty_json_hash_pinned", b"{}")

    # 12. Zero-byte file
    expect_reject("zero_byte_file", b"")

    # 13. Duplicate JSON key
    expect_reject("duplicate_json_key", b'{"tested": [], "tested": [], "live": []}')

    # 14. Non-JSON constant NaN
    expect_reject("non_json_constant_nan", b'{"tested": [NaN], "live": []}')

    # 15. Wrong external digest
    expect_reject("wrong_external_digest", raw_bytes, digest="0" * 64)

    # 16. Unpinned empty hash
    expect_reject("unpinned_empty_hash", raw_bytes, digest="")

    # 17. Digest trailing newline
    expect_reject("digest_trailing_newline", raw_bytes, digest=PIN_W66_CACHE_SHA256 + "\n")

    # 18. Missing file
    expect_reject("missing_file", b"", digest=PIN_W66_CACHE_SHA256, missing=True)

    # 19. Trailing space tamper against real pin
    expect_reject("trailing_space_tamper", raw_bytes + b" ", digest=PIN_W66_CACHE_SHA256)

    return rejected, total


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: h3_cache_consumer_w68.py <historical_cache_w66.json>")
    cache_path = Path(sys.argv[1])

    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    n_float = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float))
    n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    n_div = sum(1 for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))
    if n_float or n_assert or n_div:
        raise RuntimeError(f"AST hygiene failed: {n_float}/{n_assert}/{n_div}")

    validated = load_pinned_w66_cache(cache_path)
    records = feed_h3_census_pipeline(validated)
    k0_zero = [r for r in records if r["k0_mod_q"] == 0]
    k0_zero_hist_live = [r for r in k0_zero if not r["hist_status"].startswith("W")]
    rej, tot = run_negative_fixtures(cache_path)

    print("AST_HYGIENE: 0/0/0 PASS")
    print(f"CACHE_LOAD_AND_FEED: rows={len(validated['rows'])} pairs={len(records)} live={len(validated['live'])} K0==0={len(k0_zero)} K0==0_hist_live={len(k0_zero_hist_live)}")
    print(f"NEGATIVE_FIXTURES: {rej}/{tot} REJECTED (fail-closed)")
    print("H3_CACHE_CONSUMER_SUMMARY: PASS | Erdos_203=OPEN")


if __name__ == "__main__":
    main()
