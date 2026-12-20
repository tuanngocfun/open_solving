"""Validate and merge arithmetic replay ledgers. This does not rerun arithmetic."""
import hashlib
import json
from pathlib import Path
import sys

PIN = "154f35867edb9d6f09e5349f54a239982ddd33a3bb9394727a834e5e7266df0e"
S2 = 10**18

def require(condition, message):
    if not condition:
        raise ValueError(message)

def load(path):
    def reject(constant):
        raise ValueError(f"Non-finite JSON value: {constant}")
    def unique(pairs):
        out = dict(pairs)
        require(len(out) == len(pairs), "Duplicate JSON key")
        return out
    return json.loads(Path(path).read_bytes(), object_pairs_hook=unique, parse_constant=reject)

def ints(x, n):
    return isinstance(x, list) and len(x) == n and all(type(i) is int for i in x)

def key(r):
    require(all(type(r[k]) is int for k in ("idx", "t37", "worst_k", "worst_num"))
            and ints(r["rep"], 5) and ints(r["worst_split"], 3)
            and isinstance(r["mode"], str), "Malformed phase key")
    return tuple(r[k] for k in ("idx", "rep", "t37", "mode", "worst_k", "worst_num", "worst_split"))

def merge(manifest, shards):
    require(hashlib.sha256(Path(manifest).read_bytes()).hexdigest() == PIN, "Wrong manifest digest")
    m = load(manifest)
    require((m["N_tot"], m["LB"], m["k_range_direct"]) == (2400, 2401, [0, 49]), "Unexpected coverage")
    seen = {}
    n_brute = 0
    for path in shards:
        r = load(path)
        require(r["status"] == "PASS" and r["errors"] == [] and r["manifest_sha256"] == PIN
                and r["check_deps_sha256"] is True and r["canonical_576_check"] == "PASS", f"Invalid evidence: {path}")
        phases = r["per_phase"]
        ids = [p["idx"] for p in phases]
        require(ids == list(range(r["start"], r["end"])) and all(type(i) is int and 0 <= i < 576 for i in ids),
                f"Bad shard indices: {path}")
        require(len(phases) == r["phases_checked"] and len(phases) * 50 == r["cases_checked"] == r["cases_pass"],
                f"Bad counts: {path}")
        require(key(max(phases, key=lambda p: p["worst_num"])) == key(r["global_worst"]), f"Bad shard maximum: {path}")
        for p in phases:
            i = p["idx"]
            require(i not in seen, f"Duplicate phase {i}")
            require(p["n_pass_k"] == 50 and p["fail_ks"] == [] and p["discrepancies"] == [] and
                    type(p["worst_num"]) is int and 0 <= p["worst_num"] < S2 and
                    key(p) == key(m["entries"][i]), f"Invalid phase {i}")
            seen[i] = p
        brute_count = r["brute_top_k"]
        require(type(brute_count) is int and brute_count >= 0, f"Invalid brute count: {path}")
        expected = [p["idx"] for p in sorted(phases, key=lambda p: p["worst_num"], reverse=True)[:brute_count]]
        require([b["idx"] for b in r["brute_checks"]] == expected, f"Unexpected brute phase list: {path}")
        for b in r["brute_checks"]:
            require(type(b["idx"]) is int and b["idx"] in ids and type(b["k"]) is int
                    and b["k"] == seen[b["idx"]]["worst_k"] and b["match"] is True
                    and type(b["linear_val"]) is int and type(b["bf_val"]) is int
                    and b["linear_val"] == b["bf_val"] == seen[b["idx"]]["worst_num"]
                    and ints(b["bf_split"], 3) and min(b["bf_split"]) >= 0
                    and sum(b["bf_split"]) == 2400 - b["k"],
                    f"Bad brute reference: {path}")
        n_brute += len(r["brute_checks"])
    require(sorted(seen) == list(range(576)), "Incomplete phase coverage")
    worst = max(seen.values(), key=lambda p: p["worst_num"])
    require(key(worst) == key(m["reported_global_worst"]), "Global maximum mismatch")
    return {"phases": len(seen), "cases": len(seen) * 50, "worst": list(key(worst)), "brute_records": n_brute}

if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit("usage: check_shards.py MANIFEST REPORT [REPORT ...]")
    print(json.dumps(merge(sys.argv[1], sys.argv[2:]), indent=2))
