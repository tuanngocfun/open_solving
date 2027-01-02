"""Wave 85 Track T09: Cross-track reconciler & 871-pin verifier (AST 0/0/0)."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w85_gate_validator as gv

BASE_REL = "erdos-203/astra63-frontier/waves48-63-audit-notes"


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_json(path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _count_pycache(repo_root):
    count = 0
    for root, dirs, _files in os.walk(repo_root):
        if ".git" in dirs:
            dirs.remove(".git")
        for d in dirs:
            if d == "__pycache__":
                count = count + 1
    return count


def main():
    t0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--live-dir", default="/tmp")
    ap.add_argument("--pins-cache", default="/tmp/w85_pins_cache.json")
    args = ap.parse_args()

    errors = []
    t01 = _load_json(os.path.join(args.live_dir, "w85_t01_live.json"))
    t02 = _load_json(os.path.join(args.live_dir, "w85_t02_live.json"))
    t06 = _load_json(os.path.join(args.live_dir, "w85_t06_live.json"))
    t07 = _load_json(os.path.join(args.live_dir, "w85_t07_live.json"))

    # 1. GE100 35 + 522 == 557
    s1 = t01["w85_batch10_summary"]
    ge100_ok = (
        s1["prior_public_ge100_excluded"] == 25
        and s1["newly_excluded_count"] == 10
        and s1["cumulative_public_ge100_excluded"] == 35
        and s1["remaining_open_public_ge100"] == 522
        and (s1["cumulative_public_ge100_excluded"] + s1["remaining_open_public_ge100"] == 557)
        and t02["checks"]["public_ge100_count"] == 557
        and t06["ge100_census"]["rows_verified"] == 557
    )
    if not ge100_ok:
        errors.append("ge100 reconciliation failed")

    # 2. Census SHA-256 consistent across T01 & T02
    sha_ok = (
        t01["census_sha256"] == gv.EXPECTED_CENSUS_SHA256
        and t02["checks"]["census_sha256"] == gv.EXPECTED_CENSUS_SHA256
    )
    if not sha_ok:
        errors.append("census_sha256 mismatch between T01 and T02")

    # 3. 49240 occurrences consistent across T01, T02, T06
    occ_ok = (
        t01["checks"]["occurrences_49240"] is True
        and t02["checks"]["census_occurrences"] == 49240
        and t06["ge100_census"]["total_occurrences"] == 49240
    )
    if not occ_ok:
        errors.append("census_occurrences 49240 mismatch")

    # 4. Governance consistent across T01 and T07
    g1 = t01["governance"]
    g7 = t07["governance"]
    gov_ok = (
        g1["pr_2"] == "HOLD"
        and g7["pr_2"] == "HOLD"
        and g1["issue_3"] == "OPEN"
        and g7["issue_3"] == "OPEN"
        and g1["issue_4"] == "OPEN"
        and g7["issue_4"] == "OPEN"
        and g1["erdos_203_status"] == "OPEN"
        and g7["erdos_203"] == "OPEN"
        and g7["default_branch_head"] == gv.EXPECTED_DEFAULT_BRANCH_HEAD
        and g7["pr_2_head"] == gv.EXPECTED_REPO_HEAD
    )
    if not gov_ok:
        errors.append("governance mismatch between T01 and T07")

    # 5. Verify 871/871 transitive pins against repo
    pins_raw = _load_json(args.pins_cache)
    pins_map = pins_raw.get("pins", pins_raw) if isinstance(pins_raw, dict) else {}
    pins_verified = 0
    pin_mismatches = []
    if len(pins_map) != gv.EXPECTED_TRANSITIVE_PIN_COUNT:
        errors.append("expected 871 pins, got " + str(len(pins_map)))
    for rel, expected_sha in sorted(pins_map.items()):
        fp = os.path.join(args.repo, BASE_REL, rel)
        if not os.path.isfile(fp):
            pin_mismatches.append("missing:" + rel)
            continue
        actual_sha = _sha256_file(fp)
        if actual_sha != expected_sha:
            pin_mismatches.append("mismatch:" + rel)
            continue
        pins_verified = pins_verified + 1
    pins_ok = (pins_verified == gv.EXPECTED_TRANSITIVE_PIN_COUNT) and (len(pin_mismatches) == 0)
    if not pins_ok:
        errors.append("pin verification failed: " + str(pins_verified) + " ok, " + str(len(pin_mismatches)) + " bad")

    # 6. Repo HEAD & zero __pycache__
    proc = subprocess.run(["git", "-C", args.repo, "rev-parse", "HEAD"], capture_output=True, text=True, check=False)
    repo_head = proc.stdout.strip()
    if repo_head != gv.EXPECTED_REPO_HEAD:
        errors.append("unexpected repo HEAD: " + repo_head)
    pycache_count = _count_pycache(args.repo)
    pycache_ok = pycache_count == 0
    if not pycache_ok:
        errors.append("found __pycache__ dirs: " + str(pycache_count))

    # 7. Gate label non-RELEASE
    gate_label = gv.EXPECTED_GATE_LABEL
    label_ok = "RELEASE" not in gate_label
    if not label_ok:
        errors.append("gate label must not contain RELEASE")

    ok = len(errors) == 0
    out = {
        "track": "T09",
        "status": "PASS" if ok else "FAIL",
        "elapsed_ms": int((time.monotonic() - t0) * 1000),
        "gate_label": gate_label,
        "repo_head": repo_head,
        "transitive_pins_verified": pins_verified,
        "pin_mismatches": pin_mismatches[:20],
        "pycache_count": pycache_count,
        "checks": {
            "ge100_35_plus_522_eq_557": ge100_ok,
            "census_sha256_consistent_t01_t02": sha_ok,
            "census_49240_consistent_t01_t02_t06": occ_ok,
            "governance_consistent_t01_t07": gov_ok,
            "transitive_pins_871_of_871_verified": pins_ok,
            "zero_pycache_in_repo": pycache_ok,
            "gate_label_non_release": label_ok,
        },
        "errors": errors,
        "skipped": [],
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
