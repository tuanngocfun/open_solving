#!/usr/bin/env python3
"""Wave 20A-09 Clean Release Bundle Verification Harness.

Validates `release_manifest_v20.json` against the on-disk Wave 16-19 packages:
1. Verifies every artifact carries exact status == "RELEASE".
2. Verifies SHA-256 and byte size of every file on disk.
3. Verifies exact Pure/Cube metadata separation (no cross-domain leakage).
4. Verifies artifact-specific invariants:
   - (a) Pure i_p <= 2 Repaired Path I: 576 phases, min(max_pass_N) == 16651 (LB >= 16,652).
   - (b) Pure i_p <= 3 Wave 16 Path G: 576 phases, min(max_pass_N) == 10168 (LB >= 10,169).
   - (c) Unconditional Cube 225k + p=37: W19A-06 40,000/40,000 + W18A-03 83,268/83,268
         + W18A-02 64/64 canonical K_37 orbits (192 suborbits), LB = 8,841, credit = 0.
   - (d) Unified 100% Pure-Integer-Ball Global B0b: exact prime partition of [29, 15187)
         has 1,763 primes with 0 gaps, 0 overlaps, 0 extras; W19A-08 suffix cutoffs
         prefix=101 -> q_0=15,187, prefix=1009 -> q_0=14,159 (<0.10) and 35,753 (<0.05);
         and global RatScarf sum == 3.068630 (rounded to 6 dp).
   - (e) W19A-05 Joint(5,7) exact dual-LP certificates: 2,016 vars, 9 delta rows,
         t2=t3=0 extremality disproved, best overall delta == 3/5.

Zero bare `assert` statements. Exits 0 only if all checks PASS; exits 1 otherwise.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n == 2:
        return True
    if n % 2 == 0:
        return False
    divisor = 3
    while divisor * divisor <= n:
        if n % divisor == 0:
            return False
        divisor += 2
    return True


def expected_primes_in_range(lo: int, hi_exclusive: int) -> List[int]:
    return [n for n in range(lo, hi_exclusive) if is_prime(n)]


def check_file_hashes(
    root: Path, files: List[Dict[str, Any]], errors: List[str]
) -> int:
    verified = 0
    for entry in files:
        rel_path = entry.get("rel_path", "")
        expected_sha = entry.get("sha256", "")
        expected_size = entry.get("size_bytes")
        full_path = root / rel_path
        if not rel_path or not full_path.is_file():
            errors.append(f"MISSING FILE: {rel_path}")
            continue
        actual_size = full_path.stat().st_size
        if expected_size is not None and actual_size != expected_size:
            errors.append(
                f"SIZE MISMATCH: {rel_path} actual={actual_size} expected={expected_size}"
            )
            continue
        actual_sha = sha256_file(full_path)
        if actual_sha != expected_sha:
            errors.append(
                f"SHA256 MISMATCH: {rel_path} actual={actual_sha} expected={expected_sha}"
            )
            continue
        verified += 1
    return verified


def check_domain_separation(
    artifact: Dict[str, Any], errors: List[str]
) -> None:
    family = artifact.get("family", "")
    domain = artifact.get("domain_separation", "")
    expected = artifact.get("expected", {})
    rel_paths_text = " ".join(f.get("rel_path", "").lower() for f in artifact.get("files", []))
    title_text = str(artifact.get("title", "")).lower()

    if family in ("pure", "pure_global_b0b"):
        if domain != "PURE_NONCUBE":
            errors.append(f"DOMAIN VIOLATION: pure artifact has domain_separation={domain!r}")
        for tok in expected.get("forbidden_cube_tokens", []):
            tok_l = tok.lower()
            if tok_l in rel_paths_text or tok_l in title_text:
                errors.append(
                    f"PURE/CUBE LEAKAGE: forbidden token {tok!r} found in pure artifact metadata/paths"
                )
    elif family == "cube":
        if domain != "CUBE_ONLY":
            errors.append(f"DOMAIN VIOLATION: cube artifact has domain_separation={domain!r}")
        for tok in expected.get("forbidden_pure_tokens", []):
            tok_l = tok.lower()
            if tok_l in rel_paths_text or tok_l in title_text:
                errors.append(
                    f"CUBE/PURE LEAKAGE: forbidden token {tok!r} found in cube artifact metadata/paths"
                )
    else:
        errors.append(f"UNKNOWN FAMILY: {family!r}")


def verify_pure_ledger_artifact(
    root: Path, artifact: Dict[str, Any], errors: List[str], notes: List[str]
) -> None:
    exp = artifact.get("expected", {})
    ledger_path = root / exp.get("ledger_file", "")
    if not ledger_path.is_file():
        errors.append(f"MISSING LEDGER: {ledger_path}")
        return
    rows = [json.loads(line) for line in ledger_path.read_text().splitlines() if line.strip()]
    exp_count = exp.get("phase_count")
    if len(rows) != exp_count:
        errors.append(f"PHASE COUNT MISMATCH: actual={len(rows)} expected={exp_count}")
        return
    phases = [r.get("phase") for r in rows]
    if len(set(phases)) != exp_count or sorted(phases) != list(range(exp_count)):
        errors.append(f"PHASE INDEX SET INVALID: unique={len(set(phases))} expected=0..{exp_count - 1}")
        return
    max_passes = [r.get("max_pass_N") for r in rows]
    if any(v is None for v in max_passes):
        errors.append("MISSING max_pass_N in one or more ledger rows")
        return
    min_max_pass = min(max_passes)
    exp_min_max_pass = exp.get("min_max_pass_N")
    if min_max_pass != exp_min_max_pass:
        errors.append(
            f"MIN max_pass_N MISMATCH: actual={min_max_pass} expected={exp_min_max_pass}"
        )
        return
    notes.append(f"phases={len(rows)}, min(max_pass_N)={min_max_pass}, LB={min_max_pass + 1}")


def verify_cube_artifact(
    root: Path, artifact: Dict[str, Any], errors: List[str], notes: List[str]
) -> None:
    exp = artifact.get("expected", {})

    # W19A-06: e <= 40,000 GMP cofactor report
    w19a06 = json.loads((root / exp["w19a06_report"]).read_text())
    if w19a06.get("overall_status") != "PASS":
        errors.append(f"W19A-06 overall_status={w19a06.get('overall_status')!r} != 'PASS'")
    s06 = w19a06.get("summary", {})
    for key, exp_key in [
        ("checked", "w19a06_checked"),
        ("passed", "w19a06_passed"),
        ("failed", "w19a06_failed"),
        ("missing_primes", "w19a06_missing_primes"),
        ("prime_checks_passed", "w19a06_prime_checks_passed"),
    ]:
        if s06.get(key) != exp[exp_key]:
            errors.append(f"W19A-06 {key}: actual={s06.get(key)} expected={exp[exp_key]}")

    # W18A-03: (40,000, 225,000] GMP cofactor report
    w18a03 = json.loads((root / exp["w18a03_report"]).read_text())
    comb = w18a03.get("verification_runs", {}).get("combined_universal_40k_225k", {})
    if comb.get("status") != "PASS":
        errors.append(f"W18A-03 combined status={comb.get('status')!r} != 'PASS'")
    for key, exp_key in [
        ("checked", "w18a03_checked"),
        ("passed", "w18a03_passed"),
        ("failed", "w18a03_failed"),
    ]:
        if comb.get(key) != exp[exp_key]:
            errors.append(f"W18A-03 {key}: actual={comb.get(key)} expected={exp[exp_key]}")

    # W18A-02: 64/64 canonical K_37 orbits, honest unconditional LB = 8,841
    w18a02 = json.loads((root / exp["w18a02_cert"]).read_text())
    if w18a02.get("family") != exp["w18a02_family"]:
        errors.append(
            f"W18A-02 family mismatch: actual={w18a02.get('family')!r} expected={exp['w18a02_family']!r}"
        )
    if w18a02.get("unconditional_lower_bound") != exp["w18a02_unconditional_lb"]:
        errors.append(
            f"W18A-02 unconditional_lower_bound: actual={w18a02.get('unconditional_lower_bound')} "
            f"expected={exp['w18a02_unconditional_lb']}"
        )
    if w18a02.get("reserved_anchor_credit") != exp["w18a02_reserved_anchor_credit"]:
        errors.append(
            f"W18A-02 reserved_anchor_credit: actual={w18a02.get('reserved_anchor_credit')} "
            f"expected={exp['w18a02_reserved_anchor_credit']}"
        )
    replay = w18a02.get("independent_replay", {})
    if replay.get("canonical_orbits_replayed") != exp["w18a02_canonical_orbits_replayed"]:
        errors.append(
            f"W18A-02 canonical_orbits_replayed: actual={replay.get('canonical_orbits_replayed')} "
            f"expected={exp['w18a02_canonical_orbits_replayed']}"
        )
    if replay.get("suborbits_verified_via_ker37") != exp["w18a02_suborbits_verified"]:
        errors.append(
            f"W18A-02 suborbits_verified_via_ker37: actual={replay.get('suborbits_verified_via_ker37')} "
            f"expected={exp['w18a02_suborbits_verified']}"
        )
    if not errors:
        notes.append(
            f"W19A-06={s06.get('passed')}/{s06.get('checked')}, "
            f"W18A-03={comb.get('passed')}/{comb.get('checked')}, "
            f"W18A-02={replay.get('canonical_orbits_replayed')} canonical/"
            f"{replay.get('suborbits_verified_via_ker37')} suborbits, LB={w18a02.get('unconditional_lower_bound')}"
        )


def verify_global_b0b_artifact(
    root: Path, artifact: Dict[str, Any], errors: List[str], notes: List[str]
) -> None:
    exp = artifact.get("expected", {})
    expected_primes = expected_primes_in_range(29, 15187)
    seen_list: List[int] = []
    seen_set: Set[int] = set()
    overlaps: List[Tuple[int, str]] = []

    for band in exp.get("prime_partition_bands", []):
        name = band["name"]
        data = json.loads((root / band["file"]).read_text())
        rows = data.get(band["rows_key"], [])
        qs = [int(r["q"]) for r in rows]
        if len(qs) != band["expected_count"]:
            errors.append(
                f"BAND COUNT MISMATCH [{name}]: actual={len(qs)} expected={band['expected_count']}"
            )
        if not qs or min(qs) != band["min_q"] or max(qs) != band["max_q"]:
            errors.append(
                f"BAND RANGE MISMATCH [{name}]: actual=[{min(qs) if qs else None}, "
                f"{max(qs) if qs else None}] expected=[{band['min_q']}, {band['max_q']}]"
            )
        for q in qs:
            if not is_prime(q):
                errors.append(f"NON-PRIME IN BAND [{name}]: {q}")
            if q in seen_set:
                overlaps.append((q, name))
            seen_set.add(q)
            seen_list.append(q)

    gaps = sorted(set(expected_primes) - seen_set)
    extras = sorted(seen_set - set(expected_primes))
    if len(seen_list) != exp["total_band_primes"]:
        errors.append(
            f"TOTAL PRIME COUNT MISMATCH: actual={len(seen_list)} expected={exp['total_band_primes']}"
        )
    if gaps:
        errors.append(f"PRIME PARTITION GAPS ({len(gaps)}): sample={gaps[:10]}")
    if extras:
        errors.append(f"PRIME PARTITION EXTRAS ({len(extras)}): sample={extras[:10]}")
    if overlaps:
        errors.append(f"PRIME PARTITION OVERLAPS ({len(overlaps)}): sample={overlaps[:10]}")

    # Suffix checks (W19A-08)
    w19a08 = json.loads((root / exp["suffix_file"]).read_text())
    m385_cut = w19a08.get("cutoffs", {}).get("M=385", {})
    q0_101 = m385_cut.get("101", {}).get("cutoff_lt_0_10", {}).get("q0_prime")
    q0_1009_10 = m385_cut.get("1009", {}).get("cutoff_lt_0_10", {}).get("q0_prime")
    q0_1009_05 = m385_cut.get("1009", {}).get("cutoff_lt_0_05", {}).get("q0_prime")
    if q0_101 != exp["suffix_prefix101_q0_lt_0_10"]:
        errors.append(
            f"W19A-08 prefix=101 q0 (<0.10): actual={q0_101} expected={exp['suffix_prefix101_q0_lt_0_10']}"
        )
    if q0_1009_10 != exp["suffix_prefix1009_q0_lt_0_10"]:
        errors.append(
            f"W19A-08 prefix=1009 q0 (<0.10): actual={q0_1009_10} expected={exp['suffix_prefix1009_q0_lt_0_10']}"
        )
    if q0_1009_05 != exp["suffix_prefix1009_q0_lt_0_05"]:
        errors.append(
            f"W19A-08 prefix=1009 q0 (<0.05): actual={q0_1009_05} expected={exp['suffix_prefix1009_q0_lt_0_05']}"
        )

    # Recompute unified global B0b RatScarf total (W18A-05 head + W19A-01..04 + suffix>=15187)
    w17a04 = json.loads((root / "wave17_pkg/03_cardinality_free_wave17/w17a04_head_results.json").read_text())
    w18a05 = json.loads((root / "wave18_pkg/02_division2_explorations/w18a05_joint_q57_results.json").read_text())
    w19a01 = json.loads((root / "wave19_pkg/W19A-01/w19a01_heavy16_d2d4_results.json").read_text())
    w19a02 = json.loads((root / "wave19_pkg/W19A-02/w19a02_midband_101_500_results.json").read_text())
    w19a03 = json.loads((root / "wave19_pkg/W19A-03/w19a03_midband_500_2000_results.json").read_text())
    w19a04 = json.loads((root / "wave19_pkg/W19A-04/w19a04_upper_mid_results.json").read_text())

    scale_s = int(exp["scale_S"])
    head_w18 = (
        w17a04["uniform_schedule_dmax5000"]["new_best_sum_f"]
        - w18a05["w17a04_baselines"]["uniform_015_q5_plus_q7"]
        + w18a05["certified_all_offset_scarf_table"][0]["scarf_certified_all_offsets_f"]
    )
    suffix_15187 = int(m385_cut["101"]["cutoff_lt_0_10"]["val_at_q0_ceil_1e12"]) * (10 ** 12)
    q_ge_29_s = (
        int(w19a01["totals"]["w19_d2d4_rat_scarf_hi_S"])
        + int(w19a02["summary"]["d2d4_ratscarf_hi_S"])
        + int(w19a03["summary"]["stg_pg_dir_global_hi_S"])
        + int(w19a04["summary_2000_10000"]["final_S"])
        + int(w19a04["summary_10000_15187"]["final_S"])
        + suffix_15187
    )
    grand_total = head_w18 + (q_ge_29_s / scale_s)
    grand_total_ceil_6dp = f"{math.ceil(grand_total * 1_000_000) / 1_000_000:.6f}"
    if grand_total_ceil_6dp != exp["expected_grand_total_ratscarf_6dp"]:
        errors.append(
            f"GLOBAL B0b TOTAL MISMATCH: ceil_6dp={grand_total_ceil_6dp} "
            f"(exact={grand_total:.12f}) expected={exp['expected_grand_total_ratscarf_6dp']}"
        )

    notes.append(
        f"primes={len(seen_list)}/1763 (gaps={len(gaps)}, overlaps={len(overlaps)}, extras={len(extras)}), "
        f"suffix_q0(p=1009)={q0_1009_10}/{q0_1009_05}, "
        f"exact={grand_total:.9f}, ceil_6dp={grand_total_ceil_6dp}"
    )


def verify_joint_q57_artifact(
    root: Path, artifact: Dict[str, Any], errors: List[str], notes: List[str]
) -> None:
    exp = artifact.get("expected", {})
    data = json.loads((root / exp["results_file"]).read_text())
    lp = data.get("certified_all_offset_5group_lp", {})
    if lp.get("num_vars") != exp["num_vars"]:
        errors.append(f"W19A-05 num_vars: actual={lp.get('num_vars')} expected={exp['num_vars']}")
    table = lp.get("table", [])
    if len(table) != exp["table_len"]:
        errors.append(f"W19A-05 table len: actual={len(table)} expected={exp['table_len']}")
    adv = data.get("adversarial_search_t2_t3", {})
    if adv.get("t2_t3_zero_is_globally_extremal") is not exp["t2_t3_zero_is_globally_extremal"]:
        errors.append(
            "W19A-05 t2_t3_zero_is_globally_extremal: "
            f"actual={adv.get('t2_t3_zero_is_globally_extremal')} "
            f"expected={exp['t2_t3_zero_is_globally_extremal']}"
        )
    best = data.get("best_all_offset_summary", {})
    if best.get("best_overall_delta") != exp["best_overall_delta"]:
        errors.append(
            f"W19A-05 best_overall_delta: actual={best.get('best_overall_delta')!r} "
            f"expected={exp['best_overall_delta']!r}"
        )
    if not errors:
        notes.append(
            f"num_vars={lp.get('num_vars')}, deltas={len(table)}, "
            f"delta=0.50:{best.get('delta_050_w19_5g_lp_f'):.6f}, "
            f"best={best.get('best_overall_cert_f'):.6f}@{best.get('best_overall_delta')}"
        )


def verify_manifest(manifest_path: Path, root_override: Path | None) -> int:
    if not manifest_path.is_file():
        print(f"FAIL: manifest not found: {manifest_path}", file=sys.stderr)
        return 1

    manifest = json.loads(manifest_path.read_text())
    root = root_override if root_override is not None else Path(manifest["source_root"])
    artifacts = manifest.get("artifacts", [])
    if not artifacts:
        print("FAIL: manifest contains zero artifacts", file=sys.stderr)
        return 1

    overall_ok = True
    total_files_checked = 0
    print(f"Wave 20A-09 Clean Release Bundle Verification Harness")
    print(f"Manifest : {manifest_path}")
    print(f"Root     : {root}")
    print(f"Artifacts: {len(artifacts)}")
    print("-" * 80)

    for artifact in artifacts:
        art_id = artifact.get("id", "<unknown>")
        status = artifact.get("status", "")
        errors: List[str] = []
        notes: List[str] = []

        if status != "RELEASE":
            errors.append(f"NON-RELEASE STATUS: {status!r} (only FULL 'RELEASE' allowed)")

        check_domain_separation(artifact, errors)
        verified_count = check_file_hashes(root, artifact.get("files", []), errors)
        total_files_checked += len(artifact.get("files", []))

        if art_id in ("a_pure_ip2_path_i_16652", "b_pure_ip3_path_g_10169"):
            verify_pure_ledger_artifact(root, artifact, errors, notes)
        elif art_id == "c_cube_225k_p37_8841":
            verify_cube_artifact(root, artifact, errors, notes)
        elif art_id == "d_global_b0b_integer_ball_3_068630":
            verify_global_b0b_artifact(root, artifact, errors, notes)
        elif art_id == "e_w19a05_joint_q57_dual_lp":
            verify_joint_q57_artifact(root, artifact, errors, notes)
        else:
            errors.append(f"NO VERIFIER REGISTERED FOR ARTIFACT ID: {art_id!r}")

        verdict = "PASS" if not errors else "FAIL"
        if errors:
            overall_ok = False
        detail = f"files={verified_count}/{len(artifact.get('files', []))}"
        if notes:
            detail += " | " + "; ".join(notes)
        print(f"[{verdict}] {art_id} ({artifact.get('domain_separation')}) :: {detail}")
        for err in errors:
            print(f"       ERROR: {err}")

    print("-" * 80)
    final_verdict = "PASS" if overall_ok else "FAIL"
    print(f"OVERALL: {final_verdict} ({total_files_checked} files verified across {len(artifacts)} artifacts)")
    return 0 if overall_ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Wave 20A-09 Clean Release Bundle")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path(__file__).resolve().parent / "release_manifest_v20.json",
        help="Path to release_manifest_v20.json",
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=None,
        help="Override source_root directory containing wave*_pkg/ folders",
    )
    args = parser.parse_args()
    return verify_manifest(args.manifest, args.root)


if __name__ == "__main__":
    sys.exit(main())
