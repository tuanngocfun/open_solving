#!/usr/bin/env python3
"""Self-test suite for Hardened Immutable Pin Gate v2.
Designed to run under `python3 -B -O test_hardened_pin_gate_v2.py`.
Pure-integer, zero float literals, zero bare assert statements.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Callable

from hardened_pin_gate_v2 import (
    GateRejection,
    SCALE_S,
    parse_manifest,
    scan_python_ast,
    sha256_hex,
    strict_json_loads,
    validate_v2_result_json,
    verify_bundle_v2,
)

PRODUCER_FILE = "producer_stage.py"
RESULT_RAW = "result_raw_occupancy.json"
RESULT_Q1MV = "result_q1_minus_v_I.json"
RESULT_WP = "result_w_p.json"
REQUIRED_FILES = (PRODUCER_FILE, RESULT_RAW, RESULT_Q1MV, RESULT_WP)
RESULT_FILES = (RESULT_RAW, RESULT_Q1MV, RESULT_WP)
EXPECTED_PRODUCER_FNS = {PRODUCER_FILE: ("compute_stage",)}
EXPECTED_MOMENTS = {
    RESULT_RAW: "raw_occupancy",
    RESULT_Q1MV: "q_1_minus_v_I",
    RESULT_WP: "w_p",
}

CLEAN_PRODUCER_SRC = (
    "#!/usr/bin/env python3\n"
    "SCALE_S = 10 ** 24\n"
    "\n"
    "def compute_stage(old_S: int, new_S: int) -> int:\n"
    "    if old_S < 0 or new_S < 0:\n"
    "        raise ValueError('negative bound')\n"
    "    return new_S - old_S\n"
)


def make_result_doc(moment_weight_type: str, family_label: str, rows: list[dict]) -> dict:
    total_delta = sum(int(r["delta_S"]) for r in rows)
    pass_delta = sum(int(r["delta_S"]) for r in rows if r["status"] == "PASS")
    return {
        "schema_version": 2,
        "scale_S": str(SCALE_S),
        "moment_weight_type": moment_weight_type,
        "family_label": family_label,
        "rows": rows,
        "summary": {
            "sum_delta_S": str(total_delta),
            "pass_only_sum_delta_S": str(pass_delta),
        },
    }


def make_clean_rows(moment_weight_type: str, family_label: str) -> list[dict]:
    return [
        {
            "q": 11,
            "kernel_type": "row_support_B0B1",
            "prior_cap_model": "model_b_restored",
            "moment_weight_type": moment_weight_type,
            "family_label": family_label,
            "dmax_declared": 5000,
            "dmax_used": 5000,
            "old_S": "120000000000000000000000",
            "new_S": "107376917705474691759246",
            "delta_S": str(107376917705474691759246 - 120000000000000000000000),
            "status": "PASS",
        },
        {
            "q": 13,
            "kernel_type": "row_support_C1C2",
            "prior_cap_model": "support_aware_lp",
            "moment_weight_type": moment_weight_type,
            "family_label": family_label,
            "dmax_declared": 5000,
            "dmax_used": 5000,
            "old_S": "70000000000000000000000",
            "new_S": "65161066421517072831985",
            "delta_S": str(65161066421517072831985 - 70000000000000000000000),
            "status": "PASS",
        },
        {
            "q": 101,
            "kernel_type": "dft_ball_verified",
            "prior_cap_model": "exact_bbmst_profile",
            "moment_weight_type": moment_weight_type,
            "family_label": family_label,
            "dmax_declared": 5000,
            "dmax_used": 5000,
            "old_S": "5000000000000000000000",
            "new_S": "5000000000000000000000",
            "delta_S": "0",
            "status": "NO-GO",
        },
    ]


def build_anchors(rows: list[dict]) -> dict[int, dict[str, int]]:
    return {
        int(r["q"]): {
            "old_S": int(r["old_S"]),
            "new_S": int(r["new_S"]),
            "delta_S": int(r["delta_S"]),
        }
        for r in rows
    }


def write_manifest(bundle_dir: Path, files: list[str]) -> str:
    lines = []
    for name in sorted(files):
        raw = (bundle_dir / name).read_bytes()
        lines.append(f"{sha256_hex(raw)}  {name}")
    content = ("\n".join(lines) + "\n").encode("utf-8")
    (bundle_dir / "SHA256SUMS.txt").write_bytes(content)
    return sha256_hex(content)


def build_clean_fixture(base_dir: Path) -> tuple[Path, str, dict[str, dict[int, dict[str, int]]]]:
    bundle_dir = base_dir / "clean_bundle"
    bundle_dir.mkdir(parents=True, exist_ok=True)
    (bundle_dir / PRODUCER_FILE).write_text(CLEAN_PRODUCER_SRC, encoding="utf-8")

    anchors_by_file: dict[str, dict[int, dict[str, int]]] = {}
    for fname, mw, fam in (
        (RESULT_RAW, "raw_occupancy", "raw_occupancy"),
        (RESULT_Q1MV, "q_1_minus_v_I", "I_p"),
        (RESULT_WP, "w_p", "w_p"),
    ):
        rows = make_clean_rows(mw, fam)
        anchors_by_file[fname] = build_anchors(rows)
        doc = make_result_doc(mw, fam, rows)
        (bundle_dir / fname).write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")

    pin = write_manifest(bundle_dir, list(REQUIRED_FILES))
    return bundle_dir, pin, anchors_by_file


def rehash_file(bundle_dir: Path, rel_name: str) -> str:
    mpath = bundle_dir / "SHA256SUMS.txt"
    lines = mpath.read_text(encoding="utf-8").splitlines()
    new_digest = sha256_hex((bundle_dir / rel_name).read_bytes())
    out = []
    for line in lines:
        if line and line.split("  ", 1)[1] == rel_name:
            out.append(f"{new_digest}  {rel_name}")
        else:
            out.append(line)
    raw = ("\n".join(out) + "\n").encode("utf-8")
    mpath.write_bytes(raw)
    return sha256_hex(raw)


def mutate_json_file(bundle_dir: Path, rel_name: str, mutator: Callable[[dict], None]) -> str:
    p = bundle_dir / rel_name
    doc = json.loads(p.read_text(encoding="utf-8"))
    mutator(doc)
    p.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    return rehash_file(bundle_dir, rel_name)


def run_verify(
    bundle_dir: Path,
    pin: str,
    anchors: dict[str, dict[int, dict[str, int]]],
    *,
    qs_by_file: dict[str, tuple[int, ...]] | None = None,
) -> dict:
    return verify_bundle_v2(
        bundle_dir,
        expected_manifest_pin=pin,
        required_files=REQUIRED_FILES,
        required_producer_functions=EXPECTED_PRODUCER_FNS,
        result_jsons=RESULT_FILES,
        expected_moment_weight_types=EXPECTED_MOMENTS,
        expected_qs_by_file=(
            {f: (11, 13, 101) for f in RESULT_FILES} if qs_by_file is None else qs_by_file
        ),
        expected_row_anchors_by_file=anchors,
    )


def main() -> int:
    if sys.flags.optimize < 1:
        print("WARNING: recommended to run under python3 -O", file=sys.stderr)

    # 1. Self-AST audit (zero float literals, zero bare assert)
    here = Path(__file__).resolve().parent
    for self_py in ("hardened_pin_gate_v2.py", "test_hardened_pin_gate_v2.py"):
        scan_python_ast((here / self_py).read_bytes(), filename=self_py)
    print("SELF_AST_AUDIT: PASS (zero float literals, zero bare assert)")

    results: list[tuple[str, str, str, str]] = []

    def record(name: str, category: str, expect: str, fn: Callable[[], None]) -> None:
        try:
            fn()
            actual = "PASS"
            detail = "accepted"
        except (GateRejection, ValueError, OSError) as exc:
            actual = "REJECT"
            detail = str(exc)
        ok = actual == expect
        results.append((name, category, actual, "OK" if ok else f"UNEXPECTED (wanted {expect})"))
        if not ok:
            print(f"FAIL [{name}]: got {actual}, expected {expect} ({detail})", file=sys.stderr)

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        clean_dir, clean_pin, clean_anchors = build_clean_fixture(tmp_path)

        # Positive control
        record(
            "clean_schema_fixture",
            "positive",
            "PASS",
            lambda: run_verify(clean_dir, clean_pin, clean_anchors),
        )

        # Helper to run mutation against BOTH pinned check and defense-in-depth re-pinned check
        def clone_and_test(
            name: str,
            category: str,
            mutator: Callable[[Path], str | None],
            *,
            test_defense_in_depth_repin: bool = False,
        ) -> None:
            def _run() -> None:
                case_dir = tmp_path / f"case_{name}"
                shutil.copytree(clean_dir, case_dir)
                new_pin = mutator(case_dir)
                pin_to_use = new_pin if (test_defense_in_depth_repin and new_pin is not None) else clean_pin
                run_verify(case_dir, pin_to_use, clean_anchors)

            record(name, category, "REJECT", _run)

        # --- 8 Wave 28 Fail-Open Mutations (each tested BOTH pinned & defense-in-depth where applicable) ---
        def m_dup_json_key(d: Path) -> str:
            p = d / RESULT_Q1MV
            raw = p.read_text(encoding="utf-8")
            p.write_text(raw.replace("{", '{"schema_version":999,', 1), encoding="utf-8")
            return rehash_file(d, RESULT_Q1MV)

        def m_broken_producer(d: Path) -> str:
            p = d / PRODUCER_FILE
            p.write_text('raise RuntimeError("mutated producer cannot run")\n', encoding="utf-8")
            return rehash_file(d, PRODUCER_FILE)

        def m_omit_producer_replace(d: Path) -> str:
            (d / PRODUCER_FILE).unlink()
            (d / "replacement.txt").write_text("irrelevant\n", encoding="utf-8")
            mpath = d / "SHA256SUMS.txt"
            rep_dig = sha256_hex((d / "replacement.txt").read_bytes())
            lines = [
                f"{rep_dig}  replacement.txt" if ln.split("  ", 1)[1] == PRODUCER_FILE else ln
                for ln in mpath.read_text(encoding="utf-8").splitlines()
                if ln
            ]
            raw = ("\n".join(lines) + "\n").encode("utf-8")
            mpath.write_bytes(raw)
            return sha256_hex(raw)

        def m_dup_manifest(d: Path) -> str:
            mpath = d / "SHA256SUMS.txt"
            raw = (("0" * 64 + f"  {PRODUCER_FILE}\n") + mpath.read_text(encoding="utf-8")).encode("utf-8")
            mpath.write_bytes(raw)
            return sha256_hex(raw)

        def m_unlisted_file(d: Path) -> str | None:
            (d / "unexpected_file.txt").write_text("unlisted\n", encoding="utf-8")
            return None

        def m_false_row_zeroed(d: Path) -> str:
            return mutate_json_file(
                d,
                RESULT_Q1MV,
                lambda doc: doc["rows"][0].update({"new_S": "0"}),
            )

        def m_compensated_delta(d: Path) -> str:
            def _swap(doc: dict) -> None:
                shift = 10 ** 20
                for idx, sign in ((0, -1), (1, 1)):
                    r = doc["rows"][idx]
                    r["new_S"] = str(int(r["new_S"]) + sign * shift)
                    r["delta_S"] = str(int(r["delta_S"]) + sign * shift)
            return mutate_json_file(d, RESULT_Q1MV, _swap)

        def m_abs_manifest(d: Path) -> str:
            outside = d.parent / f"outside_{os.getpid()}.txt"
            outside.write_text("benign local fixture\n", encoding="utf-8")
            dig = sha256_hex(outside.read_bytes())
            mpath = d / "SHA256SUMS.txt"
            raw = (mpath.read_text(encoding="utf-8") + f"{dig}  {outside.resolve()}\n").encode("utf-8")
            mpath.write_bytes(raw)
            return sha256_hex(raw)

        # Test all 8 fail-open mutations WITH repin (proving semantic/parser/AST layer blocks them even if manifest is rehashed!)
        clone_and_test("w28_01_duplicate_json_key", "w28_fail_open", m_dup_json_key, test_defense_in_depth_repin=True)
        clone_and_test("w28_02_broken_producer_rehashed", "w28_fail_open", m_broken_producer, test_defense_in_depth_repin=True)
        clone_and_test("w28_03_producer_omitted_replaced", "w28_fail_open", m_omit_producer_replace, test_defense_in_depth_repin=True)
        clone_and_test("w28_04_duplicate_manifest_entry", "w28_fail_open", m_dup_manifest, test_defense_in_depth_repin=True)
        clone_and_test("w28_05_unlisted_file", "w28_fail_open", m_unlisted_file)
        clone_and_test("w28_06_false_per_prime_result", "w28_fail_open", m_false_row_zeroed, test_defense_in_depth_repin=True)
        clone_and_test("w28_07_compensating_delta_tamper", "w28_fail_open", m_compensated_delta, test_defense_in_depth_repin=True)
        clone_and_test("w28_08_absolute_path_manifest", "w28_fail_open", m_abs_manifest, test_defense_in_depth_repin=True)

        # --- Outer pin rejection (self-rehashed untrusted manifest) ---
        clone_and_test(
            "untrusted_rehashed_manifest_pin",
            "pin_integrity",
            lambda d: mutate_json_file(
                d, RESULT_WP, lambda doc: doc["rows"][0].update({"dmax_declared": 4000, "dmax_used": 4000})
            ) and None,
        )

        # --- Structural / AST / Manifest / Provenance Mutations (all defense-in-depth) ---
        def m_traversal_manifest(d: Path) -> str:
            mpath = d / "SHA256SUMS.txt"
            raw = (mpath.read_text(encoding="utf-8") + ("0" * 64 + "  ../escape.txt\n")).encode("utf-8")
            mpath.write_bytes(raw)
            return sha256_hex(raw)

        def m_symlink_inside_bundle(d: Path) -> str | None:
            target = d / PRODUCER_FILE
            link = d / "link_producer.py"
            link.symlink_to(target)
            return None

        def m_float_in_json(d: Path) -> str:
            p = d / RESULT_RAW
            txt = p.read_text(encoding="utf-8")
            p.write_text(txt.replace('"schema_version": 2', '"schema_version": 2, "bad_f": 0.125', 1), encoding="utf-8")
            return rehash_file(d, RESULT_RAW)

        def m_nonfinite_json(d: Path) -> str:
            p = d / RESULT_RAW
            txt = p.read_text(encoding="utf-8")
            p.write_text(txt.replace('"schema_version": 2', '"schema_version": 2, "bad_n": NaN', 1), encoding="utf-8")
            return rehash_file(d, RESULT_RAW)

        def m_float_in_producer_ast(d: Path) -> str:
            p = d / PRODUCER_FILE
            p.write_text(CLEAN_PRODUCER_SRC + "\nBAD_RATIO = 0.25\n", encoding="utf-8")
            return rehash_file(d, PRODUCER_FILE)

        def m_bare_assert_in_producer_ast(d: Path) -> str:
            p = d / PRODUCER_FILE
            p.write_text(
                CLEAN_PRODUCER_SRC + "\ndef check(x):\n    assert x > 0\n",
                encoding="utf-8",
            )
            return rehash_file(d, PRODUCER_FILE)

        def m_kernel_h57_gcd_flawed(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["rows"][0].update({"kernel_type": "h57_gcd_flawed"})
            )

        def m_kernel_unknown(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["rows"][0].update({"kernel_type": "legacy_heuristic"})
            )

        def m_prior_dp1_unproved(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["rows"][1].update({"prior_cap_model": "dp1_unproved"})
            )

        def m_prior_missing(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["rows"][1].pop("prior_cap_model", None)
            )

        def m_mw_raw_vs_q1mv(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_RAW, lambda doc: doc["rows"][0].update({"moment_weight_type": "q_1_minus_v_I"})
            )

        def m_mw_q1mv_vs_wp(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_WP, lambda doc: doc["rows"][0].update({"moment_weight_type": "q_1_minus_v_I"})
            )

        def m_dmax_mismatch(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_WP, lambda doc: doc["rows"][0].update({"dmax_declared": 2000, "dmax_used": 5000})
            )

        def m_c04_summary_mismatch(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["summary"].update({"sum_delta_S": "0"})
            )

        def m_dup_q_row(d: Path) -> str:
            def _dup(doc: dict) -> None:
                doc["rows"].append(dict(doc["rows"][0]))
                doc["summary"]["sum_delta_S"] = str(sum(int(r["delta_S"]) for r in doc["rows"]))
            return mutate_json_file(d, RESULT_Q1MV, _dup)

        def m_status_mismatch(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["rows"][2].update({"status": "PASS"})
            )

        def m_bool_as_int_q(d: Path) -> str:
            return mutate_json_file(
                d, RESULT_Q1MV, lambda doc: doc["rows"][0].update({"q": True})
            )

        def m_missing_producer_fn(d: Path) -> str:
            p = d / PRODUCER_FILE
            p.write_text("SCALE_S = 10 ** 24\ndef wrong_name(x):\n    return x\n", encoding="utf-8")
            return rehash_file(d, PRODUCER_FILE)

        clone_and_test("struct_traversal_manifest", "manifest_hygiene", m_traversal_manifest, test_defense_in_depth_repin=True)
        clone_and_test("struct_symlink_inside_bundle", "manifest_hygiene", m_symlink_inside_bundle)
        clone_and_test("ast_float_in_json", "pure_integer_ast", m_float_in_json, test_defense_in_depth_repin=True)
        clone_and_test("ast_nonfinite_json", "pure_integer_ast", m_nonfinite_json, test_defense_in_depth_repin=True)
        clone_and_test("ast_float_in_producer", "pure_integer_ast", m_float_in_producer_ast, test_defense_in_depth_repin=True)
        clone_and_test("ast_bare_assert_in_producer", "pure_integer_ast", m_bare_assert_in_producer_ast, test_defense_in_depth_repin=True)
        clone_and_test("prov_kernel_h57_gcd_flawed", "provenance_v2", m_kernel_h57_gcd_flawed, test_defense_in_depth_repin=True)
        clone_and_test("prov_kernel_unknown", "provenance_v2", m_kernel_unknown, test_defense_in_depth_repin=True)
        clone_and_test("prov_prior_dp1_unproved", "provenance_v2", m_prior_dp1_unproved, test_defense_in_depth_repin=True)
        clone_and_test("prov_prior_missing", "provenance_v2", m_prior_missing, test_defense_in_depth_repin=True)
        clone_and_test("prov_mw_raw_vs_q1mv", "provenance_v2", m_mw_raw_vs_q1mv, test_defense_in_depth_repin=True)
        clone_and_test("prov_mw_q1mv_vs_wp", "provenance_v2", m_mw_q1mv_vs_wp, test_defense_in_depth_repin=True)
        clone_and_test("prov_dmax_mismatch", "provenance_v2", m_dmax_mismatch, test_defense_in_depth_repin=True)
        clone_and_test("arith_c04_summary_mismatch", "arithmetic_v2", m_c04_summary_mismatch, test_defense_in_depth_repin=True)
        clone_and_test("arith_duplicate_q_row", "arithmetic_v2", m_dup_q_row, test_defense_in_depth_repin=True)
        clone_and_test("arith_status_verdict_mismatch", "arithmetic_v2", m_status_mismatch, test_defense_in_depth_repin=True)
        clone_and_test("arith_bool_as_integer_q", "arithmetic_v2", m_bool_as_int_q, test_defense_in_depth_repin=True)
        clone_and_test("ast_missing_producer_fn", "producer_hygiene", m_missing_producer_fn, test_defense_in_depth_repin=True)

        # Standalone direct unit checks (zero manifest needed)
        record(
            "unit_strict_json_duplicate",
            "standalone_unit",
            "REJECT",
            lambda: strict_json_loads(b'{"x":0,"x":1}'),
        )
        record(
            "unit_parse_manifest_duplicate",
            "standalone_unit",
            "REJECT",
            lambda: parse_manifest((("0" * 64 + "  a.txt\n") * 2).encode("utf-8")),
        )
        record(
            "unit_parse_manifest_backslash",
            "standalone_unit",
            "REJECT",
            lambda: parse_manifest(("0" * 64 + "  sub\\a.txt\n").encode("utf-8")),
        )
        record(
            "unit_validate_v2_missing_family_mismatch",
            "standalone_unit",
            "REJECT",
            lambda: validate_v2_result_json(
                make_result_doc("q_1_minus_v_I", "w_p", make_clean_rows("q_1_minus_v_I", "w_p")),
                source_name="unit.json",
            ),
        )

    # Print exact report table
    print(f"PYTHON_OPTIMIZE_LEVEL: {sys.flags.optimize}")
    print("| Test | Category | Outcome | Status |")
    print("| --- | --- | --- | --- |")
    for name, cat, actual, status in results:
        print(f"| {name} | {cat} | {actual} | {status} |")

    total = len(results)
    pos = sum(1 for r in results if r[1] == "positive")
    neg = total - pos
    passed = sum(1 for r in results if r[3] == "OK")
    print(f"\nSUMMARY: total={total} positive={pos} negative={neg} ok={passed}/{total}")
    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())
