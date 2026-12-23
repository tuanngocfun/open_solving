#!/usr/bin/env python3
"""Independent Red-Team Adversarial Probe against Hardened Pin Gate v2.

Run under: python3 -B -O redteam_v2_probe.py
Zero float literals, zero bare assert statements.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, "/working_dir/c_8a060f8dc90a6040")

import hardened_pin_gate_v2 as gate
from test_hardened_pin_gate_v2 import (
    CLEAN_PRODUCER_SRC,
    EXPECTED_MOMENTS,
    EXPECTED_PRODUCER_FNS,
    PRODUCER_FILE,
    REQUIRED_FILES,
    RESULT_FILES,
    RESULT_Q1MV,
    RESULT_RAW,
    RESULT_WP,
    build_clean_fixture,
    make_clean_rows,
    make_result_doc,
    mutate_json_file,
    rehash_file,
    run_verify,
    write_manifest,
)


def make_probe_row(
    q: int = 11,
    mw: str = "q_1_minus_v_I",
    fam: str | None = "I_p",
    old_s: int = 100,
    new_s: int = 80,
    dmax_d: int = 5000,
    dmax_u: int = 5000,
    status: str | None = None,
) -> dict:
    delta = new_s - old_s
    row = {
        "q": q,
        "kernel_type": "row_support_B0B1",
        "prior_cap_model": "model_b_restored",
        "moment_weight_type": mw,
        "dmax_declared": dmax_d,
        "dmax_used": dmax_u,
        "old_S": str(old_s),
        "new_S": str(new_s),
        "delta_S": str(delta),
        "status": ("PASS" if delta < 0 else "NO-GO") if status is None else status,
    }
    if fam is not None:
        row["family_label"] = fam
    return row


def main() -> int:
    findings: list[tuple[str, str, str, str]] = []

    def probe(name: str, category: str, expected_secure: str, fn) -> None:
        """expected_secure='REJECT' means a hardened gate should reject it."""
        try:
            res = fn()
            actual = "BYPASSED" if expected_secure == "REJECT" else "PASS"
            detail = repr(res)[:160]
        except (gate.GateRejection, ValueError, OSError) as exc:
            actual = "BLOCKED" if expected_secure == "REJECT" else "UNEXPECTED_REJECT"
            detail = str(exc)[:160]
        findings.append((name, category, actual, detail))

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        clean_dir, clean_pin, clean_anchors = build_clean_fixture(tmp_path)

        # --- Category 1: Deep nested JSON duplicate keys ---
        probe(
            "json_dup_key_nested_array_object",
            "json_parser",
            "REJECT",
            lambda: gate.strict_json_loads(
                b'{"a": [{"x": 1, "y": [{"k": 2, "k": 3}]}]}',
                source_name="deep.json",
            ),
        )
        probe(
            "json_dup_key_unicode_escape",
            "json_parser",
            "REJECT",
            lambda: gate.strict_json_loads(
                b'{"q": 11, "\\u0071": 11}',
                source_name="escape.json",
            ),
        )

        # --- Category 2: Scientific notation, -0.0, unicode digits ---
        probe(
            "json_sci_notation_float_1e24",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.strict_json_loads(b'{"scale_S": 1e24}', source_name="sci.json"),
        )
        probe(
            "json_negative_zero_float",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.strict_json_loads(b'{"delta_S": -0.0}', source_name="negzero.json"),
        )
        probe(
            "json_unicode_digit_string_q",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.parse_canonical_int("\u0661\u0661", "q"),  # Arabic-Indic '11'
        )
        probe(
            "json_fullwidth_digit_string_q",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.parse_canonical_int("\uff11\uff11", "q"),  # Fullwidth '11'
        )
        probe(
            "json_negative_zero_string",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.parse_canonical_int("-0", "delta_S"),
        )
        probe(
            "json_leading_zero_string",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.parse_canonical_int("011", "q"),
        )
        probe(
            "json_trailing_newline_string",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.parse_canonical_int("11\n", "q"),
        )
        probe(
            "json_unvalidated_extra_field_sci_string",
            "numeric_hygiene",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    **make_result_doc("w_p", "w_p", make_clean_rows("w_p", "w_p")),
                    "extra_bound": "1e24",
                    "schema_version": 999,
                },
                source_name="extra.json",
            ),
        )

        # --- Category 3: Producer AST smuggling & conditional raise stubs ---
        probe(
            "ast_exec_smuggling",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return exec('new_S - old_S')\n",
                filename="exec_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_eval_smuggling",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return eval('1e24')\n",
                filename="eval_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_dunder_import_smuggling",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    m = __import__('os')\n    return new_S - old_S\n",
                filename="imp_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_getattr_smuggling",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"import builtins\ndef compute_stage(old_S, new_S):\n    return getattr(builtins, 'eval')('1')\n",
                filename="getattr_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_conditional_if_true_raise_stub",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"if True:\n    raise RuntimeError('stubbed out')\ndef compute_stage(old_S, new_S):\n    return 0\n",
                filename="if_true_stub.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_raise_inside_function_stub",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    raise RuntimeError('never implemented')\n",
                filename="fn_stub.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_float_constructor_call",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"BAD = float('0.5')\ndef compute_stage(old_S, new_S):\n    return int(BAD)\n",
                filename="float_ctor.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "ast_true_division_operator",
            "ast_hygiene",
            "REJECT",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return (new_S - old_S) / 2\n",
                filename="truediv.py",
                required_functions=("compute_stage",),
            ),
        )

        # --- Category 4: Mismatched dmax_declared vs producer AST hardcoded constant ---
        def test_dmax_ast_mismatch() -> dict:
            d = tmp_path / "case_dmax_ast"
            shutil.copytree(clean_dir, d)
            (d / PRODUCER_FILE).write_text(
                CLEAN_PRODUCER_SRC + "\nDMAX = 2000\n", encoding="utf-8"
            )
            new_pin = rehash_file(d, PRODUCER_FILE)
            return run_verify(d, new_pin, clean_anchors)

        probe("cross_producer_dmax_2000_vs_json_5000", "ast_json_binding", "REJECT", test_dmax_ast_mismatch)

        def test_scale_ast_mismatch() -> dict:
            d = tmp_path / "case_scale_ast"
            shutil.copytree(clean_dir, d)
            (d / PRODUCER_FILE).write_text(
                CLEAN_PRODUCER_SRC.replace("10 ** 24", "10 ** 23"), encoding="utf-8"
            )
            new_pin = rehash_file(d, PRODUCER_FILE)
            return run_verify(d, new_pin, clean_anchors)

        probe("cross_producer_scale_1e23_vs_json_1e24", "ast_json_binding", "REJECT", test_scale_ast_mismatch)

        # --- Category 5: Cross-bundle scale mismatch, PASS-only vs full-row sum, CLI entrypoint ---
        probe(
            "json_scale_10e23_vs_default_10e24",
            "scale_binding",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    **make_result_doc("w_p", "w_p", make_clean_rows("w_p", "w_p")),
                    "scale_S": str(10 ** 23),
                },
                source_name="scale23.json",
            ),
        )
        probe(
            "json_omitted_pass_only_sum_delta_S",
            "summary_binding",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    "moment_weight_type": "w_p",
                    "rows": [
                        make_probe_row(q=317, mw="w_p", fam="w_p", old_s=100, new_s=120),  # NO-GO (+20)
                        make_probe_row(q=389, mw="w_p", fam="w_p", old_s=100, new_s=70),   # PASS (-30)
                    ],
                    "summary": {
                        "sum_delta_S": "-10",
                        # pass_only_sum_delta_S intentionally omitted!
                    },
                },
                source_name="no_pass_sum.json",
            ),
        )
        probe(
            "json_mixed_moment_weight_types_when_top_omitted",
            "moment_separation",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    # top-level moment_weight_type intentionally omitted!
                    "rows": [
                        make_probe_row(q=11, mw="raw_occupancy", fam=None, old_s=100, new_s=80),
                        make_probe_row(q=13, mw="q_1_minus_v_I", fam=None, old_s=100, new_s=80),
                        make_probe_row(q=17, mw="w_p", fam=None, old_s=100, new_s=80),
                    ],
                    "summary": {
                        "sum_delta_S": "-60",
                        "pass_only_sum_delta_S": "-60",
                    },
                },
                source_name="mixed_mw.json",
            ),
        )
        probe(
            "json_top_level_family_label_mismatch",
            "moment_separation",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    "moment_weight_type": "raw_occupancy",
                    "family_label": "w_p",  # contradicts moment_weight_type!
                    "rows": [
                        make_probe_row(q=11, mw="raw_occupancy", fam=None, old_s=100, new_s=80),
                    ],
                    "summary": {
                        "sum_delta_S": "-20",
                        "pass_only_sum_delta_S": "-20",
                    },
                },
                source_name="top_fam_mismatch.json",
            ),
        )
        probe(
            "json_composite_q_accepted_as_prime",
            "arithmetic_v2",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    "moment_weight_type": "w_p",
                    "rows": [
                        make_probe_row(q=15, mw="w_p", fam="w_p", old_s=100, new_s=80),
                    ],
                    "summary": {
                        "sum_delta_S": "-20",
                        "pass_only_sum_delta_S": "-20",
                    },
                },
                source_name="composite_q.json",
            ),
        )
        probe(
            "json_summary_pass_count_mismatch",
            "summary_binding",
            "REJECT",
            lambda: gate.validate_v2_result_json(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    "moment_weight_type": "w_p",
                    "rows": [
                        make_probe_row(q=317, mw="w_p", fam="w_p", old_s=100, new_s=120),
                        make_probe_row(q=389, mw="w_p", fam="w_p", old_s=100, new_s=70),
                    ],
                    "summary": {
                        "sum_delta_S": "-10",
                        "pass_only_sum_delta_S": "-30",
                        "pass_count": 999,
                        "row_count": 999,
                    },
                },
                source_name="bad_counts.json",
            ),
        )

        # --- Category 6: CLI entrypoint bypass (main() passes NO semantic validation args!) ---
        def test_cli_bypass() -> str:
            d = tmp_path / "case_cli_poisoned"
            d.mkdir(parents=True, exist_ok=True)
            poisoned_doc = {
                "schema_version": 2,
                "scale_S": str(10 ** 23),
                "moment_weight_type": "raw_occupancy",
                "rows": [
                    {
                        "q": 15,
                        "kernel_type": "h57_gcd_flawed",
                        "prior_cap_model": "dp1_unproved",
                        "moment_weight_type": "w_p",
                        "dmax_declared": 2000,
                        "dmax_used": 9999,
                        "old_S": "100",
                        "new_S": "0",
                        "delta_S": "999",
                        "status": "PASS",
                    }
                ],
                "summary": {"sum_delta_S": "0"},
            }
            (d / "poison.json").write_text(json.dumps(poisoned_doc) + "\n", encoding="utf-8")
            pin = write_manifest(d, ["poison.json"])
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-O",
                    "/working_dir/c_8a060f8dc90a6040/hardened_pin_gate_v2.py",
                    str(d),
                    pin,
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                raise gate.GateRejection(proc.stderr.strip())
            return proc.stdout.strip()

        probe("cli_main_skips_all_v2_semantic_checks", "cli_entrypoint", "REJECT", test_cli_bypass)

        # --- Category 7: verify_bundle_v2 default call omits anchors (compensating delta swap) ---
        def test_default_verify_no_anchors() -> dict:
            d = tmp_path / "case_no_anchors"
            shutil.copytree(clean_dir, d)

            def _swap(doc: dict) -> None:
                shift = 10 ** 20
                for idx, sign in ((0, -1), (1, 1)):
                    r = doc["rows"][idx]
                    r["new_S"] = str(int(r["new_S"]) + sign * shift)
                    r["delta_S"] = str(int(r["delta_S"]) + sign * shift)

            new_pin = mutate_json_file(d, RESULT_Q1MV, _swap)
            return gate.verify_bundle_v2(
                d,
                expected_manifest_pin=new_pin,
                result_jsons=RESULT_FILES,
                expected_moment_weight_types=EXPECTED_MOMENTS,
            )

        probe("api_default_no_anchors_compensating_delta", "arithmetic_v2", "REJECT", test_default_verify_no_anchors)

    print("| Probe | Category | Result | Detail |")
    print("| --- | --- | --- | --- |")
    bypassed = 0
    blocked = 0
    for name, cat, res, detail in findings:
        print(f"| {name} | {cat} | {res} | {detail} |")
        if res == "BYPASSED":
            bypassed += 1
        elif res == "BLOCKED":
            blocked += 1
    print(f"\nREDTEAM_SUMMARY: total={len(findings)} blocked={blocked} bypassed={bypassed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
