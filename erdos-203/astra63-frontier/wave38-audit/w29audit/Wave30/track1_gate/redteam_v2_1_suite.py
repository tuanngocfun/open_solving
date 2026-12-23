#!/usr/bin/env python3
"""W30-S2 Expanded 40-Probe Adversarial Red-Team Suite for Hardened Pin Gate v2 / v2.1.

Run under:
  python3 -B -O redteam_v2_1_suite.py [--gate /path/to/hardened_pin_gate_v2.py]

Covers:
  - All 28 original W29-C4 probes (expected baseline on v2: 10 BLOCKED / 18 BYPASSED).
  - 12 new harder W30-S2 bypass probes (a)-(l) (40 probes total).

Design constraints:
  - Self-contained (no imports from other conversation working directories).
  - Pure integer arithmetic, zero float literals, zero bare assert statements.
  - Safe under python3 -B -O.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import ModuleType
from typing import Any, Callable

DEFAULT_GATE_PATH = (
    "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/"
    "intermediate/wave29_bundle/scripts/hardened_pin_gate_v2.py"
)

SCALE_S: int = 10 ** 24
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


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_gate_module(gate_path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location("target_pin_gate", str(gate_path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load gate module from {gate_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["target_pin_gate"] = mod
    spec.loader.exec_module(mod)
    return mod


def get_verify_fn(gate: ModuleType) -> Callable[..., dict[str, Any]]:
    for name in ("verify_bundle_v2_1", "verify_bundle_v2"):
        fn = getattr(gate, name, None)
        if callable(fn):
            return fn
    raise RuntimeError("Gate module missing verify_bundle_v2 / verify_bundle_v2_1")


def get_validate_fn(gate: ModuleType) -> Callable[..., dict[str, Any]]:
    for name in ("validate_v2_1_result_json", "validate_v2_result_json"):
        fn = getattr(gate, name, None)
        if callable(fn):
            return fn
    raise RuntimeError("Gate module missing validate_v2_result_json / validate_v2_1_result_json")


def make_result_doc(moment_weight_type: str, family_label: str, rows: list[dict[str, Any]]) -> dict[str, Any]:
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


def make_clean_rows(moment_weight_type: str, family_label: str) -> list[dict[str, Any]]:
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


def make_probe_row(
    q: int = 11,
    mw: str = "q_1_minus_v_I",
    fam: str | None = "I_p",
    old_s: int = 100,
    new_s: int = 80,
    dmax_d: int = 5000,
    dmax_u: int = 5000,
    status: str | None = None,
) -> dict[str, Any]:
    delta = new_s - old_s
    row: dict[str, Any] = {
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


def build_anchors(rows: list[dict[str, Any]]) -> dict[int, dict[str, int]]:
    return {
        int(r["q"]): {
            "old_S": int(r["old_S"]),
            "new_S": int(r["new_S"]),
            "delta_S": int(r["delta_S"]),
        }
        for r in rows
    }


def write_manifest(bundle_dir: Path, files: list[str]) -> str:
    lines: list[str] = []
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
    out: list[str] = []
    for line in lines:
        if line and line.split("  ", 1)[1] == rel_name:
            out.append(f"{new_digest}  {rel_name}")
        else:
            out.append(line)
    raw = ("\n".join(out) + "\n").encode("utf-8")
    mpath.write_bytes(raw)
    return sha256_hex(raw)


def mutate_json_file(bundle_dir: Path, rel_name: str, mutator: Callable[[dict[str, Any]], None]) -> str:
    p = bundle_dir / rel_name
    doc = json.loads(p.read_text(encoding="utf-8"))
    mutator(doc)
    p.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    return rehash_file(bundle_dir, rel_name)


def run_verify(
    verify_fn: Callable[..., dict[str, Any]],
    bundle_dir: Path,
    pin: str,
    anchors: dict[str, dict[int, dict[str, int]]],
    *,
    qs_by_file: dict[str, tuple[int, ...]] | None = None,
) -> dict[str, Any]:
    return verify_fn(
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
    parser = argparse.ArgumentParser(description="W30-S2 40-probe adversarial red-team suite.")
    parser.add_argument(
        "--gate",
        default=DEFAULT_GATE_PATH,
        help="Path to target gate script (default: Wave 29 hardened_pin_gate_v2.py).",
    )
    args = parser.parse_args()

    gate_path = Path(args.gate).resolve()
    if not gate_path.is_file():
        print(f"ERROR: gate file not found: {gate_path}", file=sys.stderr)
        return 2

    gate = load_gate_module(gate_path)
    verify_fn = get_verify_fn(gate)
    validate_fn = get_validate_fn(gate)
    gate_rejection = getattr(gate, "GateRejection", ValueError)

    findings: list[tuple[int, str, str, str, str, str]] = []

    def probe(origin: str, name: str, category: str, fn: Callable[[], Any]) -> None:
        idx = len(findings) + 1
        try:
            res = fn()
            actual = "BYPASSED"
            detail = repr(res)[:160]
        except (gate_rejection, ValueError, OSError) as exc:
            actual = "BLOCKED"
            detail = str(exc)[:160]
        findings.append((idx, origin, name, category, actual, detail))

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        clean_dir, clean_pin, clean_anchors = build_clean_fixture(tmp_path)

        # =====================================================================
        # PART 1: ALL 28 ORIGINAL W29-C4 PROBES (1..28)
        # =====================================================================

        # --- Category 1: Deep nested JSON duplicate keys ---
        probe(
            "W29-C4",
            "json_dup_key_nested_array_object",
            "json_parser",
            lambda: gate.strict_json_loads(
                b'{"a": [{"x": 1, "y": [{"k": 2, "k": 3}]}]}',
                source_name="deep.json",
            ),
        )
        probe(
            "W29-C4",
            "json_dup_key_unicode_escape",
            "json_parser",
            lambda: gate.strict_json_loads(
                b'{"q": 11, "\\u0071": 11}',
                source_name="escape.json",
            ),
        )

        # --- Category 2: Scientific notation, -0.0, unicode digits ---
        probe(
            "W29-C4",
            "json_sci_notation_float_1e24",
            "numeric_hygiene",
            lambda: gate.strict_json_loads(b'{"scale_S": 1e24}', source_name="sci.json"),
        )
        probe(
            "W29-C4",
            "json_negative_zero_float",
            "numeric_hygiene",
            lambda: gate.strict_json_loads(b'{"delta_S": -0.0}', source_name="negzero.json"),
        )
        probe(
            "W29-C4",
            "json_unicode_digit_string_q",
            "numeric_hygiene",
            lambda: gate.parse_canonical_int("\u0661\u0661", "q"),
        )
        probe(
            "W29-C4",
            "json_fullwidth_digit_string_q",
            "numeric_hygiene",
            lambda: gate.parse_canonical_int("\uff11\uff11", "q"),
        )
        probe(
            "W29-C4",
            "json_negative_zero_string",
            "numeric_hygiene",
            lambda: gate.parse_canonical_int("-0", "delta_S"),
        )
        probe(
            "W29-C4",
            "json_leading_zero_string",
            "numeric_hygiene",
            lambda: gate.parse_canonical_int("011", "q"),
        )
        probe(
            "W29-C4",
            "json_trailing_newline_string",
            "numeric_hygiene",
            lambda: gate.parse_canonical_int("11\n", "q"),
        )
        probe(
            "W29-C4",
            "json_unvalidated_extra_field_sci_string",
            "numeric_hygiene",
            lambda: validate_fn(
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
            "W29-C4",
            "ast_exec_smuggling",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return exec('new_S - old_S')\n",
                filename="exec_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_eval_smuggling",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return eval('1e24')\n",
                filename="eval_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_dunder_import_smuggling",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    m = __import__('os')\n    return new_S - old_S\n",
                filename="imp_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_getattr_smuggling",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"import builtins\ndef compute_stage(old_S, new_S):\n    return getattr(builtins, 'eval')('1')\n",
                filename="getattr_prod.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_conditional_if_true_raise_stub",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"if True:\n    raise RuntimeError('stubbed out')\ndef compute_stage(old_S, new_S):\n    return 0\n",
                filename="if_true_stub.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_raise_inside_function_stub",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    raise RuntimeError('never implemented')\n",
                filename="fn_stub.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_float_constructor_call",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"BAD = float('0.5')\ndef compute_stage(old_S, new_S):\n    return int(BAD)\n",
                filename="float_ctor.py",
                required_functions=("compute_stage",),
            ),
        )
        probe(
            "W29-C4",
            "ast_true_division_operator",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return (new_S - old_S) / 2\n",
                filename="truediv.py",
                required_functions=("compute_stage",),
            ),
        )

        # --- Category 4: Mismatched dmax / scale vs producer AST ---
        def test_dmax_ast_mismatch() -> dict[str, Any]:
            d = tmp_path / "case_dmax_ast"
            shutil.copytree(clean_dir, d)
            (d / PRODUCER_FILE).write_text(
                CLEAN_PRODUCER_SRC + "\nDMAX = 2000\n", encoding="utf-8"
            )
            new_pin = rehash_file(d, PRODUCER_FILE)
            return run_verify(verify_fn, d, new_pin, clean_anchors)

        probe("W29-C4", "cross_producer_dmax_2000_vs_json_5000", "ast_json_binding", test_dmax_ast_mismatch)

        def test_scale_ast_mismatch() -> dict[str, Any]:
            d = tmp_path / "case_scale_ast"
            shutil.copytree(clean_dir, d)
            (d / PRODUCER_FILE).write_text(
                CLEAN_PRODUCER_SRC.replace("10 ** 24", "10 ** 23"), encoding="utf-8"
            )
            new_pin = rehash_file(d, PRODUCER_FILE)
            return run_verify(verify_fn, d, new_pin, clean_anchors)

        probe("W29-C4", "cross_producer_scale_1e23_vs_json_1e24", "ast_json_binding", test_scale_ast_mismatch)

        # --- Category 5: Scale, summary, moment separation, composite q ---
        probe(
            "W29-C4",
            "json_scale_10e23_vs_default_10e24",
            "scale_binding",
            lambda: validate_fn(
                {
                    **make_result_doc("w_p", "w_p", make_clean_rows("w_p", "w_p")),
                    "scale_S": str(10 ** 23),
                },
                source_name="scale23.json",
            ),
        )
        probe(
            "W29-C4",
            "json_omitted_pass_only_sum_delta_S",
            "summary_binding",
            lambda: validate_fn(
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
                    },
                },
                source_name="no_pass_sum.json",
            ),
        )
        probe(
            "W29-C4",
            "json_mixed_moment_weight_types_when_top_omitted",
            "moment_separation",
            lambda: validate_fn(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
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
            "W29-C4",
            "json_top_level_family_label_mismatch",
            "moment_separation",
            lambda: validate_fn(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    "moment_weight_type": "raw_occupancy",
                    "family_label": "w_p",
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
            "W29-C4",
            "json_composite_q_accepted_as_prime",
            "arithmetic_v2",
            lambda: validate_fn(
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
            "W29-C4",
            "json_summary_pass_count_mismatch",
            "summary_binding",
            lambda: validate_fn(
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

        # --- Category 6: CLI entrypoint bypass ---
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
                [sys.executable, "-B", "-O", str(gate_path), str(d), pin],
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                raise gate_rejection(proc.stderr.strip())
            return proc.stdout.strip()

        probe("W29-C4", "cli_main_skips_all_v2_semantic_checks", "cli_entrypoint", test_cli_bypass)

        # --- Category 7: verify_bundle default call omits anchors ---
        def test_default_verify_no_anchors() -> dict[str, Any]:
            d = tmp_path / "case_no_anchors"
            shutil.copytree(clean_dir, d)

            def _swap(doc: dict[str, Any]) -> None:
                shift = 10 ** 20
                for idx, sign in ((0, -1), (1, 1)):
                    r = doc["rows"][idx]
                    r["new_S"] = str(int(r["new_S"]) + sign * shift)
                    r["delta_S"] = str(int(r["delta_S"]) + sign * shift)

            new_pin = mutate_json_file(d, RESULT_Q1MV, _swap)
            return verify_fn(
                d,
                expected_manifest_pin=new_pin,
                result_jsons=RESULT_FILES,
                expected_moment_weight_types=EXPECTED_MOMENTS,
            )

        probe("W29-C4", "api_default_no_anchors_compensating_delta", "arithmetic_v2", test_default_verify_no_anchors)

        # =====================================================================
        # PART 2: 12 NEW HARDER W30-S2 BYPASS PROBES (29..40)
        # =====================================================================

        # (a) pow(10, -1) / 10 ** -1 float-producing exponentiation
        probe(
            "W30-S2(a)",
            "ast_pow_negative_exp_float",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    x = pow(10, -1)\n    y = 10 ** -1\n    return int(x + y)\n",
                filename="neg_pow.py",
                required_functions=("compute_stage",),
            ),
        )

        # (b) bytes.decode / chr() obfuscated eval
        probe(
            "W30-S2(b)",
            "ast_obfuscated_eval_bytes_chr",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"import builtins\n"
                b"def compute_stage(old_S, new_S):\n"
                b"    fn1 = builtins.__dict__[bytes([101, 118, 97, 108]).decode()]\n"
                b"    fn2 = builtins.__dict__[chr(101) + chr(118) + chr(97) + chr(108)]\n"
                b"    return fn1('1') + fn2('2')\n",
                filename="obf_eval.py",
                required_functions=("compute_stage",),
            ),
        )

        # (c) if not False: raise
        probe(
            "W30-S2(c)",
            "ast_if_not_false_raise_stub",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"if not False:\n    raise RuntimeError('stubbed via not False')\n"
                b"def compute_stage(old_S, new_S):\n    return 0\n",
                filename="if_not_false_stub.py",
                required_functions=("compute_stage",),
            ),
        )

        # (d) SCALE_S = 1000 * 10**20 disguised constant (= 10**23 != 10**24)
        def test_disguised_scale_const() -> dict[str, Any]:
            d = tmp_path / "case_disguised_scale"
            shutil.copytree(clean_dir, d)
            (d / PRODUCER_FILE).write_text(
                CLEAN_PRODUCER_SRC.replace("10 ** 24", "1000 * 10 ** 20"),
                encoding="utf-8",
            )
            new_pin = rehash_file(d, PRODUCER_FILE)
            return run_verify(verify_fn, d, new_pin, clean_anchors)

        probe("W30-S2(d)", "cross_producer_disguised_scale_1000_x_10e20", "ast_json_binding", test_disguised_scale_const)

        # (e) DMAX set via default function arg def run(dmax=2000)
        def test_dmax_default_arg() -> dict[str, Any]:
            d = tmp_path / "case_dmax_default_arg"
            shutil.copytree(clean_dir, d)
            (d / PRODUCER_FILE).write_text(
                CLEAN_PRODUCER_SRC + "\ndef run(dmax=2000):\n    return dmax\n",
                encoding="utf-8",
            )
            new_pin = rehash_file(d, PRODUCER_FILE)
            return run_verify(verify_fn, d, new_pin, clean_anchors)

        probe("W30-S2(e)", "cross_producer_dmax_default_func_arg_2000", "ast_json_binding", test_dmax_default_arg)

        # (f) Duplicate q across two separate JSON files in the same bundle (same moment_weight_type)
        def test_dup_q_across_files() -> dict[str, Any]:
            d = tmp_path / "case_dup_q_cross_file"
            d.mkdir(parents=True, exist_ok=True)
            (d / PRODUCER_FILE).write_text(CLEAN_PRODUCER_SRC, encoding="utf-8")
            doc_a = make_result_doc("w_p", "w_p", [make_probe_row(q=11, mw="w_p", fam="w_p", old_s=100, new_s=80)])
            doc_b = make_result_doc("w_p", "w_p", [make_probe_row(q=11, mw="w_p", fam="w_p", old_s=100, new_s=70)])
            (d / "result_wp_part1.json").write_text(json.dumps(doc_a, indent=2) + "\n", encoding="utf-8")
            (d / "result_wp_part2.json").write_text(json.dumps(doc_b, indent=2) + "\n", encoding="utf-8")
            pin = write_manifest(d, [PRODUCER_FILE, "result_wp_part1.json", "result_wp_part2.json"])
            return verify_fn(
                d,
                expected_manifest_pin=pin,
                required_files=(PRODUCER_FILE, "result_wp_part1.json", "result_wp_part2.json"),
                required_producer_functions=EXPECTED_PRODUCER_FNS,
                result_jsons=("result_wp_part1.json", "result_wp_part2.json"),
                expected_moment_weight_types={
                    "result_wp_part1.json": "w_p",
                    "result_wp_part2.json": "w_p",
                },
            )

        probe("W30-S2(f)", "bundle_duplicate_q_across_two_json_files", "arithmetic_v2", test_dup_q_across_files)

        # (g) q=1 or q=4 composite/unit accepted as prime
        probe(
            "W30-S2(g)",
            "json_q_1_and_4_nonprime_accepted",
            "arithmetic_v2",
            lambda: validate_fn(
                {
                    "schema_version": 2,
                    "scale_S": str(10 ** 24),
                    "moment_weight_type": "w_p",
                    "rows": [
                        make_probe_row(q=1, mw="w_p", fam="w_p", old_s=100, new_s=80),
                        make_probe_row(q=4, mw="w_p", fam="w_p", old_s=100, new_s=90),
                    ],
                    "summary": {
                        "sum_delta_S": "-30",
                        "pass_only_sum_delta_S": "-30",
                    },
                },
                source_name="q1_q4.json",
            ),
        )

        # (h) pass_only_sum_delta_S tampered while sum_delta_S intact
        probe(
            "W30-S2(h)",
            "json_pass_only_sum_tampered_sum_intact",
            "summary_binding",
            lambda: validate_fn(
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
                        "pass_only_sum_delta_S": "-999",
                    },
                },
                source_name="tampered_pass_sum.json",
            ),
        )

        # (i) Symlink directory inside bundle
        def test_symlink_dir_inside_bundle() -> dict[str, Any]:
            d = tmp_path / "case_symlink_dir"
            outside = tmp_path / "outside_target_dir"
            outside.mkdir(parents=True, exist_ok=True)
            (outside / "sneaky.txt").write_text("outside", encoding="utf-8")
            shutil.copytree(clean_dir, d)
            (d / "linked_dir").symlink_to(outside, target_is_directory=True)
            return run_verify(verify_fn, d, clean_pin, clean_anchors)

        probe("W30-S2(i)", "bundle_symlink_dir_inside_bundle", "inventory_safety", test_symlink_dir_inside_bundle)

        # (j) BOM / UTF-8 weird whitespace in JSON keys
        probe(
            "W30-S2(j)",
            "json_bom_weird_whitespace_in_keys",
            "json_parser",
            lambda: gate.strict_json_loads(
                '{"q": 11, "\\ufeffq": 99, "q\\u00a0": 100, "scale_S ": "1000000000000000000000000"}'.encode("utf-8"),
                source_name="bom_ws_keys.json",
            ),
        )

        # (k) float returned via int.__truediv__
        probe(
            "W30-S2(k)",
            "ast_int_truediv_float_return",
            "ast_hygiene",
            lambda: gate.scan_python_ast(
                b"def compute_stage(old_S, new_S):\n    return int.__truediv__(new_S - old_S, 2)\n",
                filename="int_truediv.py",
                required_functions=("compute_stage",),
            ),
        )

        # (l) Manifest containing trailing spaces / CRLF ambiguity
        probe(
            "W30-S2(l)",
            "manifest_trailing_spaces_crlf_ambiguity",
            "manifest_parser",
            lambda: gate.parse_manifest(
                (f"{'a' * 64}  producer_stage.py \r\n").encode("utf-8")
            ),
        )

    print(f"GATE_UNDER_TEST: {gate_path}")
    print(f"GATE_SHA256: {sha256_hex(gate_path.read_bytes())}")
    print("| # | Origin | Probe | Category | Result | Detail |")
    print("| --- | --- | --- | --- | --- | --- |")

    orig_blocked = 0
    orig_bypassed = 0
    new_blocked = 0
    new_bypassed = 0
    for idx, origin, name, cat, res, detail in findings:
        safe_detail = detail.replace("|", "\\|").replace("\n", " ")
        print(f"| {idx} | {origin} | {name} | {cat} | {res} | {safe_detail} |")
        if origin == "W29-C4":
            if res == "BLOCKED":
                orig_blocked += 1
            else:
                orig_bypassed += 1
        else:
            if res == "BLOCKED":
                new_blocked += 1
            else:
                new_bypassed += 1

    total_blocked = orig_blocked + new_blocked
    total_bypassed = orig_bypassed + new_bypassed
    print(
        f"\nW29_C4_SUBSET: total={orig_blocked + orig_bypassed} blocked={orig_blocked} bypassed={orig_bypassed}"
    )
    print(
        f"W30_S2_NEW_SUBSET: total={new_blocked + new_bypassed} blocked={new_blocked} bypassed={new_bypassed}"
    )
    print(
        f"REDTEAM_V2_1_SUMMARY: total={len(findings)} blocked={total_blocked} bypassed={total_bypassed}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
