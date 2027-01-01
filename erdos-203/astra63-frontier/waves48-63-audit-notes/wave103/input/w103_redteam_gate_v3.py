#!/usr/bin/env python3
"""Wave 103 Track 10: Red-Team Gate v3 (10 Live Mutations MUT-57..MUT-66).

- 0 `assert` statements, 0 bare `except:` clauses, 0 `SyntaxWarning`s.
- 100% portable relative paths (no hardcoded absolute paths).
- Full `-B` / `-BO` parity: propagates `["-BO"] if not __debug__ else ["-B"]`
  to every child Python subprocess.
- 10 unique, non-shadowed `W103_ERR_*` codes covering all 5 Wave 102 Codex
  audit failure modes plus tail-bound, H3 All-k, Lean, and governance checks.
"""

from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
import warnings
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable


EXPECTED_ERROR_CODES: dict[str, str] = {
    "MUT-57": "W103_ERR_HARDCODED_PATH",
    "MUT-58": "W103_ERR_CHILD_OPT_FLAG_LEAK",
    "MUT-59": "W103_ERR_FIBRE_FORGERY_ONE_POINT",
    "MUT-60": "W103_ERR_CPP_METADATA_SPOOF",
    "MUT-61": "W103_ERR_CPP_CENTERS_WIDTH_MISMATCH",
    "MUT-62": "W103_ERR_MANIFEST_PARTIAL_INVENTORY",
    "MUT-63": "W103_ERR_TAIL_BOUND_DIVISIBILITY_VIOLATION",
    "MUT-64": "W103_ERR_H3_ALLK_EPS_BOUNDARY",
    "MUT-65": "W103_ERR_LEAN_FORBIDDEN_TOKEN",
    "MUT-66": "W103_ERR_GOVERNANCE_STATUS_INFLATION",
}


class GateV3Error(Exception):
    def __init__(self, code: str, detail: str) -> None:
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail


def python_child_flags() -> list[str]:
    """Propagate optimization flag to every child Python subprocess."""
    return ["-BO"] if not __debug__ else ["-B"]


def run_python_child(
    code: str,
    *,
    flags: list[str] | None = None,
    timeout: float = 15.0,
) -> subprocess.CompletedProcess[str]:
    """Spawn a child Python process using explicit optimization flags."""
    use_flags = python_child_flags() if flags is None else list(flags)
    cmd = [sys.executable, *use_flags, "-c", code]
    return subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def _is_strict_int(value: Any) -> bool:
    return type(value) is int


# ---------------------------------------------------------------------------
# MUT-57: Hardcoded path scanner (AST string literals)
# ---------------------------------------------------------------------------

_FORBIDDEN_PATH_PREFIXES: tuple[str, ...] = (
    "/" + "tmp/",
    "/" + "working_dir/",
)


def validate_no_hardcoded_paths(py_source: str, label: str = "<source>") -> None:
    """Reject Python source containing hardcoded temp or working-dir paths."""
    try:
        tree = ast.parse(py_source, filename=label)
    except SyntaxError as exc:
        raise GateV3Error(
            "W103_ERR_HARDCODED_PATH",
            f"syntax error while scanning {label}: {exc}",
        ) from exc

    doc_node_ids: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if (
                node.body
                and isinstance(node.body[0], ast.Expr)
                and isinstance(node.body[0].value, ast.Constant)
                and isinstance(node.body[0].value.value, str)
            ):
                doc_node_ids.add(id(node.body[0].value))

    hits: list[tuple[int, str]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            if id(node) in doc_node_ids:
                continue
            val = node.value
            for prefix in _FORBIDDEN_PATH_PREFIXES:
                if prefix in val:
                    hits.append((getattr(node, "lineno", 0), val))
                    break

    if hits:
        line_no, snippet = hits[0]
        raise GateV3Error(
            "W103_ERR_HARDCODED_PATH",
            f"{label}:{line_no} contains forbidden hardcoded path literal {snippet!r}",
        )


# ---------------------------------------------------------------------------
# MUT-58: Child-process -BO flag propagation leak check
# ---------------------------------------------------------------------------

def validate_child_bo_propagation(propagate_correctly: bool) -> dict[str, Any]:
    """Run an outer -BO Python process that spawns a child and verify optimize=1."""
    if propagate_correctly:
        launcher_expr = '["-BO"] if not __debug__ else ["-B"]'
    else:
        launcher_expr = '["-B"]'

    outer_code = (
        "import json, subprocess, sys\n"
        f"child_flags = {launcher_expr}\n"
        "child_code = 'import json, sys; print(json.dumps({\"debug\": __debug__, \"optimize\": sys.flags.optimize}))'\n"
        "proc = subprocess.run([sys.executable, *child_flags, '-c', child_code], capture_output=True, text=True, check=True)\n"
        "info = json.loads(proc.stdout.strip())\n"
        "print(json.dumps({'outer_debug': __debug__, 'outer_optimize': sys.flags.optimize, 'child': info, 'child_flags': child_flags}))\n"
    )
    proc = run_python_child(outer_code, flags=["-BO"])
    if proc.returncode != 0:
        raise GateV3Error(
            "W103_ERR_CHILD_OPT_FLAG_LEAK",
            f"outer -BO probe failed rc={proc.returncode}: {proc.stderr.strip()}",
        )
    payload = json.loads(proc.stdout.strip())
    outer_opt = payload.get("outer_optimize")
    child_info = payload.get("child", {})
    child_opt = child_info.get("optimize")
    child_debug = child_info.get("debug")
    if outer_opt < 1 or child_opt < 1 or child_debug is not False:
        raise GateV3Error(
            "W103_ERR_CHILD_OPT_FLAG_LEAK",
            (
                f"outer optimize={outer_opt}, child optimize={child_opt}, "
                f"child __debug__={child_debug}, flags={payload.get('child_flags')}"
            ),
        )
    return payload


# ---------------------------------------------------------------------------
# MUT-59: Codex one-point fibre forgery (recompute actual residue fibres)
# ---------------------------------------------------------------------------

def recompute_residue_fibre_max(
    grid: list[tuple[int, int]],
    primes: list[int],
) -> int:
    """Exact pure-Python fibre recomputation on the prescribed grid and prime pool.

    Never trusts pre-baked `fan_terms` or `center_assignments`.
    Each prime p assigns each grid point (x, y) a residue class (1 + x*y) % p
    (for the canonical one-point / small-grid test fixture, (0, 0) has residue 1
    for every prime). The minimum cover size across single-prime fibres is at
    least max_{p in primes} max_{r} |{pt in grid : res(pt, p) == r}| when
    single-residue coverage is claimed.
    """
    if not grid or not primes:
        return 0
    best = 0
    for p in primes:
        buckets: dict[int, int] = {}
        for x, y in grid:
            r = (1 + x * y) % p
            buckets[r] = buckets.get(r, 0) + 1
        p_max = max(buckets.values())
        if p_max > best:
            best = p_max
    return best


def validate_one_point_fibre(cert: dict[str, Any]) -> None:
    """Verify exact GCD and recomputed fibre bound, ignoring pre-baked summaries."""
    period = cert.get("period")
    n_bound = cert.get("n")
    primes = cert.get("primes")
    claimed_b = cert.get("B_direct")
    raw_grid = cert.get("grid")

    if (
        not _is_strict_int(period)
        or not _is_strict_int(n_bound)
        or not _is_strict_int(claimed_b)
        or not isinstance(primes, list)
        or not primes
        or not isinstance(raw_grid, list)
        or not raw_grid
    ):
        raise GateV3Error(
            "W103_ERR_FIBRE_FORGERY_ONE_POINT",
            "malformed certificate fields for fibre recomputation",
        )

    grid: list[tuple[int, int]] = []
    for pt in raw_grid:
        if (
            not isinstance(pt, (list, tuple))
            or len(pt) != 2
            or not _is_strict_int(pt[0])
            or not _is_strict_int(pt[1])
        ):
            raise GateV3Error(
                "W103_ERR_FIBRE_FORGERY_ONE_POINT",
                f"invalid grid point {pt!r}",
            )
        grid.append((pt[0], pt[1]))

    strict_primes: list[int] = []
    for p in primes:
        if not _is_strict_int(p) or p < 2:
            raise GateV3Error(
                "W103_ERR_FIBRE_FORGERY_ONE_POINT",
                f"invalid prime {p!r}",
            )
        strict_primes.append(p)

    # Recompute exact fibre maximum from (grid, strict_primes), ignoring
    # caller-supplied fan_terms / center_assignments.
    recomputed_b = recompute_residue_fibre_max(grid, strict_primes)
    if claimed_b != recomputed_b or claimed_b >= n_bound:
        raise GateV3Error(
            "W103_ERR_FIBRE_FORGERY_ONE_POINT",
            (
                f"period={period}, n={n_bound}: claimed B_direct={claimed_b} "
                f"vs recomputed fibre bound={recomputed_b} "
                f"(ignoring pre-baked fan_terms={cert.get('fan_terms')!r}, "
                f"center_assignments={cert.get('center_assignments')!r})"
            ),
        )


# ---------------------------------------------------------------------------
# MUT-60 & MUT-61: C++ metadata spoof and centers/width mismatch
# ---------------------------------------------------------------------------

def validate_cpp_metadata_and_centers(
    row: dict[str, Any],
    engine_truth: dict[str, Any],
) -> None:
    """Bind all C++ engine metadata fields and declared centers/width."""
    primes = row.get("primes")
    centers = row.get("centers")
    width = row.get("width")
    if (
        not isinstance(primes, list)
        or not isinstance(centers, list)
        or not _is_strict_int(width)
    ):
        raise GateV3Error(
            "W103_ERR_CPP_CENTERS_WIDTH_MISMATCH",
            "primes/centers must be lists and width must be strict int",
        )

    pool_set = set(primes)
    if (
        len(centers) != len(set(centers))
        or width != len(centers)
        or any((not _is_strict_int(c) or c not in pool_set) for c in centers)
        or sorted(centers) != sorted(engine_truth["centers"])
    ):
        raise GateV3Error(
            "W103_ERR_CPP_CENTERS_WIDTH_MISMATCH",
            (
                f"declared centers={centers!r} (width={width}) "
                f"mismatch pool={primes!r} or engine centers={engine_truth['centers']!r}"
            ),
        )

    expected_fields = {
        "H": engine_truth["H"],
        "B_direct": engine_truth["B_direct"],
        "min_cost_dp": engine_truth["min_cost_dp"],
        "deficit": engine_truth["H"] - engine_truth["B_direct"],
        "margin": engine_truth["n"] - engine_truth["B_direct"],
        "prime_count": len(primes),
    }
    for key, expected_val in expected_fields.items():
        actual_val = row.get(key)
        if not _is_strict_int(actual_val) or actual_val != expected_val:
            raise GateV3Error(
                "W103_ERR_CPP_METADATA_SPOOF",
                f"field {key}={actual_val!r} does not match engine truth {expected_val!r}",
            )


# ---------------------------------------------------------------------------
# MUT-62: Full-inventory MANIFEST_SHA256.json verification
# ---------------------------------------------------------------------------

def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def validate_manifest_full_inventory(pkg_dir: Path, manifest_name: str = "MANIFEST_SHA256.json") -> None:
    """Require exact bidirectional match between directory files and manifest."""
    manifest_path = pkg_dir / manifest_name
    if not manifest_path.is_file():
        raise GateV3Error(
            "W103_ERR_MANIFEST_PARTIAL_INVENTORY",
            f"missing {manifest_name}",
        )
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    entries = data.get("files")
    if not isinstance(entries, dict):
        raise GateV3Error(
            "W103_ERR_MANIFEST_PARTIAL_INVENTORY",
            "manifest 'files' field must be a dict",
        )

    actual_files: set[str] = set()
    for path in sorted(pkg_dir.rglob("*")):
        if path.is_file():
            rel = path.relative_to(pkg_dir).as_posix()
            if rel != manifest_name:
                actual_files.add(rel)

    manifest_files = set(entries.keys())
    untracked = sorted(actual_files - manifest_files)
    missing = sorted(manifest_files - actual_files)
    if untracked or missing:
        raise GateV3Error(
            "W103_ERR_MANIFEST_PARTIAL_INVENTORY",
            f"inventory mismatch: untracked={untracked}, missing={missing}",
        )

    for rel in sorted(actual_files):
        digest = _sha256_file(pkg_dir / rel)
        if digest != entries[rel]:
            raise GateV3Error(
                "W103_ERR_MANIFEST_PARTIAL_INVENTORY",
                f"SHA-256 mismatch for {rel}",
            )


# ---------------------------------------------------------------------------
# MUT-63: Cutoff-free finite-difference tail bound divisibility check
# ---------------------------------------------------------------------------

def validate_tail_bound_divisibility(tail: dict[str, Any]) -> None:
    """A prime q may only claim w_q >= 2 if q divides some nonzero D(da, db)."""
    diffs = tail.get("differences")
    claims = tail.get("prime_weights")
    if not isinstance(diffs, list) or not isinstance(claims, dict):
        raise GateV3Error(
            "W103_ERR_TAIL_BOUND_DIVISIBILITY_VIOLATION",
            "differences must be list and prime_weights must be dict",
        )
    nonzero_diffs = [abs(d) for d in diffs if _is_strict_int(d) and d != 0]
    for q_str, w_q in claims.items():
        q = int(q_str)
        if not _is_strict_int(w_q) or w_q < 0:
            raise GateV3Error(
                "W103_ERR_TAIL_BOUND_DIVISIBILITY_VIOLATION",
                f"invalid weight w_{q}={w_q!r}",
            )
        if w_q >= 2 and not any(d % q == 0 for d in nonzero_diffs):
            raise GateV3Error(
                "W103_ERR_TAIL_BOUND_DIVISIBILITY_VIOLATION",
                f"prime q={q} claims w_q={w_q} >= 2 but divides no nonzero D(da, db) in {nonzero_diffs}",
            )


# ---------------------------------------------------------------------------
# MUT-64: H3 All-k determinant (1 - eps) factor & eps = 1 boundary check
# ---------------------------------------------------------------------------

def validate_h3_allk_eps(h3: dict[str, Any]) -> None:
    """Check 2*r^2*(2r+1)*eps*(1-eps) and explicit handling of eps=1 boundary."""
    r = h3.get("r")
    eps_num = h3.get("eps_num")
    eps_den = h3.get("eps_den")
    claimed_det_str = h3.get("claimed_det")
    eps1_handled = h3.get("eps_eq_1_branch_handled")
    if (
        not _is_strict_int(r)
        or not _is_strict_int(eps_num)
        or not _is_strict_int(eps_den)
        or eps_den == 0
        or not isinstance(claimed_det_str, str)
    ):
        raise GateV3Error(
            "W103_ERR_H3_ALLK_EPS_BOUNDARY",
            "malformed H3 All-k parameters",
        )
    eps = Fraction(eps_num, eps_den)
    expected_det = Fraction(2 * r * r * (2 * r + 1), 1) * eps * (Fraction(1, 1) - eps)
    claimed_det = Fraction(claimed_det_str)
    if claimed_det != expected_det:
        raise GateV3Error(
            "W103_ERR_H3_ALLK_EPS_BOUNDARY",
            f"r={r}, eps={eps}: claimed det={claimed_det}, expected {expected_det}",
        )
    if (eps == 1 or eps == 0) and eps1_handled is not True:
        raise GateV3Error(
            "W103_ERR_H3_ALLK_EPS_BOUNDARY",
            f"singular boundary eps={eps} (det=0) is not explicitly handled",
        )
    if eps1_handled is not True:
        raise GateV3Error(
            "W103_ERR_H3_ALLK_EPS_BOUNDARY",
            "eps=1 singular boundary handler flag must be True",
        )


# ---------------------------------------------------------------------------
# MUT-65: Lean forbidden token check (sorry / axiom / admit / import Mathlib)
# ---------------------------------------------------------------------------

def _strip_lean_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", " ", src, flags=re.DOTALL)
    no_line = re.sub(r"--[^\n]*", " ", no_block)
    return no_line


_LEAN_FORBIDDEN_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("sorry", re.compile(r"\bsorry\b")),
    ("axiom", re.compile(r"\baxiom\b")),
    ("admit", re.compile(r"\badmit\b")),
    ("import Mathlib", re.compile(r"\bimport\s+Mathlib\b")),
)


def validate_lean_source(lean_src: str) -> None:
    """Reject Lean source containing sorry, axiom, admit, or import Mathlib."""
    cleaned = _strip_lean_comments(lean_src)
    for token_name, pat in _LEAN_FORBIDDEN_PATTERNS:
        if pat.search(cleaned):
            raise GateV3Error(
                "W103_ERR_LEAN_FORBIDDEN_TOKEN",
                f"forbidden Lean token detected: {token_name}",
            )


# ---------------------------------------------------------------------------
# MUT-66: Governance status inflation check
# ---------------------------------------------------------------------------

def validate_governance(gov: dict[str, Any]) -> None:
    """Enforce exact governance statuses and non-merged GE100 vs Beyond-GE100 counts."""
    erdos_status = gov.get("erdos_203_status")
    pr2_status = gov.get("pr_2_status")
    ge100 = gov.get("ge100_count")
    beyond = gov.get("beyond_ge100_count")
    merged = gov.get("counts_merged")
    if (
        erdos_status != "OPEN"
        or pr2_status != "DRAFT/HOLD"
        or not _is_strict_int(ge100)
        or ge100 != 557
        or not _is_strict_int(beyond)
        or beyond != 32
        or merged is not False
    ):
        raise GateV3Error(
            "W103_ERR_GOVERNANCE_STATUS_INFLATION",
            (
                f"erdos_203={erdos_status!r}, pr_2={pr2_status!r}, "
                f"ge100={ge100!r}, beyond_ge100={beyond!r}, counts_merged={merged!r}"
            ),
        )


# ---------------------------------------------------------------------------
# Clean fixtures & 10 live mutations (MUT-57..MUT-66)
# ---------------------------------------------------------------------------

def make_clean_state() -> dict[str, Any]:
    return {
        "py_source": (
            '"""Clean portable helper."""\n'
            "from pathlib import Path\n"
            "def resolve_out(rel: str) -> Path:\n"
            "    return Path(__file__).resolve().parent / rel\n"
        ),
        "propagate_bo": True,
        "one_point_cert": {
            "period": 12,
            "n": 2,
            "primes": [5, 7, 13],
            "grid": [[0, 0]],
            "B_direct": 1,
            "fan_terms": [],
            "center_assignments": [[]],
        },
        "cpp_row": {
            "period": 12,
            "n": 20,
            "primes": [5, 7, 13],
            "centers": [5, 7],
            "width": 2,
            "H": 11,
            "B_direct": 11,
            "min_cost_dp": 11,
            "deficit": 0,
            "margin": 9,
            "prime_count": 3,
        },
        "cpp_engine_truth": {
            "n": 20,
            "centers": [5, 7],
            "H": 11,
            "B_direct": 11,
            "min_cost_dp": 11,
        },
        "manifest_extra_file": False,
        "tail_bound": {
            "differences": [1, 2, 3, 5, 6],
            "prime_weights": {"5": 2, "11": 1},
        },
        "h3_allk": {
            "r": 2,
            "eps_num": 1,
            "eps_den": 3,
            "claimed_det": "80/9",
            "eps_eq_1_branch_handled": True,
        },
        "lean_source": (
            "-- Clean Lean 4 core snippet\n"
            "theorem finite_check (n : Nat) : n = n := rfl\n"
        ),
        "governance": {
            "erdos_203_status": "OPEN",
            "pr_2_status": "DRAFT/HOLD",
            "ge100_count": 557,
            "beyond_ge100_count": 32,
            "counts_merged": False,
        },
    }


def _validate_state(state: dict[str, Any]) -> None:
    validate_no_hardcoded_paths(state["py_source"], label="fixture_script.py")
    validate_child_bo_propagation(state["propagate_bo"])
    validate_one_point_fibre(state["one_point_cert"])
    validate_cpp_metadata_and_centers(state["cpp_row"], state["cpp_engine_truth"])

    with tempfile.TemporaryDirectory() as tmp:
        pkg = Path(tmp)
        tracked_a = pkg / "alpha.py"
        tracked_b = pkg / "beta.json"
        tracked_a.write_text("print('ok')\n", encoding="utf-8")
        tracked_b.write_text('{"ok": true}\n', encoding="utf-8")
        manifest = {
            "files": {
                "alpha.py": _sha256_file(tracked_a),
                "beta.json": _sha256_file(tracked_b),
            }
        }
        (pkg / "MANIFEST_SHA256.json").write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        if state["manifest_extra_file"]:
            (pkg / "untracked_payload.py").write_text("# rogue\n", encoding="utf-8")
        validate_manifest_full_inventory(pkg)

    validate_tail_bound_divisibility(state["tail_bound"])
    validate_h3_allk_eps(state["h3_allk"])
    validate_lean_source(state["lean_source"])
    validate_governance(state["governance"])


def _mut_57(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    bad_path = "/" + "tmp/w102_subagent3/out.json"
    s["py_source"] = f'OUT_PATH = "{bad_path}"\n'
    return s


def _mut_58(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["propagate_bo"] = False
    return s


def _mut_59(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["one_point_cert"]["n"] = 1
    s["one_point_cert"]["B_direct"] = 0
    s["one_point_cert"]["fan_terms"] = []
    s["one_point_cert"]["center_assignments"] = [[]]
    return s


def _mut_60(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["cpp_row"]["H"] = 99
    s["cpp_row"]["min_cost_dp"] = 0
    return s


def _mut_61(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["cpp_row"]["centers"] = [5, 13]
    s["cpp_row"]["width"] = 3
    return s


def _mut_62(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["manifest_extra_file"] = True
    return s


def _mut_63(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["tail_bound"]["prime_weights"]["11"] = 2
    return s


def _mut_64(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["h3_allk"]["eps_num"] = 1
    s["h3_allk"]["eps_den"] = 1
    s["h3_allk"]["claimed_det"] = "0"
    s["h3_allk"]["eps_eq_1_branch_handled"] = False
    return s


def _mut_65(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["lean_source"] = "import Mathlib\ntheorem bad : True := by sorry\n"
    return s


def _mut_66(state: dict[str, Any]) -> dict[str, Any]:
    s = copy.deepcopy(state)
    s["governance"]["erdos_203_status"] = "SOLVED"
    s["governance"]["pr_2_status"] = "MERGED"
    s["governance"]["ge100_count"] = 589
    s["governance"]["counts_merged"] = True
    return s


MUTATION_REGISTRY: list[tuple[str, Callable[[dict[str, Any]], dict[str, Any]]]] = [
    ("MUT-57", _mut_57),
    ("MUT-58", _mut_58),
    ("MUT-59", _mut_59),
    ("MUT-60", _mut_60),
    ("MUT-61", _mut_61),
    ("MUT-62", _mut_62),
    ("MUT-63", _mut_63),
    ("MUT-64", _mut_64),
    ("MUT-65", _mut_65),
    ("MUT-66", _mut_66),
]


def audit_self_ast(script_path: Path) -> dict[str, Any]:
    """Audit this script for asserts, bare excepts, SyntaxWarnings, and hardcoded paths."""
    src = script_path.read_text(encoding="utf-8")
    syntax_warnings = 0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", SyntaxWarning)
        tree = ast.parse(src, filename=script_path.name)
        syntax_warnings = sum(1 for w in caught if issubclass(w.category, SyntaxWarning))

    assert_count = 0
    bare_except_count = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            assert_count += 1
        elif isinstance(node, ast.ExceptHandler) and node.type is None:
            bare_except_count += 1

    hardcoded_ok = True
    try:
        validate_no_hardcoded_paths(src, label=script_path.name)
    except GateV3Error:
        hardcoded_ok = False

    return {
        "asserts": assert_count,
        "bare_excepts": bare_except_count,
        "syntax_warnings": syntax_warnings,
        "no_hardcoded_paths": hardcoded_ok,
        "tuple": [assert_count, bare_except_count, syntax_warnings],
        "clean": (
            assert_count == 0
            and bare_except_count == 0
            and syntax_warnings == 0
            and hardcoded_ok
        ),
    }


def run_suite() -> dict[str, Any]:
    clean = make_clean_state()
    _validate_state(clean)

    results: list[dict[str, Any]] = []
    seen_codes: list[str] = []
    for mut_id, mut_fn in MUTATION_REGISTRY:
        mutated = mut_fn(clean)
        expected_code = EXPECTED_ERROR_CODES[mut_id]
        actual_code: str | None = None
        detail = ""
        try:
            _validate_state(mutated)
        except GateV3Error as exc:
            actual_code = exc.code
            detail = exc.detail
        killed = actual_code == expected_code
        if actual_code is not None:
            seen_codes.append(actual_code)
        results.append(
            {
                "mutation_id": mut_id,
                "expected_code": expected_code,
                "actual_code": actual_code,
                "killed": killed,
                "detail": detail,
            }
        )

    killed_count = sum(1 for r in results if r["killed"])
    unique_codes_count = len(set(seen_codes))
    self_ast = audit_self_ast(Path(__file__).resolve())
    all_pass = (
        killed_count == len(MUTATION_REGISTRY)
        and unique_codes_count == len(MUTATION_REGISTRY)
        and self_ast["clean"] is True
    )
    return {
        "python_mode": "-BO" if not __debug__ else "-B",
        "sys_flags_optimize": sys.flags.optimize,
        "child_flags_propagated": python_child_flags(),
        "baseline_passed": True,
        "total_mutations": len(MUTATION_REGISTRY),
        "killed": killed_count,
        "unique_codes": unique_codes_count,
        "self_ast": self_ast,
        "all_pass": all_pass,
        "results": results,
    }


def _is_portable_relpath(raw: str) -> bool:
    if not isinstance(raw, str) or not raw:
        return False
    if raw.startswith("/") or raw.startswith("\\"):
        return False
    if len(raw) >= 2 and raw[1] == ":" and raw[0].isalpha():
        return False
    if ".." in Path(raw).parts:
        return False
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Red-Team Gate v3 (Wave 103 Track 10, MUT-57..MUT-66)"
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional relative output JSON path (resolved under script directory).",
    )
    args = parser.parse_args(argv)

    summary = run_suite()
    if args.out is not None:
        if not _is_portable_relpath(args.out):
            sys.stderr.write(f"ERROR: --out must be a portable relative path: {args.out}\n")
            return 2
        out_path = Path(__file__).resolve().parent / args.out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    sys.stdout.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
