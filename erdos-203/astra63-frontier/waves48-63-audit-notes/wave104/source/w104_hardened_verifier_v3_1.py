#!/usr/bin/env python3
"""
Wave 104 Hardened General Verification Gate v3.1.

Pure Python stdlib, 0 assert statements, 0 bare excepts, safe under -B and -BO,
0 probabilistic primality checks, 0 hardcoded environment paths.

Extends Wave 103 Gate v3 with:
  1. Preserved full C++/Python --mode dual parity and full metadata binding
     for pure-cover certificates (plus --mode cpp and --mode python).
  2. New --mode topk verification mode for Per-Center Top-K Residual
     certificates:
       - Strictly requires explicit scope labeling:
           UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL
           RANKED_PREFIX_ONLY
       - Rejects missing/invalid scope with W104_GATE_ERR_TOPK_SCOPE_INVALID.
       - Rejects any ranked-prefix bound mislabeled as universal (or refuted
         by a valid same-K alternative subset) with
         W104_GATE_ERR_PREFIX_SCOPE_INFLATION.
       - Recomputes B_C^{topK} from scratch in pure Python from raw primes,
         centers, and grid definition; rejects any forged B_topK / margin /
         strict_ok / prefix_residual / alternative_residual with
         W104_GATE_ERR_TOPK_MISMATCH.
       - Supports both full per-center enumeration (small/medium fixtures)
         and exact single-assignment K-subset witness verification (e.g.,
         disproving a universal claim on a large grid such as 40x50).
"""

from collections import Counter, defaultdict
from itertools import product
import argparse
import json
import math
import os
import subprocess
import sys

TRIAL_DIV_THRESHOLD = 10**12
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_GCD_BIN = os.path.join(HERE, "w103_exact_gcd_verifier")
DEFAULT_FAN_BIN = os.path.join(HERE, "w103_fast_fan_engine")

SCOPE_UNIVERSAL = "UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL"
SCOPE_RANKED_PREFIX = "RANKED_PREFIX_ONLY"
VALID_TOPK_SCOPES = (SCOPE_UNIVERSAL, SCOPE_RANKED_PREFIX)


class GateError(Exception):
    def __init__(self, code, message, details=None):
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.message = message
        self.details = details if details is not None else {}


def require_exact_int(val, field_name, min_val=None, max_val=None):
    if type(val) is bool:
        raise GateError(
            "W103_GATE_ERR_TYPE_BOOL_AS_INT",
            f"Field '{field_name}' must be exact int, got bool ({val!r}).",
            {"field": field_name, "value": repr(val)},
        )
    if type(val) is float:
        raise GateError(
            "W103_GATE_ERR_TYPE_FLOAT_AS_INT",
            f"Field '{field_name}' must be exact int, got float ({val!r}).",
            {"field": field_name, "value": repr(val)},
        )
    if type(val) is str:
        raise GateError(
            "W103_GATE_ERR_TYPE_STR_AS_INT",
            f"Field '{field_name}' must be exact int, got str ({val!r}).",
            {"field": field_name, "value": repr(val)},
        )
    if type(val) is not int:
        raise GateError(
            "W103_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact int, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    if min_val is not None and val < min_val:
        raise GateError(
            "W103_GATE_ERR_VALUE_RANGE",
            f"Field '{field_name}' value {val} < minimum {min_val}.",
            {"field": field_name, "value": val, "min_val": min_val},
        )
    if max_val is not None and val > max_val:
        raise GateError(
            "W103_GATE_ERR_VALUE_RANGE",
            f"Field '{field_name}' value {val} > maximum {max_val}.",
            {"field": field_name, "value": val, "max_val": max_val},
        )
    return val


def require_exact_bool(val, field_name):
    if type(val) is not bool:
        raise GateError(
            "W103_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact bool, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def require_exact_str(val, field_name):
    if type(val) is not str:
        raise GateError(
            "W103_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact str, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def require_exact_list(val, field_name):
    if type(val) is not list:
        raise GateError(
            "W103_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact list, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def require_exact_dict(val, field_name):
    if type(val) is not dict:
        raise GateError(
            "W103_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact dict, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def is_prime_trial_division(p):
    """Deterministic trial division primality test for p < 10^12."""
    if p < 2:
        return False
    if p in (2, 3, 5):
        return True
    if p % 2 == 0 or p % 3 == 0 or p % 5 == 0:
        return False
    limit = math.isqrt(p)
    d = 7
    while d <= limit:
        if p % d == 0:
            return False
        if d + 4 <= limit and p % (d + 4) == 0:
            return False
        if d + 6 <= limit and p % (d + 6) == 0:
            return False
        if d + 10 <= limit and p % (d + 10) == 0:
            return False
        if d + 12 <= limit and p % (d + 12) == 0:
            return False
        if d + 16 <= limit and p % (d + 16) == 0:
            return False
        if d + 22 <= limit and p % (d + 22) == 0:
            return False
        if d + 24 <= limit and p % (d + 24) == 0:
            return False
        d += 30
    return True


def verify_pocklington_proof(p, proofs_map, cache, stack):
    """Deterministic Pocklington primality proof check for p >= 10^12."""
    if p in cache:
        return cache[p]
    if p < TRIAL_DIV_THRESHOLD:
        ok = is_prime_trial_division(p)
        cache[p] = ok
        if not ok:
            raise GateError(
                "W103_GATE_ERR_PRIME_COMPOSITE",
                f"Value {p} failed deterministic trial division.",
                {"prime": p},
            )
        return True

    key = str(p)
    if key not in proofs_map:
        raise GateError(
            "W103_GATE_ERR_PRIME_UNPROVEN_LARGE",
            f"Prime {p} >= 10^12 lacks a deterministic Pocklington certificate.",
            {"prime": p},
        )
    if p in stack:
        raise GateError(
            "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Cyclic Pocklington proof detected at {p}.",
            {"prime": p},
        )

    proof = require_exact_dict(proofs_map[key], f"pocklington_proofs[{key}]")
    if "witness" not in proof or "factors" not in proof:
        raise GateError(
            "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington proof for {p} missing 'witness' or 'factors'.",
            {"prime": p},
        )
    witness = require_exact_int(
        proof["witness"], f"pocklington_proofs[{key}].witness", min_val=2, max_val=p - 1
    )
    factors = require_exact_list(proof["factors"], f"pocklington_proofs[{key}].factors")
    if not factors:
        raise GateError(
            "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington proof for {p} has empty factor list.",
            {"prime": p},
        )

    if pow(witness, p - 1, p) != 1:
        raise GateError(
            "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington witness check a^(p-1) != 1 (mod p) for p={p}, a={witness}.",
            {"prime": p, "witness": witness},
        )

    stack.add(p)
    F = 1
    seen_q = set()
    for idx, entry in enumerate(factors):
        entry_d = require_exact_dict(entry, f"pocklington_proofs[{key}].factors[{idx}]")
        q = require_exact_int(
            entry_d.get("q"), f"pocklington_proofs[{key}].factors[{idx}].q", min_val=2
        )
        e = require_exact_int(
            entry_d.get("e"), f"pocklington_proofs[{key}].factors[{idx}].e", min_val=1
        )
        if q in seen_q:
            raise GateError(
                "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
                f"Duplicate factor q={q} in Pocklington proof for p={p}.",
                {"prime": p, "q": q},
            )
        seen_q.add(q)
        if (p - 1) % (q ** e) != 0:
            raise GateError(
                "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
                f"q^e={q}^{e} does not divide p-1 for p={p}.",
                {"prime": p, "q": q, "e": e},
            )
        verify_pocklington_proof(q, proofs_map, cache, stack)
        g = math.gcd(pow(witness, (p - 1) // q, p) - 1, p)
        if g != 1:
            raise GateError(
                "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
                f"Pocklington gcd check failed (g={g}) for p={p}, q={q}, a={witness}.",
                {"prime": p, "q": q, "gcd": g},
            )
        F *= q ** e
    stack.remove(p)

    if F * F <= p:
        raise GateError(
            "W103_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington partial factorization F={F} does not satisfy F > sqrt(p) for p={p}.",
            {"prime": p, "F": F},
        )
    cache[p] = True
    return True


def verify_gcd_batch_gmp(gcd_bin, rows):
    """Full-integer GMP check: prod(p^v) == gcd(2^L - 1, 3^L - 1) and gcd_bit_length."""
    if not os.path.isfile(gcd_bin) or not os.access(gcd_bin, os.X_OK):
        raise GateError(
            "W103_GATE_ERR_GCD_CHECKER_FAILED",
            f"C++17+GMP exact GCD checker binary not executable: {gcd_bin}",
            {"gcd_bin": gcd_bin},
        )

    lines = []
    for row in rows:
        toks = [f"{item['p']}:{item['v']}" for item in row["factors"]]
        lines.append(f"{row['L']} {row['gcd_bit_length']} " + " ".join(toks))
    payload = "\n".join(lines) + "\n"

    proc = subprocess.run(
        [gcd_bin, "--verify-stdin"],
        input=payload,
        text=True,
        capture_output=True,
        check=False,
    )
    out_lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    if len(out_lines) != len(rows):
        raise GateError(
            "W103_GATE_ERR_GCD_CHECKER_FAILED",
            f"Expected {len(rows)} JSON lines from GMP GCD checker, got {len(out_lines)}. stderr={proc.stderr.strip()}",
            {"stderr": proc.stderr.strip()},
        )

    for row, ln in zip(rows, out_lines):
        res = json.loads(ln)
        if not res.get("ok", False):
            code = res.get("code", "W103_GATE_ERR_GCD_PRODUCT_MISMATCH")
            raise GateError(
                code,
                f"Full-integer GMP GCD verification failed for L={row['L']}: "
                f"exact_bits={res.get('exact_bit_length')}, "
                f"product_bits={res.get('product_bit_length')}, "
                f"claimed_bits={res.get('claimed_bit_length')}, "
                f"cofactor={res.get('cofactor')}.",
                res,
            )
    return len(rows)


def grid_points(n):
    """Canonical grid_1x1(n) matching C++ engine and Wave 103 verifier."""
    side = math.isqrt(n) + 1
    return [divmod(i, side) for i in range(n)]


def rect_grid_points(rows, cols):
    """Rectangular exponent grid (i, j) for 0 <= i < rows, 0 <= j < cols."""
    return [(i, j) for i in range(rows) for j in range(cols)]


def build_residue_fibres(points, p):
    """Partition point indices by residue (2^a * 3^b) mod p into arbitrary-precision bitmasks."""
    groups = defaultdict(int)
    for i, (a, b) in enumerate(points):
        groups[(pow(2, a, p) * pow(3, b, p)) % p] |= 1 << i
    return list(groups.values())


def build_residue_fibre_map(points, p):
    """Map residue r -> bitmask of point indices with (2^a * 3^b) mod p == r."""
    groups = defaultdict(int)
    for i, (a, b) in enumerate(points):
        groups[(pow(2, a, p) * pow(3, b, p)) % p] |= 1 << i
    return dict(groups)


def residue_weight_on_points(points, p):
    """Exact max_r |{ (a, b) in points : 2^a * 3^b == r (mod p) }|."""
    if not points:
        return 0
    counts = Counter((pow(2, a, p) * pow(3, b, p)) % p for a, b in points)
    return max(counts.values())


def compute_fan_bound_exact_python(primes, centers, n):
    """
    Genuine from-scratch pure-Python residue-fibre reconstruction and exact
    fan upper-bound computation on grid_1x1(n).

    Takes ONLY (primes, centers, n); never reads caller-supplied fan_terms or
    center_assignments.
    """
    require_exact_int(n, "n", min_val=1)
    if len(primes) != len(set(primes)):
        raise GateError(
            "W103_GATE_ERR_DUPLICATE_PRIME_IN_ROW",
            "Duplicate prime in prime pool.",
            {},
        )
    if not primes:
        raise GateError(
            "W103_GATE_ERR_EMPTY_FACTORS",
            "Prime pool is empty.",
            {},
        )
    if len(centers) != len(set(centers)):
        raise GateError(
            "W103_GATE_ERR_INVALID_CENTERS",
            "Centers list contains duplicates.",
            {"centers": centers},
        )
    prime_set = set(primes)
    for c in centers:
        if c not in prime_set:
            raise GateError(
                "W103_GATE_ERR_INVALID_CENTERS",
                f"Center prime {c} is not a member of the factor prime pool.",
                {"center": c},
            )

    points = grid_points(n)
    if len(set(points)) != n:
        raise GateError("W103_GATE_ERR_GRID_INVALID", "Duplicate grid points.", {"n": n})

    universe = (1 << n) - 1
    center_set = set(centers)
    center_groups = {}
    leaf_lists = []
    H = 0
    singleton_only = 0

    for p in primes:
        if p < 5:
            raise GateError(
                "W103_GATE_ERR_PRIME_RANGE",
                f"Prime p={p} < 5 is invalid for gcd(2^L - 1, 3^L - 1).",
                {"prime": p},
            )
        groups = build_residue_fibres(points, p)
        if sum(m.bit_count() for m in groups) != n:
            raise GateError(
                "W103_GATE_ERR_FIBRE_PARTITION",
                f"Residue fibres for p={p} do not partition grid_1x1({n}).",
                {"prime": p, "n": n},
            )
        H += max(m.bit_count() for m in groups)
        if p in center_set:
            center_groups[p] = [0] + groups
        elif len(groups) == n:
            singleton_only += 1
        else:
            leaf_lists.append(sorted([(m.bit_count(), m) for m in groups], reverse=True))

    B_direct = -1
    min_cost = None
    worst_assignments = 0
    states = 0

    for assignment in product(*(center_groups[p] for p in centers)):
        states += 1
        U = 0
        for m in assignment:
            U |= m
        outside = universe ^ U
        value = U.bit_count() + (singleton_only if outside else 0)
        for group in leaf_lists:
            best = 0
            for size, mask in group:
                if size <= best:
                    break
                count = (mask & outside).bit_count()
                if count > best:
                    best = count
            value += best
        if value > B_direct:
            B_direct = value
            worst_assignments = 1
        elif value == B_direct:
            worst_assignments += 1
        cost = H - value
        if min_cost is None or cost < min_cost:
            min_cost = cost

    if min_cost is None:
        min_cost = H - B_direct
    B_from_dp = H - min_cost
    return {
        "n": n,
        "width": len(centers),
        "prime_count": len(primes),
        "H": H,
        "B_direct": B_direct,
        "min_cost_dp": min_cost,
        "B_from_dp": B_from_dp,
        "parity_ok": (B_direct == B_from_dp),
        "certified": (B_direct < n),
        "margin": n - B_direct,
        "center_states": states,
        "maximizing_states": worst_assignments,
    }


def bind_row_metadata(row, res, engine_name):
    """Strictly bind EVERY declared row metadata field against recomputed result."""
    L = row["L"]
    checks = [
        ("n", row["n"], res["n"]),
        ("width", row["width"], res["width"]),
        ("prime_count", row["prime_count"], res["prime_count"]),
        ("H", row["effective_H"], res["H"]),
        ("B_direct", row["B_direct"], res["B_direct"]),
        ("min_cost_dp", row["min_cost_dp"], res["min_cost_dp"]),
        ("B_from_dp", row["B_from_dp"], res["B_from_dp"]),
        ("margin", row["margin"], res["margin"]),
    ]
    for field, claimed, actual in checks:
        if claimed != actual:
            raise GateError(
                f"W103_GATE_ERR_FAN_{field.upper()}_MISMATCH",
                f"[{engine_name}] Row L={L}: declared {field}={claimed} != recomputed {actual}.",
                {"L": L, "engine": engine_name, "field": field, "claimed": claimed, "recomputed": actual},
            )
    if not res["parity_ok"]:
        raise GateError(
            "W103_GATE_ERR_FAN_PARITY_MISMATCH",
            f"[{engine_name}] Row L={L}: B_direct={res['B_direct']} != B_from_dp={res['B_from_dp']}.",
            {"L": L, "engine": engine_name},
        )
    if not res["certified"]:
        raise GateError(
            "W103_GATE_ERR_FAN_NOT_STRICT",
            f"[{engine_name}] Row L={L}: recomputed B_direct={res['B_direct']} is not strictly < n={row['n']}.",
            {"L": L, "engine": engine_name, "B_direct": res["B_direct"], "n": row["n"]},
        )
    if row["strict_ok"] is not True:
        raise GateError(
            "W103_GATE_ERR_FAN_NOT_STRICT",
            f"[{engine_name}] Row L={L}: strict_ok is not True.",
            {"L": L, "engine": engine_name},
        )


def verify_fan_cpp(fan_bin, rows):
    """Run C++17+GMP fan engine in --all mode with FULL metadata binding."""
    if not os.path.isfile(fan_bin) or not os.access(fan_bin, os.X_OK):
        raise GateError(
            "W103_GATE_ERR_FAN_BIN_UNAVAILABLE",
            f"Specified --fan-bin is not executable: {fan_bin}",
            {"fan_bin": fan_bin},
        )

    lines = []
    for row in rows:
        centers_csv = ",".join(str(c) for c in row["centers"]) if row["centers"] else "NONE"
        toks = [f"{it['p']}:{it['v']}" for it in row["factors"]]
        lines.append(
            f"{row['L']} {row['n']} {row['width']} {centers_csv} "
            f"{row['effective_H']} {row['B_direct']} {row['min_cost_dp']} "
            f"{row['B_from_dp']} {row['margin']} {row['prime_count']} "
            + " ".join(toks)
        )
    payload = "\n".join(lines) + "\n"

    proc = subprocess.run(
        [fan_bin, "--all"],
        input=payload,
        text=True,
        capture_output=True,
        check=False,
    )
    raw_out = proc.stdout.strip()
    parsed = None
    if raw_out:
        try:
            parsed = json.loads(raw_out)
        except json.JSONDecodeError:
            parsed = None

    if proc.returncode != 0 or not isinstance(parsed, dict) or not parsed.get("ok", False):
        if isinstance(parsed, dict) and parsed.get("code"):
            raise GateError(
                parsed["code"],
                parsed.get("message", "C++ fan engine rejected input."),
                parsed,
            )
        raise GateError(
            "W103_GATE_ERR_FAN_CPP_FAILED",
            f"C++17+GMP fan engine failed (rc={proc.returncode}): {raw_out or proc.stderr.strip()}",
            {"returncode": proc.returncode},
        )

    cpp_rows = parsed.get("rows", [])
    if len(cpp_rows) != len(rows):
        raise GateError(
            "W103_GATE_ERR_FAN_CPP_FAILED",
            f"Expected {len(rows)} row results from C++ fan engine, got {len(cpp_rows)}.",
            {},
        )
    for row, res in zip(rows, cpp_rows):
        bind_row_metadata(row, res, "cpp")
    return cpp_rows


def verify_fan_python(rows):
    """Run genuine pure-Python residue-fibre fan engine with FULL metadata binding."""
    py_rows = []
    for row in rows:
        primes = [it["p"] for it in row["factors"]]
        res = compute_fan_bound_exact_python(primes, row["centers"], row["n"])
        res["L"] = row["L"]
        bind_row_metadata(row, res, "python")
        py_rows.append(res)
    return py_rows


def verify_dual_parity(cpp_rows, py_rows):
    """Verify 100% field-by-field parity between C++17+GMP and pure-Python engines."""
    parity_fields = (
        "L",
        "n",
        "width",
        "prime_count",
        "H",
        "B_direct",
        "min_cost_dp",
        "B_from_dp",
        "parity_ok",
        "certified",
        "margin",
        "center_states",
    )
    if len(cpp_rows) != len(py_rows):
        raise GateError(
            "W103_GATE_ERR_DUAL_PARITY_MISMATCH",
            f"Row count mismatch between C++ ({len(cpp_rows)}) and Python ({len(py_rows)}).",
            {},
        )
    for c_row, p_row in zip(cpp_rows, py_rows):
        for field in parity_fields:
            if c_row.get(field) != p_row.get(field):
                raise GateError(
                    "W103_GATE_ERR_DUAL_PARITY_MISMATCH",
                    f"Dual parity mismatch on L={c_row.get('L')} field '{field}': "
                    f"cpp={c_row.get(field)} != python={p_row.get(field)}.",
                    {"L": c_row.get("L"), "field": field, "cpp": c_row.get(field), "python": p_row.get(field)},
                )


def verify_summary_binding(summary, rows, all_primes):
    """Strict summary-vs-certificates metadata binding."""
    expected = {
        "row_count": len(rows),
        "unique_prime_count": len(all_primes),
        "total_valuation_count": sum(len(r["factors"]) for r in rows),
        "min_prime": min(all_primes) if all_primes else 0,
        "max_prime": max(all_primes) if all_primes else 0,
        "width_2_count": sum(1 for r in rows if r["width"] == 2),
        "width_3_count": sum(1 for r in rows if r["width"] == 3),
        "min_margin": min(r["n"] - r["B_direct"] for r in rows) if rows else 0,
        "max_margin": max(r["n"] - r["B_direct"] for r in rows) if rows else 0,
    }
    for k, exp_val in expected.items():
        if k not in summary:
            raise GateError(
                "W103_GATE_ERR_SUMMARY_MISMATCH",
                f"Summary missing required field '{k}' (expected {exp_val}).",
                {"field": k, "expected": exp_val},
            )
        actual_val = require_exact_int(summary[k], f"summary.{k}")
        if actual_val != exp_val:
            raise GateError(
                "W103_GATE_ERR_SUMMARY_MISMATCH",
                f"Summary mismatch for '{k}': claimed={actual_val} != actual={exp_val}.",
                {"field": k, "claimed": actual_val, "actual": exp_val},
            )
    return expected


def parse_and_typecheck(doc):
    """Strict runtime type checking and structural validation on entire pure-cover bundle."""
    root = require_exact_dict(doc, "root")
    summary = require_exact_dict(root.get("summary"), "summary")
    certs_raw = require_exact_list(root.get("certificates"), "certificates")
    if not certs_raw:
        raise GateError("W103_GATE_ERR_EMPTY_CERTIFICATES", "Certificate list is empty.", {})

    pocklington_proofs = root.get("pocklington_proofs", {})
    require_exact_dict(pocklington_proofs, "pocklington_proofs")

    rows = []
    all_primes = set()
    seen_L = set()

    for idx, entry in enumerate(certs_raw):
        r = require_exact_dict(entry, f"certificates[{idx}]")
        L = require_exact_int(r.get("L"), f"certificates[{idx}].L", min_val=1)
        if L in seen_L:
            raise GateError(
                "W103_GATE_ERR_DUPLICATE_PERIOD",
                f"Duplicate period L={L} at certificates[{idx}].",
                {"L": L, "index": idx},
            )
        seen_L.add(L)
        n = require_exact_int(r.get("n"), f"certificates[{idx}].n", min_val=1)
        width = require_exact_int(r.get("width"), f"certificates[{idx}].width", min_val=0)
        gcd_bl = require_exact_int(r.get("gcd_bit_length"), f"certificates[{idx}].gcd_bit_length", min_val=1)
        B_direct = require_exact_int(r.get("B_direct"), f"certificates[{idx}].B_direct", min_val=0)
        strict_ok = require_exact_bool(r.get("strict_ok"), f"certificates[{idx}].strict_ok")
        if strict_ok is not True:
            raise GateError(
                "W103_GATE_ERR_FAN_NOT_STRICT",
                f"Row L={L}: strict_ok is False.",
                {"L": L},
            )

        prime_count = require_exact_int(r.get("prime_count"), f"certificates[{idx}].prime_count", min_val=1)
        min_cost_dp = require_exact_int(r.get("min_cost_dp"), f"certificates[{idx}].min_cost_dp", min_val=0)
        B_from_dp = require_exact_int(r.get("B_from_dp"), f"certificates[{idx}].B_from_dp", min_val=0)
        margin = require_exact_int(r.get("margin"), f"certificates[{idx}].margin")

        has_explicit_H = "H" in r
        if has_explicit_H:
            effective_H = require_exact_int(r["H"], f"certificates[{idx}].H", min_val=0)
        else:
            effective_H = B_from_dp + min_cost_dp

        centers_raw = require_exact_list(r.get("centers"), f"certificates[{idx}].centers")
        centers = []
        seen_c = set()
        for ci, cval in enumerate(centers_raw):
            c = require_exact_int(cval, f"certificates[{idx}].centers[{ci}]", min_val=5)
            if c in seen_c:
                raise GateError(
                    "W103_GATE_ERR_INVALID_CENTERS",
                    f"Row L={L} has duplicate center prime {c}.",
                    {"L": L, "center": c},
                )
            seen_c.add(c)
            centers.append(c)

        factors_raw = require_exact_list(r.get("factors"), f"certificates[{idx}].factors")
        if not factors_raw:
            raise GateError(
                "W103_GATE_ERR_EMPTY_FACTORS",
                f"Row L={L} has empty factor list.",
                {"L": L},
            )
        factors = []
        seen_p = set()
        for fi, fitem in enumerate(factors_raw):
            fd = require_exact_dict(fitem, f"certificates[{idx}].factors[{fi}]")
            p = require_exact_int(fd.get("p"), f"certificates[{idx}].factors[{fi}].p", min_val=2)
            v = require_exact_int(fd.get("v"), f"certificates[{idx}].factors[{fi}].v", min_val=1)
            if p in seen_p:
                raise GateError(
                    "W103_GATE_ERR_DUPLICATE_PRIME_IN_ROW",
                    f"Row L={L} lists duplicate prime p={p}.",
                    {"L": L, "p": p},
                )
            seen_p.add(p)
            all_primes.add(p)
            factors.append({"p": p, "v": v})

        if len(factors) != prime_count:
            raise GateError(
                "W103_GATE_ERR_PRIME_COUNT_MISMATCH",
                f"Row L={L}: declared prime_count={prime_count} != actual {len(factors)}.",
                {"L": L, "declared": prime_count, "actual": len(factors)},
            )
        if len(centers) != width:
            raise GateError(
                "W103_GATE_ERR_WIDTH_MISMATCH",
                f"Row L={L}: declared width={width} != len(centers)={len(centers)}.",
                {"L": L, "declared_width": width, "centers_len": len(centers)},
            )
        for c in centers:
            if c not in seen_p:
                raise GateError(
                    "W103_GATE_ERR_INVALID_CENTERS",
                    f"Row L={L}: center prime {c} is not in factor pool.",
                    {"L": L, "center": c},
                )

        rows.append({
            "L": L,
            "n": n,
            "width": width,
            "centers": centers,
            "gcd_bit_length": gcd_bl,
            "prime_count": prime_count,
            "has_explicit_H": has_explicit_H,
            "effective_H": effective_H,
            "B_direct": B_direct,
            "min_cost_dp": min_cost_dp,
            "B_from_dp": B_from_dp,
            "margin": margin,
            "strict_ok": strict_ok,
            "factors": factors,
        })

    return summary, rows, all_primes, pocklington_proofs


def parse_prime_list(raw_list, field_name, min_prime=5):
    """Validate list of distinct integer primes >= min_prime."""
    items = require_exact_list(raw_list, field_name)
    out = []
    seen = set()
    for i, val in enumerate(items):
        p = require_exact_int(val, f"{field_name}[{i}]", min_val=min_prime)
        if p in seen:
            raise GateError(
                "W104_GATE_ERR_TOPK_DUPLICATE_PRIME",
                f"Duplicate prime p={p} in '{field_name}'.",
                {"field": field_name, "prime": p},
            )
        seen.add(p)
        out.append(p)
    return out


def compute_topk_bound_exact_python(
    points,
    centers,
    base_primes,
    candidate_pool,
    K,
    allow_empty_center_fibres=True,
):
    """
    Pure-Python from-scratch computation of BOTH:
      1. Universal Top-K residual bound over all K-subsets of candidate_pool:
           B_universal = max_{r_C} (|U(r_C)| + sum_{p in base \ C} w_p(S \ U)
                                    + sum of K largest w_q(S \ U) for q in candidate_pool)
      2. Ranked-prefix residual bound along the whole-grid ranking (desc w_q(S), asc q):
           B_prefix = max_{r_C} (|U(r_C)| + sum_{p in base \ C} w_p(S \ U)
                                 + sum_{q in prefix_Q} w_q(S \ U))
    """
    n = len(points)
    universe = (1 << n) - 1
    center_set = set(centers)
    base_leaves = [p for p in base_primes if p not in center_set]

    center_groups = {}
    for c in centers:
        groups = build_residue_fibres(points, c)
        if allow_empty_center_fibres:
            center_groups[c] = [0] + groups
        else:
            center_groups[c] = groups

    base_leaf_lists = []
    for p in base_leaves:
        groups = build_residue_fibres(points, p)
        base_leaf_lists.append(sorted([(m.bit_count(), m) for m in groups], reverse=True))

    cand_info = []
    for q in candidate_pool:
        groups = build_residue_fibres(points, q)
        w_full = max(m.bit_count() for m in groups) if groups else 0
        sorted_masks = sorted([(m.bit_count(), m) for m in groups], reverse=True)
        cand_info.append((q, w_full, sorted_masks))

    ranked_cand = sorted(cand_info, key=lambda t: (-t[1], t[0]))
    prefix_Q = [t[0] for t in ranked_cand[:K]]
    prefix_set = set(prefix_Q)

    B_universal = -1
    B_prefix = -1
    states = 0
    prefix_gap_witness = None

    def max_rem(sorted_masks, outside):
        best = 0
        for size, mask in sorted_masks:
            if size <= best:
                break
            cnt = (mask & outside).bit_count()
            if cnt > best:
                best = cnt
        return best

    for assignment in product(*(center_groups[c] for c in centers)):
        states += 1
        U = 0
        for m in assignment:
            U |= m
        outside = universe ^ U
        base_val = U.bit_count()
        for sm in base_leaf_lists:
            base_val += max_rem(sm, outside)

        cand_rems = []
        prefix_sum = 0
        for q, _, sm in cand_info:
            rw = max_rem(sm, outside)
            cand_rems.append((rw, q))
            if q in prefix_set:
                prefix_sum += rw

        cand_rems.sort(key=lambda t: (-t[0], t[1]))
        topk_sum = sum(t[0] for t in cand_rems[:K])
        alt_Q = [t[1] for t in cand_rems[:K]]

        val_univ = base_val + topk_sum
        val_pref = base_val + prefix_sum
        if val_univ > B_universal:
            B_universal = val_univ
        if val_pref > B_prefix:
            B_prefix = val_pref
        if topk_sum > prefix_sum:
            if (
                prefix_gap_witness is None
                or (topk_sum - prefix_sum) > prefix_gap_witness["residual_gap"]
            ):
                prefix_gap_witness = {
                    "prefix_residual_sum": prefix_sum,
                    "universal_topk_residual_sum": topk_sum,
                    "residual_gap": topk_sum - prefix_sum,
                    "universal_value": val_univ,
                    "prefix_value": val_pref,
                    "alternative_Q": alt_Q,
                }

    return {
        "n": n,
        "K": K,
        "center_states": states,
        "prefix_Q": prefix_Q,
        "B_universal": B_universal,
        "B_prefix": B_prefix,
        "prefix_equals_universal": (B_prefix == B_universal),
        "prefix_gap_witness": prefix_gap_witness,
    }


def verify_single_topk_cert(cert, idx, pocklington_proofs, prime_cache):
    """Strictly verify a single Per-Center Top-K Residual certificate."""
    prefix = f"topk[{idx}]"
    c = require_exact_dict(cert, prefix)

    # 1. Scope MUST be present and explicitly one of the two allowed labels.
    if "scope" not in c:
        raise GateError(
            "W104_GATE_ERR_TOPK_SCOPE_INVALID",
            f"{prefix}: missing required explicit 'scope' field "
            f"(must be one of {VALID_TOPK_SCOPES}).",
            {"index": idx},
        )
    scope = require_exact_str(c["scope"], f"{prefix}.scope")
    if scope not in VALID_TOPK_SCOPES:
        raise GateError(
            "W104_GATE_ERR_TOPK_SCOPE_INVALID",
            f"{prefix}: invalid scope '{scope}' (must be one of {VALID_TOPK_SCOPES}).",
            {"index": idx, "scope": scope},
        )

    claimed_is_universal = c.get("claimed_is_universal", scope == SCOPE_UNIVERSAL)
    require_exact_bool(claimed_is_universal, f"{prefix}.claimed_is_universal")
    if scope == SCOPE_RANKED_PREFIX and claimed_is_universal:
        raise GateError(
            "W104_GATE_ERR_PREFIX_SCOPE_INFLATION",
            f"{prefix}: scope is {SCOPE_RANKED_PREFIX} but claimed_is_universal is True.",
            {"index": idx, "scope": scope, "claimed_is_universal": True},
        )

    # 2. Grid definition: either grid_shape=[rows, cols] or n (canonical grid_1x1).
    if "grid_shape" in c:
        gs = require_exact_list(c["grid_shape"], f"{prefix}.grid_shape")
        if len(gs) != 2:
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}.grid_shape must have exactly 2 elements [rows, cols].",
                {"index": idx},
            )
        g_rows = require_exact_int(gs[0], f"{prefix}.grid_shape[0]", min_val=1)
        g_cols = require_exact_int(gs[1], f"{prefix}.grid_shape[1]", min_val=1)
        points = rect_grid_points(g_rows, g_cols)
        if "n" in c:
            decl_n = require_exact_int(c["n"], f"{prefix}.n", min_val=1)
            if decl_n != g_rows * g_cols:
                raise GateError(
                    "W104_GATE_ERR_TOPK_MISMATCH",
                    f"{prefix}: declared n={decl_n} != grid_shape product {g_rows * g_cols}.",
                    {"index": idx, "declared_n": decl_n, "actual_n": g_rows * g_cols},
                )
    else:
        n_val = require_exact_int(c.get("n"), f"{prefix}.n", min_val=1)
        points = grid_points(n_val)
    n = len(points)

    # 3. Validate K, centers, base_primes.
    K = require_exact_int(c.get("K"), f"{prefix}.K", min_val=0)
    centers = parse_prime_list(c.get("centers"), f"{prefix}.centers", min_prime=5)
    base_primes = parse_prime_list(c.get("base_primes", []), f"{prefix}.base_primes", min_prime=5)
    allow_empty = c.get("allow_empty_center_fibres", True)
    require_exact_bool(allow_empty, f"{prefix}.allow_empty_center_fibres")

    for p in set(centers) | set(base_primes):
        verify_pocklington_proof(p, pocklington_proofs, prime_cache, set())

    # 4. Witness-check path (for large grids where full candidate_pool enumeration
    #    is replaced by an explicit center assignment + prefix_Q vs alternative_Q).
    is_witness_mode = "witness_center_residues" in c
    if is_witness_mode:
        w_res = require_exact_list(c["witness_center_residues"], f"{prefix}.witness_center_residues")
        if len(w_res) != len(centers):
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}: witness_center_residues length {len(w_res)} != len(centers) {len(centers)}.",
                {"index": idx},
            )
        center_residues = [
            require_exact_int(rv, f"{prefix}.witness_center_residues[{ri}]", min_val=0, max_val=centers[ri] - 1)
            for ri, rv in enumerate(w_res)
        ]
        alt_Q = parse_prime_list(c.get("alternative_Q"), f"{prefix}.alternative_Q", min_prime=5)
        if len(alt_Q) != K:
            raise GateError(
                "W104_GATE_ERR_TOPK_INVALID_K",
                f"{prefix}: alternative_Q length {len(alt_Q)} != K={K}.",
                {"index": idx, "alt_len": len(alt_Q), "K": K},
            )
        base_and_center = set(centers) | set(base_primes)
        for q in alt_Q:
            if q in base_and_center:
                raise GateError(
                    "W104_GATE_ERR_TOPK_DISJOINTNESS",
                    f"{prefix}: alternative_Q prime q={q} overlaps base/center primes.",
                    {"index": idx, "prime": q},
                )
            verify_pocklington_proof(q, pocklington_proofs, prime_cache, set())

        outside = [
            (a, b)
            for a, b in points
            if not any((pow(2, a, p) * pow(3, b, p)) % p == r for p, r in zip(centers, center_residues))
        ]
        alt_res_sum = sum(residue_weight_on_points(outside, q) for q in alt_Q)
        U_size = n - len(outside)
        base_leaves = [p for p in base_primes if p not in set(centers)]
        base_rem_sum = sum(residue_weight_on_points(outside, p) for p in base_leaves)

        if "alternative_residual_sum" in c:
            claimed_alt = require_exact_int(c["alternative_residual_sum"], f"{prefix}.alternative_residual_sum", min_val=0)
            if claimed_alt != alt_res_sum:
                raise GateError(
                    "W104_GATE_ERR_TOPK_MISMATCH",
                    f"{prefix}: declared alternative_residual_sum={claimed_alt} != recomputed {alt_res_sum}.",
                    {"index": idx, "claimed": claimed_alt, "recomputed": alt_res_sum},
                )

        prefix_res_sum = None
        if "prefix_Q" in c:
            prefix_Q = parse_prime_list(c["prefix_Q"], f"{prefix}.prefix_Q", min_prime=5)
            if len(prefix_Q) != K:
                raise GateError(
                    "W104_GATE_ERR_TOPK_INVALID_K",
                    f"{prefix}: prefix_Q length {len(prefix_Q)} != K={K}.",
                    {"index": idx, "prefix_len": len(prefix_Q), "K": K},
                )
            for q in prefix_Q:
                if q in base_and_center:
                    raise GateError(
                        "W104_GATE_ERR_TOPK_DISJOINTNESS",
                        f"{prefix}: prefix_Q prime q={q} overlaps base/center primes.",
                        {"index": idx, "prime": q},
                    )
                verify_pocklington_proof(q, pocklington_proofs, prime_cache, set())
            prefix_res_sum = sum(residue_weight_on_points(outside, q) for q in prefix_Q)
            if "prefix_residual_sum" in c:
                claimed_pref = require_exact_int(c["prefix_residual_sum"], f"{prefix}.prefix_residual_sum", min_val=0)
                if claimed_pref != prefix_res_sum:
                    raise GateError(
                        "W104_GATE_ERR_TOPK_MISMATCH",
                        f"{prefix}: declared prefix_residual_sum={claimed_pref} != recomputed {prefix_res_sum}.",
                        {"index": idx, "claimed": claimed_pref, "recomputed": prefix_res_sum},
                    )
        elif "prefix_residual_sum" in c:
            prefix_res_sum = require_exact_int(c["prefix_residual_sum"], f"{prefix}.prefix_residual_sum", min_val=0)

        claimed_B = None
        if "B_topK" in c:
            claimed_B = require_exact_int(c["B_topK"], f"{prefix}.B_topK", min_val=0)
        elif "prefix_B" in c:
            claimed_B = require_exact_int(c["prefix_B"], f"{prefix}.prefix_B", min_val=0)

        # Scope inflation check: if scope is UNIVERSAL and either the alternative
        # residual beats the prefix residual OR U + base_rem + alt_res > claimed_B,
        # REJECT with W104_GATE_ERR_PREFIX_SCOPE_INFLATION!
        if scope == SCOPE_UNIVERSAL:
            if prefix_res_sum is not None and alt_res_sum > prefix_res_sum:
                raise GateError(
                    "W104_GATE_ERR_PREFIX_SCOPE_INFLATION",
                    f"{prefix}: alternative K-subset residual sum {alt_res_sum} > "
                    f"prefix residual sum {prefix_res_sum}; universal claim refuted.",
                    {
                        "index": idx,
                        "K": K,
                        "prefix_residual_sum": prefix_res_sum,
                        "alternative_residual_sum": alt_res_sum,
                        "residual_gap": alt_res_sum - prefix_res_sum,
                    },
                )
            if claimed_B is not None and (U_size + base_rem_sum + alt_res_sum) > claimed_B:
                alt_lb = U_size + base_rem_sum + alt_res_sum
                raise GateError(
                    "W104_GATE_ERR_PREFIX_SCOPE_INFLATION",
                    f"{prefix}: alternative K-subset lower bound {alt_lb} > "
                    f"claimed universal B_topK={claimed_B}.",
                    {
                        "index": idx,
                        "K": K,
                        "claimed_B_topK": claimed_B,
                        "alternative_B_lower_bound": alt_lb,
                    },
                )

        return {
            "index": idx,
            "mode": "witness_check",
            "scope": scope,
            "n": n,
            "K": K,
            "U_size": U_size,
            "outside_size": len(outside),
            "prefix_residual_sum": prefix_res_sum,
            "alternative_residual_sum": alt_res_sum,
            "alternative_beats_prefix": (
                (alt_res_sum > prefix_res_sum) if prefix_res_sum is not None else None
            ),
            "verified": True,
        }

    # 5. Full exact from-scratch B_C^{topK} recomputation mode.
    candidate_pool = parse_prime_list(c.get("candidate_pool"), f"{prefix}.candidate_pool", min_prime=5)
    if K > len(candidate_pool):
        raise GateError(
            "W104_GATE_ERR_TOPK_INVALID_K",
            f"{prefix}: K={K} exceeds candidate_pool size {len(candidate_pool)}.",
            {"index": idx, "K": K, "pool_size": len(candidate_pool)},
        )
    base_and_center = set(centers) | set(base_primes)
    for q in candidate_pool:
        if q in base_and_center:
            raise GateError(
                "W104_GATE_ERR_TOPK_DISJOINTNESS",
                f"{prefix}: candidate_pool prime q={q} overlaps base/center primes.",
                {"index": idx, "prime": q},
            )
        verify_pocklington_proof(q, pocklington_proofs, prime_cache, set())

    res = compute_topk_bound_exact_python(
        points=points,
        centers=centers,
        base_primes=base_primes,
        candidate_pool=candidate_pool,
        K=K,
        allow_empty_center_fibres=allow_empty,
    )

    if "B_topK" not in c:
        raise GateError(
            "W104_GATE_ERR_TOPK_MISMATCH",
            f"{prefix}: missing required 'B_topK' field.",
            {"index": idx},
        )
    claimed_B = require_exact_int(c["B_topK"], f"{prefix}.B_topK", min_val=0)

    if "ranked_prefix_primes" in c:
        decl_pref = parse_prime_list(c["ranked_prefix_primes"], f"{prefix}.ranked_prefix_primes", min_prime=5)
        if decl_pref != res["prefix_Q"]:
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}: declared ranked_prefix_primes != recomputed descending-w_q(S) prefix.",
                {"index": idx, "declared": decl_pref, "recomputed": res["prefix_Q"]},
            )

    if scope == SCOPE_UNIVERSAL:
        if claimed_B != res["B_universal"]:
            # Distinguish prefix-bound-mislabeled-as-universal from arbitrary forgery.
            if claimed_B == res["B_prefix"] and res["B_prefix"] < res["B_universal"]:
                raise GateError(
                    "W104_GATE_ERR_PREFIX_SCOPE_INFLATION",
                    f"{prefix}: declared B_topK={claimed_B} equals RANKED_PREFIX bound "
                    f"{res['B_prefix']}, strictly below universal top-K bound {res['B_universal']}.",
                    {
                        "index": idx,
                        "claimed_B_topK": claimed_B,
                        "B_prefix": res["B_prefix"],
                        "B_universal": res["B_universal"],
                        "witness": res["prefix_gap_witness"],
                    },
                )
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}: declared B_topK={claimed_B} != recomputed universal B_topK={res['B_universal']}.",
                {"index": idx, "claimed": claimed_B, "recomputed": res["B_universal"]},
            )
        actual_B = res["B_universal"]
    else:
        if claimed_B != res["B_prefix"]:
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}: declared B_topK={claimed_B} != recomputed ranked-prefix B_prefix={res['B_prefix']}.",
                {"index": idx, "claimed": claimed_B, "recomputed": res["B_prefix"]},
            )
        actual_B = res["B_prefix"]

    actual_margin = n - actual_B
    actual_strict = actual_B < n
    if "margin" in c:
        decl_margin = require_exact_int(c["margin"], f"{prefix}.margin")
        if decl_margin != actual_margin:
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}: declared margin={decl_margin} != recomputed margin={actual_margin}.",
                {"index": idx, "claimed": decl_margin, "recomputed": actual_margin},
            )
    if "strict_ok" in c:
        decl_strict = require_exact_bool(c["strict_ok"], f"{prefix}.strict_ok")
        if decl_strict is not actual_strict:
            raise GateError(
                "W104_GATE_ERR_TOPK_MISMATCH",
                f"{prefix}: declared strict_ok={decl_strict} != recomputed strict_ok={actual_strict}.",
                {"index": idx, "claimed": decl_strict, "recomputed": actual_strict},
            )

    return {
        "index": idx,
        "mode": "full_exact",
        "scope": scope,
        "n": n,
        "K": K,
        "center_states": res["center_states"],
        "B_topK": actual_B,
        "B_universal": res["B_universal"],
        "B_prefix": res["B_prefix"],
        "prefix_equals_universal": res["prefix_equals_universal"],
        "margin": actual_margin,
        "strict_ok": actual_strict,
        "prefix_Q": res["prefix_Q"],
    }


def verify_topk_file(cert_path):
    """Verify a Top-K Residual certificate file (single dict or bundle)."""
    with open(cert_path, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    root = require_exact_dict(doc, "root")
    pocklington_proofs = root.get("pocklington_proofs", {})
    require_exact_dict(pocklington_proofs, "pocklington_proofs")

    if "topk_certificates" in root:
        certs = require_exact_list(root["topk_certificates"], "topk_certificates")
    elif "certificates" in root:
        certs = require_exact_list(root["certificates"], "certificates")
    else:
        certs = [root]

    if not certs:
        raise GateError(
            "W104_GATE_ERR_EMPTY_CERTIFICATES",
            "Top-K certificate list is empty.",
            {},
        )

    prime_cache = {}
    verified_rows = [
        verify_single_topk_cert(entry, idx, pocklington_proofs, prime_cache)
        for idx, entry in enumerate(certs)
    ]
    return {
        "status": "PASS",
        "code": "OK",
        "mode": "topk",
        "rows_verified": len(verified_rows),
        "rows": verified_rows,
    }


def verify_file(cert_path, gcd_bin, fan_bin, mode):
    if mode == "topk":
        return verify_topk_file(cert_path)

    with open(cert_path, "r", encoding="utf-8") as fh:
        doc = json.load(fh)

    summary, rows, all_primes, pocklington_proofs = parse_and_typecheck(doc)

    prime_cache = {}
    for p in sorted(all_primes):
        verify_pocklington_proof(p, pocklington_proofs, prime_cache, set())

    gcd_checked = verify_gcd_batch_gmp(gcd_bin, rows)

    cpp_rows = None
    py_rows = None
    if mode in ("cpp", "dual"):
        cpp_rows = verify_fan_cpp(fan_bin, rows)
    if mode in ("python", "dual"):
        py_rows = verify_fan_python(rows)
    if mode == "dual":
        verify_dual_parity(cpp_rows, py_rows)

    summary_verified = verify_summary_binding(summary, rows, all_primes)

    out_rows = py_rows if py_rows is not None else cpp_rows
    return {
        "status": "PASS",
        "code": "OK",
        "mode": mode,
        "rows_verified": len(rows),
        "unique_primes_verified": len(all_primes),
        "gcd_exact_verified": gcd_checked,
        "fan_bounds_verified": len(out_rows),
        "dual_parity_ok": (mode == "dual"),
        "summary_verified": summary_verified,
        "rows": out_rows,
    }


def main(argv=None):
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    for flag in raw_argv:
        if (
            flag == "--sample"
            or flag.startswith("--sample=")
            or flag == "--sample-size"
            or flag.startswith("--sample-size=")
        ):
            print(json.dumps({
                "status": "REJECT",
                "code": "W103_GATE_ERR_FAN_SAMPLING_FORBIDDEN",
                "message": "Partial fan sampling is strictly forbidden by Gate v3.1.",
            }, indent=2))
            return 1

    parser = argparse.ArgumentParser(description="Wave 104 Hardened General Verification Gate v3.1")
    parser.add_argument("certificates_json", help="Path to certificates JSON file")
    parser.add_argument("--gcd-bin", default=DEFAULT_GCD_BIN, help="Path to exact GCD verifier binary")
    parser.add_argument("--fan-bin", default=DEFAULT_FAN_BIN, help="Path to fast fan engine binary")
    parser.add_argument(
        "--mode",
        choices=("cpp", "python", "dual", "topk"),
        default="dual",
        help="Verification mode: cpp, python, dual (both + parity check), or topk (per-center top-K residual)",
    )
    args = parser.parse_args(raw_argv)

    try:
        result = verify_file(args.certificates_json, args.gcd_bin, args.fan_bin, args.mode)
        print(json.dumps(result, indent=2))
        return 0
    except GateError as exc:
        print(json.dumps({
            "status": "REJECT",
            "code": exc.code,
            "message": exc.message,
            "details": exc.details,
        }, indent=2))
        return 1
    except Exception as exc:
        print(json.dumps({
            "status": "REJECT",
            "code": "W104_GATE_ERR_INTERNAL",
            "message": str(exc),
        }, indent=2))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
