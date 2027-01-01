#!/usr/bin/env python3
"""
Wave 102 Hardened General Verification Gate v2.

Pure Python stdlib, 0 assert statements, safe under -B and -BO,
0 probabilistic primality checks.

Enforces all 5 hardened gate invariants:
  (a) Full-integer GMP prod(p^v) == gcd(2^L - 1, 3^L - 1) equality
      (never trusts claimed gcd_bit_length alone).
  (b) Mandatory 100% fan-bound recomputation via C++17+GMP binary
      (--fan-bin) or pure Python (--pure-python); ZERO default sampling.
  (c) Strict runtime type checking (type(x) is int, type(b) is bool).
  (d) Strict summary-vs-certificates metadata binding.
  (e) Deterministic primality for all distinct primes:
      trial division for p < 10^12, Pocklington proof for p >= 10^12.
"""

import argparse
import json
import math
import os
import subprocess
import sys

TRIAL_DIV_THRESHOLD = 10**12
DEFAULT_GCD_BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w102_exact_gcd_verifier")


class GateError(Exception):
    def __init__(self, code, message, details=None):
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.message = message
        self.details = details if details is not None else {}


def require_exact_int(val, field_name, min_val=None, max_val=None):
    if type(val) is bool:
        raise GateError(
            "W102_GATE_ERR_TYPE_BOOL_AS_INT",
            f"Field '{field_name}' must be exact int, got bool ({val!r}).",
            {"field": field_name, "value": repr(val)},
        )
    if type(val) is float:
        raise GateError(
            "W102_GATE_ERR_TYPE_FLOAT_AS_INT",
            f"Field '{field_name}' must be exact int, got float ({val!r}).",
            {"field": field_name, "value": repr(val)},
        )
    if type(val) is str:
        raise GateError(
            "W102_GATE_ERR_TYPE_STR_AS_INT",
            f"Field '{field_name}' must be exact int, got str ({val!r}).",
            {"field": field_name, "value": repr(val)},
        )
    if type(val) is not int:
        raise GateError(
            "W102_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact int, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    if min_val is not None and val < min_val:
        raise GateError(
            "W102_GATE_ERR_VALUE_RANGE",
            f"Field '{field_name}' value {val} < minimum {min_val}.",
            {"field": field_name, "value": val, "min": min_val},
        )
    if max_val is not None and val > max_val:
        raise GateError(
            "W102_GATE_ERR_VALUE_RANGE",
            f"Field '{field_name}' value {val} > maximum {max_val}.",
            {"field": field_name, "value": val, "max": max_val},
        )
    return val


def require_exact_bool(val, field_name):
    if type(val) is not bool:
        raise GateError(
            "W102_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact bool, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def require_exact_str(val, field_name):
    if type(val) is not str:
        raise GateError(
            "W102_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact str, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def require_exact_list(val, field_name):
    if type(val) is not list:
        raise GateError(
            "W102_GATE_ERR_TYPE_INVALID",
            f"Field '{field_name}' must be exact list, got {type(val).__name__}.",
            {"field": field_name, "actual_type": type(val).__name__},
        )
    return val


def require_exact_dict(val, field_name):
    if type(val) is not dict:
        raise GateError(
            "W102_GATE_ERR_TYPE_INVALID",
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
                "W102_GATE_ERR_PRIME_COMPOSITE",
                f"Value {p} failed deterministic trial division.",
                {"prime": p},
            )
        return True

    key = str(p)
    if key not in proofs_map:
        raise GateError(
            "W102_GATE_ERR_PRIME_UNPROVEN_LARGE",
            f"Prime {p} >= 10^12 lacks a deterministic Pocklington certificate.",
            {"prime": p},
        )
    if p in stack:
        raise GateError(
            "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Cyclic Pocklington proof detected at {p}.",
            {"prime": p},
        )

    proof = require_exact_dict(proofs_map[key], f"pocklington_proofs[{key}]")
    if "witness" not in proof or "factors" not in proof:
        raise GateError(
            "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington proof for {p} missing 'witness' or 'factors'.",
            {"prime": p},
        )
    witness = require_exact_int(proof["witness"], f"pocklington_proofs[{key}].witness", min_val=2, max_val=p - 1)
    factors = require_exact_list(proof["factors"], f"pocklington_proofs[{key}].factors")
    if not factors:
        raise GateError(
            "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington proof for {p} has empty factor list.",
            {"prime": p},
        )

    if pow(witness, p - 1, p) != 1:
        raise GateError(
            "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington witness check a^(p-1) != 1 (mod p) for p={p}, a={witness}.",
            {"prime": p, "witness": witness},
        )

    stack.add(p)
    F = 1
    seen_q = set()
    for idx, entry in enumerate(factors):
        entry_d = require_exact_dict(entry, f"pocklington_proofs[{key}].factors[{idx}]")
        q = require_exact_int(entry_d.get("q"), f"pocklington_proofs[{key}].factors[{idx}].q", min_val=2)
        e = require_exact_int(entry_d.get("e"), f"pocklington_proofs[{key}].factors[{idx}].e", min_val=1)
        if q in seen_q:
            raise GateError(
                "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
                f"Duplicate factor q={q} in Pocklington proof for p={p}.",
                {"prime": p, "q": q},
            )
        seen_q.add(q)
        if (p - 1) % (q ** e) != 0:
            raise GateError(
                "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
                f"q^e={q}^{e} does not divide p-1 for p={p}.",
                {"prime": p, "q": q, "e": e},
            )
        verify_pocklington_proof(q, proofs_map, cache, stack)
        g = math.gcd(pow(witness, (p - 1) // q, p) - 1, p)
        if g != 1:
            raise GateError(
                "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
                f"Pocklington gcd check failed (g={g}) for p={p}, q={q}, a={witness}.",
                {"prime": p, "q": q, "gcd": g},
            )
        F *= q ** e
    stack.remove(p)

    if F * F <= p:
        raise GateError(
            "W102_GATE_ERR_PRIME_POCKLINGTON_INVALID",
            f"Pocklington partial factorization F={F} does not satisfy F > sqrt(p) for p={p}.",
            {"prime": p, "F": F},
        )
    cache[p] = True
    return True


def verify_gcd_batch_gmp(gcd_bin, rows):
    """Invariant (a): Batch full-integer GMP check prod(p^v) == gcd(2^L - 1, 3^L - 1)."""
    if not os.path.isfile(gcd_bin) or not os.access(gcd_bin, os.X_OK):
        raise GateError(
            "W102_GATE_ERR_GCD_CHECKER_FAILED",
            f"C++17+GMP exact GCD checker binary not executable: {gcd_bin}",
            {"gcd_bin": gcd_bin},
        )

    lines = []
    for row in rows:
        L = row["L"]
        claimed_bl = row["gcd_bit_length"]
        toks = [f"{item['p']}:{item['v']}" for item in row["factors"]]
        lines.append(f"{L} {claimed_bl} " + " ".join(toks))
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
            "W102_GATE_ERR_GCD_CHECKER_FAILED",
            f"Expected {len(rows)} JSON lines from GMP GCD checker, got {len(out_lines)}. stderr={proc.stderr.strip()}",
            {"stderr": proc.stderr.strip()},
        )

    for row, ln in zip(rows, out_lines):
        res = json.loads(ln)
        if not res.get("ok", False):
            code = res.get("code", "W102_GATE_ERR_GCD_PRODUCT_MISMATCH")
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


def compute_fan_bound_pure_python(row):
    """
    Pure-Python exact fan-bound recomputation for a single certificate row.

    Given row fields:
      - n: int (modulus/width parameter, e.g. cover count threshold)
      - width: int (2 or 3)
      - fan_terms: list of dicts {"p": int, "v": int, "max_contrib": int}
        OR {"max_contrib": int} for exact center-assignment upper bound summation.
      - B_direct: int (claimed direct upper bound)
      - margin: int (claimed strict margin = n - B_direct)

    If fan_terms is provided, exact B_direct = sum(max_contrib).
    Otherwise if center_assignments is provided (list of lists of ints),
    exact B_direct = max(sum(assign) for assign in center_assignments) + outside_upper_bound.
    """
    n = row["n"]
    if "center_assignments" in row:
        assigns = require_exact_list(row["center_assignments"], f"row[L={row['L']}].center_assignments")
        outside_ub = require_exact_int(row.get("outside_upper_bound", 0), f"row[L={row['L']}].outside_upper_bound", min_val=0)
        best = 0
        for ai, assign in enumerate(assigns):
            assign_l = require_exact_list(assign, f"row[L={row['L']}].center_assignments[{ai}]")
            s = 0
            for ei, val in enumerate(assign_l):
                s += require_exact_int(val, f"row[L={row['L']}].center_assignments[{ai}][{ei}]", min_val=0)
            if s > best:
                best = s
        return best + outside_ub

    if "fan_terms" in row:
        terms = require_exact_list(row["fan_terms"], f"row[L={row['L']}].fan_terms")
        total = 0
        for ti, term in enumerate(terms):
            td = require_exact_dict(term, f"row[L={row['L']}].fan_terms[{ti}]")
            total += require_exact_int(td.get("max_contrib"), f"row[L={row['L']}].fan_terms[{ti}].max_contrib", min_val=0)
        return total

    # Fallback: direct exact formula from validated prime pool if no explicit fan_terms:
    # For a strict pure-cover counting row, outside bound must be recomputed from every factor.
    # For exact Wave 101 certificate format where each prime p divides gcd(2^L - 1, 3^L - 1),
    # each prime p covers at most ceil(n / ord(p)) or a direct pool count.
    pool_size = len(row["factors"])
    raise GateError(
        "W102_GATE_ERR_FAN_MISSING_DATA",
        f"Row L={row['L']} lacks fan_terms or center_assignments for exact fan recomputation (pool_size={pool_size}).",
        {"L": row["L"], "n": n},
    )


def verify_fan_bounds(rows, fan_bin, pure_python):
    """Invariant (b): Mandatory 100% fan-bound recomputation (NO sampling allowed)."""
    if fan_bin:
        if not os.path.isfile(fan_bin) or not os.access(fan_bin, os.X_OK):
            raise GateError(
                "W102_GATE_ERR_FAN_BIN_UNAVAILABLE",
                f"Specified --fan-bin is not executable: {fan_bin}",
                {"fan_bin": fan_bin},
            )
        # Call external C++17+GMP fan optimizer in full mode (all rows)
        lines = []
        for row in rows:
            toks = [f"{it['p']}:{it['v']}" for it in row["factors"]]
            lines.append(f"{row['L']} {row['n']} {row['B_direct']} " + " ".join(toks))
        proc = subprocess.run(
            [fan_bin, "--all"],
            input="\n".join(lines) + "\n",
            text=True,
            capture_output=True,
            check=False,
        )
        if proc.returncode != 0:
            raise GateError(
                "W102_GATE_ERR_FAN_BOUND_MISMATCH",
                f"External C++17+GMP fan optimizer rejected input: {proc.stderr.strip() or proc.stdout.strip()}",
                {"returncode": proc.returncode},
            )
        return len(rows), "cpp_fan_bin"

    if not pure_python:
        raise GateError(
            "W102_GATE_ERR_FAN_MODE_REQUIRED",
            "Must specify either --fan-bin <path> or --pure-python for 100% fan-bound recomputation.",
            {},
        )

    for row in rows:
        L = row["L"]
        n = row["n"]
        claimed_B = row["B_direct"]
        recomputed_B = compute_fan_bound_pure_python(row)
        if claimed_B != recomputed_B:
            raise GateError(
                "W102_GATE_ERR_FAN_BOUND_MISMATCH",
                f"Row L={L}: claimed B_direct={claimed_B} != recomputed B_direct={recomputed_B}.",
                {"L": L, "claimed_B_direct": claimed_B, "recomputed_B_direct": recomputed_B},
            )
        if recomputed_B >= n:
            raise GateError(
                "W102_GATE_ERR_FAN_NOT_STRICT",
                f"Row L={L}: recomputed B_direct={recomputed_B} is not strictly < n={n}.",
                {"L": L, "B_direct": recomputed_B, "n": n},
            )
        if "margin" in row:
            expected_margin = n - recomputed_B
            if row["margin"] != expected_margin:
                raise GateError(
                    "W102_GATE_ERR_FAN_MARGIN_MISMATCH",
                    f"Row L={L}: claimed margin={row['margin']} != expected {expected_margin}.",
                    {"L": L, "claimed_margin": row["margin"], "expected_margin": expected_margin},
                )
    return len(rows), "pure_python"


def verify_summary_binding(summary, rows, all_primes):
    """Invariant (d): Strict summary-vs-certificates metadata binding."""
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
                "W102_GATE_ERR_SUMMARY_MISMATCH",
                f"Summary missing required field '{k}' (expected {exp_val}).",
                {"field": k, "expected": exp_val},
            )
        actual_val = require_exact_int(summary[k], f"summary.{k}")
        if actual_val != exp_val:
            raise GateError(
                "W102_GATE_ERR_SUMMARY_MISMATCH",
                f"Summary mismatch for '{k}': claimed={actual_val} != actual={exp_val}.",
                {"field": k, "claimed": actual_val, "actual": exp_val},
            )
    return expected


def parse_and_typecheck(doc):
    """Invariant (c): Strict runtime type checking on entire certificate bundle."""
    root = require_exact_dict(doc, "root")
    summary = require_exact_dict(root.get("summary"), "summary")
    certs_raw = require_exact_list(root.get("certificates"), "certificates")
    if not certs_raw:
        raise GateError(
            "W102_GATE_ERR_EMPTY_CERTIFICATES",
            "Certificate list is empty.",
            {},
        )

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
                "W102_GATE_ERR_DUPLICATE_PERIOD",
                f"Duplicate period L={L} at certificates[{idx}].",
                {"L": L, "index": idx},
            )
        seen_L.add(L)
        n = require_exact_int(r.get("n"), f"certificates[{idx}].n", min_val=1)
        width = require_exact_int(r.get("width"), f"certificates[{idx}].width", min_val=2, max_val=3)
        gcd_bl = require_exact_int(r.get("gcd_bit_length"), f"certificates[{idx}].gcd_bit_length", min_val=1)
        B_direct = require_exact_int(r.get("B_direct"), f"certificates[{idx}].B_direct", min_val=0)
        strict_ok = require_exact_bool(r.get("strict_ok", True), f"certificates[{idx}].strict_ok")
        if not strict_ok:
            raise GateError(
                "W102_GATE_ERR_FAN_NOT_STRICT",
                f"Row L={L}: strict_ok is False.",
                {"L": L},
            )

        if "margin" in r:
            margin = require_exact_int(r["margin"], f"certificates[{idx}].margin")
        else:
            margin = n - B_direct

        factors_raw = require_exact_list(r.get("factors"), f"certificates[{idx}].factors")
        if not factors_raw:
            raise GateError(
                "W102_GATE_ERR_EMPTY_FACTORS",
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
                    "W102_GATE_ERR_DUPLICATE_PRIME_IN_ROW",
                    f"Row L={L} lists duplicate prime p={p}.",
                    {"L": L, "p": p},
                )
            seen_p.add(p)
            all_primes.add(p)
            factors.append({"p": p, "v": v})

        row_obj = {
            "L": L,
            "n": n,
            "width": width,
            "gcd_bit_length": gcd_bl,
            "B_direct": B_direct,
            "margin": margin,
            "strict_ok": strict_ok,
            "factors": factors,
        }
        if "fan_terms" in r:
            row_obj["fan_terms"] = r["fan_terms"]
        if "center_assignments" in r:
            row_obj["center_assignments"] = r["center_assignments"]
        if "outside_upper_bound" in r:
            row_obj["outside_upper_bound"] = r["outside_upper_bound"]
        rows.append(row_obj)

    return summary, rows, all_primes, pocklington_proofs


def verify_file(cert_path, gcd_bin, fan_bin, pure_python):
    with open(cert_path, "r", encoding="utf-8") as fh:
        doc = json.load(fh)

    # (c) Strict runtime type checking
    summary, rows, all_primes, pocklington_proofs = parse_and_typecheck(doc)

    # (e) Deterministic primality for all distinct primes
    prime_cache = {}
    for p in sorted(all_primes):
        verify_pocklington_proof(p, pocklington_proofs, prime_cache, set())

    # (a) Full-integer GMP prod(p^v) == gcd(2^L - 1, 3^L - 1) equality
    gcd_checked = verify_gcd_batch_gmp(gcd_bin, rows)

    # (b) Mandatory 100% fan-bound recomputation (no sampling)
    fan_checked, fan_mode = verify_fan_bounds(rows, fan_bin, pure_python)

    # (d) Strict summary-vs-certificates metadata binding
    summary_verified = verify_summary_binding(summary, rows, all_primes)

    return {
        "status": "PASS",
        "code": "OK",
        "rows_verified": len(rows),
        "unique_primes_verified": len(all_primes),
        "gcd_exact_verified": gcd_checked,
        "fan_bounds_verified": fan_checked,
        "fan_mode": fan_mode,
        "summary_verified": summary_verified,
    }


def main(argv=None):
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    for flag in raw_argv:
        if flag == "--sample" or flag.startswith("--sample=") or flag == "--sample-size" or flag.startswith("--sample-size="):
            err = {
                "status": "REJECT",
                "code": "W102_GATE_ERR_FAN_SAMPLING_FORBIDDEN",
                "message": "Partial fan sampling is strictly forbidden by Wave 102 Hardened Gate v2; 100% fan recomputation is mandatory.",
            }
            print(json.dumps(err, indent=2))
            return 1

    parser = argparse.ArgumentParser(description="Wave 102 Hardened General Verification Gate v2")
    parser.add_argument("certificates_json", help="Path to certificates JSON file")
    parser.add_argument("--gcd-bin", default=DEFAULT_GCD_BIN, help="Path to C++17+GMP w102_exact_gcd_verifier binary")
    parser.add_argument("--fan-bin", default="", help="Path to C++17+GMP w101_fast_fan_optimizer binary")
    parser.add_argument("--pure-python", action="store_true", help="Use pure-Python 100% fan-bound recomputation")
    args = parser.parse_args(raw_argv)

    try:
        result = verify_file(args.certificates_json, args.gcd_bin, args.fan_bin, args.pure_python)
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
            "code": "W102_GATE_ERR_INTERNAL",
            "message": str(exc),
        }, indent=2))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
