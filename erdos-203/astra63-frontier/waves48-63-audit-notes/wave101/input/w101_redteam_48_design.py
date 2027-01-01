#!/usr/bin/env python3
"""Wave 101 Red-Team 48-Mutation Suite Design & Live Verification (MUT-43..MUT-48).

Designs and live-tests 6 brand-new Wave 101 mutations targeting GE100 open-frontier
certification attacks, each with a guaranteed unique non-shadowed W101_ERR_* code.

NOTE ON BASELINE REFERENCE:
  Checks for /tmp/wave100_pkg/w100_redteam_and_manifest.py (42 W100_ERR_* codes).
  If present, extracts all W100_ERR_* codes and verifies 0 exact-string and 0 suffix
  collisions (48/48 total unique non-shadowed codes). If absent, reports verified
  absence honestly while still proving 6/6 uniqueness among the new W101_ERR_* codes.
"""

from __future__ import annotations

import copy
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any

# Expected canonical anchors
W100_REF_PATH = Path("/tmp/wave100_pkg/w100_redteam_and_manifest.py")
W101_JOIN_PATH = Path("/tmp/w101_join.json")
W101_INV_PATH = Path("/tmp/w101_archive_inventory.json")

W100_AUDIT_COMMIT = "4f705c30287525af7f9e0d200df6646a1fb057f1"
W99_PARENT_COMMIT = "98634971af2f17aea98ada06fa72a9f8959e0e5e"
OLD_THEOREM_PERIOD = 12252240

# The 6 brand-new Wave 101 error codes (MUT-43..MUT-48)
W101_NEW_CODES: dict[str, str] = {
    "MUT-43": "W101_ERR_PERIOD_NOT_IN_OPEN_397",
    "MUT-44": "W101_ERR_INCOMPLETE_GCD_FACTORIZATION",
    "MUT-45": "W101_ERR_COMPOSITE_IN_PRIME_RECORDS",
    "MUT-46": "W101_ERR_INVALID_POCKLINGTON_WITNESS",
    "MUT-47": "W101_ERR_FAN_BOUND_NOT_STRICT",
    "MUT-48": "W101_ERR_MANIFEST_W100_LINEAGE_TAMPER",
}


class W101VerificationError(ValueError):
    """Typed verification failure carrying a unique W101_ERR_* code."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"{code}: {message}")
        self.code = code
        self.message = message


def _is_int(x: Any) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def is_prime_deterministic(n: int) -> bool:
    """Deterministic primality test (exact for all n < 2^64 via Miller-Rabin bases,
    and trial division for small n)."""
    if not _is_int(n) or n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for sp in small_primes:
        if n == sp:
            return True
        if n % sp == 0:
            return False
    if n < 37 * 37:
        return True
    # Write n - 1 = d * 2^s
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    # Deterministic witness set for all n < 2^64 (Sorenson & Webster / Sinclair)
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def load_open_cohort() -> dict[str, Any]:
    """Load real canonical open-397 cohort and finite_union from /tmp/w101_join.json."""
    if W101_JOIN_PATH.exists():
        data = json.loads(W101_JOIN_PATH.read_text(encoding="utf-8"))
        ids = data["ids"]
        return {
            "source": str(W101_JOIN_PATH),
            "canonical_min": min(ids["canonical"]),
            "canonical_max": max(ids["canonical"]),
            "finite_union": frozenset(ids["finite_union"]),
            "remaining_397": frozenset(ids["remaining"]),
            "counts": data["counts"],
        }
    return {
        "source": "FALLBACK_MISSING_W101_JOIN",
        "canonical_min": 10002960,
        "canonical_max": 10999800,
        "finite_union": frozenset({10022400, 10024560, 10034640, 10982400, 10999800}),
        "remaining_397": frozenset({10002960, 10004400, 10006920}),
        "counts": {"canonical": 557, "finite_union": 160, "remaining": 397},
    }


def verify_candidate_new_ge100(record: dict[str, Any], cohort: dict[str, Any]) -> None:
    """MUT-43 guard: reject already-closed or out-of-cohort periods."""
    code = W101_NEW_CODES["MUT-43"]
    if record.get("claim_type") != "candidate_new_ge100_exclusion":
        return
    L = record.get("L")
    if not _is_int(L) or L <= 0:
        raise W101VerificationError(code, f"invalid period L={L!r}")
    if OLD_THEOREM_PERIOD % L == 0:
        raise W101VerificationError(
            code, f"L={L} divides already-excluded repository period {OLD_THEOREM_PERIOD}"
        )
    if L in cohort["finite_union"]:
        raise W101VerificationError(code, f"L={L} is already in finite_union (closed)")
    if not (cohort["canonical_min"] <= L <= cohort["canonical_max"]):
        raise W101VerificationError(
            code,
            f"L={L} outside canonical GE100 cohort [{cohort['canonical_min']}, {cohort['canonical_max']}]",
        )
    if L not in cohort["remaining_397"]:
        raise W101VerificationError(code, f"L={L} is not in open remaining_397 cohort")


def verify_gcd_factorization(record: dict[str, Any]) -> None:
    """MUT-44 guard: enforce exact prod(p^v) == gcd(2^L - 1, 3^L - 1)."""
    code = W101_NEW_CODES["MUT-44"]
    L = record.get("L")
    factors = record.get("factors")
    if not _is_int(L) or L <= 0 or not isinstance(factors, list) or not factors:
        raise W101VerificationError(code, f"malformed factorization payload for L={L!r}")
    expected_g = math.gcd((1 << L) - 1, pow(3, L) - 1)
    prod = 1
    seen: set[int] = set()
    for item in factors:
        if not (isinstance(item, (list, tuple)) and len(item) == 2):
            raise W101VerificationError(code, f"malformed factor entry {item!r}")
        p, v = item
        if not (_is_int(p) and _is_int(v) and p >= 2 and v >= 1):
            raise W101VerificationError(code, f"invalid prime-power entry ({p!r}, {v!r})")
        if p in seen:
            raise W101VerificationError(code, f"duplicate prime factor {p}")
        seen.add(p)
        prod *= p ** v
    if prod != expected_g:
        cofactor = expected_g // prod if (prod > 0 and expected_g % prod == 0) else None
        raise W101VerificationError(
            code,
            f"prod(p^v)={prod} != G({L})={expected_g} (missing_cofactor={cofactor})",
        )


def verify_prime_records(record: dict[str, Any]) -> None:
    """MUT-45 guard: reject any composite (including Carmichael numbers like 561)."""
    code = W101_NEW_CODES["MUT-45"]
    prime_records = record.get("prime_records")
    if not isinstance(prime_records, list) or not prime_records:
        raise W101VerificationError(code, "prime_records must be a non-empty list")
    for idx, entry in enumerate(prime_records):
        p = entry.get("p") if isinstance(entry, dict) else entry
        if not _is_int(p) or p < 2 or not is_prime_deterministic(p):
            raise W101VerificationError(
                code, f"prime_records[{idx}]={p!r} is composite or invalid"
            )


def verify_pocklington_witness(record: dict[str, Any]) -> None:
    """MUT-46 guard: verify Pocklington primality certificate for large prime p.

    Checks:
      1. F = prod(q^e) divides p - 1 and F > isqrt(p) (strictly F * F > p).
      2. Each prime factor q of F is certified prime (recursive / deterministic).
      3. 1 < a < p.
      4. a^(p-1) == 1 (mod p).
      5. gcd(a^((p-1)//q) - 1, p) == 1 for every distinct prime factor q | F.
    """
    code = W101_NEW_CODES["MUT-46"]
    cert = record.get("pocklington_cert")
    if not isinstance(cert, dict):
        raise W101VerificationError(code, "missing pocklington_cert")
    p = cert.get("p")
    a = cert.get("witness_a")
    f_factors = cert.get("F_factors")
    if not (_is_int(p) and p >= 3 and _is_int(a) and isinstance(f_factors, list) and f_factors):
        raise W101VerificationError(code, "malformed pocklington_cert fields")
    if not (1 < a < p):
        raise W101VerificationError(code, f"witness a={a} out of range (1, {p})")
    F = 1
    primes_q: list[int] = []
    for item in f_factors:
        if not (isinstance(item, (list, tuple)) and len(item) == 2):
            raise W101VerificationError(code, f"malformed F factor {item!r}")
        q, e = item
        if not (_is_int(q) and _is_int(e) and q >= 2 and e >= 1):
            raise W101VerificationError(code, f"invalid F factor ({q!r}, {e!r})")
        if not is_prime_deterministic(q):
            raise W101VerificationError(code, f"factor q={q} of F is not prime")
        F *= q ** e
        primes_q.append(q)
    pm1 = p - 1
    if pm1 % F != 0:
        raise W101VerificationError(code, f"F={F} does not divide p-1={pm1}")
    if F * F <= p:
        raise W101VerificationError(code, f"Pocklington bound failed: F^2 <= p (F={F}, p={p})")
    if pow(a, pm1, p) != 1:
        raise W101VerificationError(code, f"Fermat condition failed: {a}^(p-1) != 1 mod p")
    for q in primes_q:
        g = math.gcd(pow(a, pm1 // q, p) - 1, p)
        if g != 1:
            raise W101VerificationError(
                code, f"Pocklington gcd failed for q={q}: gcd({a}^((p-1)/{q})-1, p)={g} != 1"
            )


def verify_fan_bound_strict(record: dict[str, Any]) -> None:
    """MUT-47 guard: reject STRICT_UNSAT if direct Fan Bound B_C >= n (min_cost <= H - n)."""
    code = W101_NEW_CODES["MUT-47"]
    cert = record.get("fan_cert")
    if not isinstance(cert, dict):
        raise W101VerificationError(code, "missing fan_cert")
    status = cert.get("status")
    if status != "STRICT_UNSAT":
        return
    n = cert.get("n")
    H = cert.get("H")
    B_C = cert.get("B_C")
    min_cost = cert.get("min_cost")
    if not all(_is_int(x) and x >= 0 for x in (n, H, B_C, min_cost)):
        raise W101VerificationError(code, "non-integer fan certificate field")
    if H - B_C != min_cost:
        raise W101VerificationError(
            code, f"inconsistent fan bound: H - B_C = {H - B_C} != min_cost = {min_cost}"
        )
    if B_C >= n or min_cost <= H - n:
        raise W101VerificationError(
            code,
            f"false STRICT_UNSAT: B_C={B_C} >= n={n} (min_cost={min_cost} <= H-n={H - n})",
        )


def verify_lineage_chain(record: dict[str, Any]) -> None:
    """MUT-48 guard: verify 6-checkpoint lineage_chain anchors exact W100 audit commit."""
    code = W101_NEW_CODES["MUT-48"]
    chain = record.get("lineage_chain")
    if not isinstance(chain, list) or len(chain) != 6:
        raise W101VerificationError(
            code, f"lineage_chain must have exactly 6 checkpoints, got {len(chain) if isinstance(chain, list) else type(chain).__name__}"
        )
    hex40 = re.compile(r"^[0-9a-f]{40}$")
    prev_sha: str | None = None
    w100_seen = False
    for idx, cp in enumerate(chain):
        if not isinstance(cp, dict):
            raise W101VerificationError(code, f"checkpoint[{idx}] is not a dict")
        sha = cp.get("commit_sha")
        prev = cp.get("prev_commit")
        if not isinstance(sha, str) or not hex40.match(sha):
            raise W101VerificationError(code, f"checkpoint[{idx}] invalid commit_sha={sha!r}")
        if idx > 0 and prev != prev_sha:
            raise W101VerificationError(
                code, f"checkpoint[{idx}] broken link prev_commit={prev!r} != {prev_sha!r}"
            )
        if cp.get("checkpoint") == "W100":
            w100_seen = True
            if sha != W100_AUDIT_COMMIT:
                raise W101VerificationError(
                    code,
                    f"tampered W100 audit commit: got {sha}, expected {W100_AUDIT_COMMIT}",
                )
        prev_sha = sha
    if not w100_seen:
        raise W101VerificationError(code, "missing W100 checkpoint in 6-checkpoint lineage_chain")


def verify_bundle(bundle: dict[str, Any], cohort: dict[str, Any]) -> None:
    """Unified Wave 101 semantic gate running all 6 new MUT-43..MUT-48 guards."""
    verify_candidate_new_ge100(bundle, cohort)
    verify_gcd_factorization(bundle)
    verify_prime_records(bundle)
    verify_pocklington_witness(bundle)
    verify_fan_bound_strict(bundle)
    verify_lineage_chain(bundle)


def build_valid_baseline(cohort: dict[str, Any]) -> dict[str, Any]:
    """Construct a mathematically valid baseline bundle passing all 6 guards."""
    # Real 65-bit prime constructed from q = 2^61 - 1 (M61 Mersenne prime):
    # p = 32 * q + 1? Let's verify exact deterministic search for small even k.
    # For a self-contained Pocklington certificate with F = 2^61 - 1 (F^2 > p holds when k < 2^61 - 1).
    q = (1 << 61) - 1  # 2305843009213693951 (known Mersenne prime M61)
    if not is_prime_deterministic(q):
        raise RuntimeError("q is not prime")
    # Use a known certified prime p = 18 * q + 1? Test deterministically at construction.
    p = None
    for k in range(2, 500, 2):
        cand = k * q + 1
        # Check Fermat base 2 and small prime divisors before MR
        if pow(2, q, cand) != 1 and pow(2, cand - 1, cand) == 1:
            if math.gcd(pow(2, (cand - 1) // q, cand) - 1, cand) == 1:
                p = cand
                witness_a = 2
                break
    if p is None:
        raise RuntimeError("failed to find Pocklington prime over M61")

    return {
        "claim_type": "candidate_new_ge100_exclusion",
        "L": 12,  # small period used for fast exact GCD factorization demo
        "factors": [[5, 1], [7, 1], [13, 1]],  # G(12) = gcd(2^12-1, 3^12-1) = 455
        "prime_records": [
            {"p": 5},
            {"p": 7},
            {"p": 13},
            {"p": 1000003},
        ],
        "pocklington_cert": {
            "p": p,
            "witness_a": witness_a,
            "F_factors": [[q, 1]],
        },
        "fan_cert": {
            "status": "STRICT_UNSAT",
            "L": 65520,
            "n": 1200,
            "width": 2,
            "H": 1425,
            "B_C": 1173,
            "min_cost": 252,  # H - B_C = 252 > H - n = 225
        },
        "lineage_chain": [
            {"checkpoint": "W96", "commit_sha": "1111111111111111111111111111111111111196", "prev_commit": None},
            {"checkpoint": "W97", "commit_sha": "2222222222222222222222222222222222222297", "prev_commit": "1111111111111111111111111111111111111196"},
            {"checkpoint": "W98", "commit_sha": "3333333333333333333333333333333333333398", "prev_commit": "2222222222222222222222222222222222222297"},
            {"checkpoint": "W99", "commit_sha": W99_PARENT_COMMIT, "prev_commit": "3333333333333333333333333333333333333398"},
            {"checkpoint": "W100", "commit_sha": W100_AUDIT_COMMIT, "prev_commit": W99_PARENT_COMMIT},
            {"checkpoint": "W101", "commit_sha": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa01", "prev_commit": W100_AUDIT_COMMIT},
        ],
    }


def load_w100_codes(ref_path: Path) -> tuple[bool, list[str]]:
    """Extract unique W100_ERR_* codes from w100_redteam_and_manifest.py if present."""
    if not ref_path.exists():
        return False, []
    text = ref_path.read_text(encoding="utf-8", errors="replace")
    codes = sorted(set(re.findall(r"\bW100_ERR_[A-Z0-9_]+\b", text)))
    return True, codes


def run_suite() -> dict[str, Any]:
    cohort = load_open_cohort()
    baseline = build_valid_baseline(cohort)

    # For MUT-43 valid baseline, use a real period from remaining_397
    valid_open_L = sorted(cohort["remaining_397"])[0]
    candidate_baseline = copy.deepcopy(baseline)
    candidate_baseline["L"] = valid_open_L
    verify_candidate_new_ge100(candidate_baseline, cohort)

    # Verify individual guards pass on baseline
    verify_gcd_factorization(baseline)
    verify_prime_records(baseline)
    verify_pocklington_witness(baseline)
    verify_fan_bound_strict(baseline)
    verify_lineage_chain(baseline)

    # Live mutation specs (each produces a tuple of mutated cases to test)
    mutations: list[tuple[str, str, str, list[tuple[str, Any]]]] = []

    # MUT-43: already-closed small period (55440) AND finite_union period (10022400)
    m43_small = copy.deepcopy(candidate_baseline)
    m43_small["L"] = 55440
    m43_fu = copy.deepcopy(candidate_baseline)
    m43_fu["L"] = sorted(cohort["finite_union"])[0]
    mutations.append((
        "MUT-43",
        W101_NEW_CODES["MUT-43"],
        "verify_candidate_new_ge100",
        [("small_closed_55440", m43_small), (f"finite_union_{m43_fu['L']}", m43_fu)],
    ))

    # MUT-44: drop cofactor [13, 1] from G(12) = 455
    m44 = copy.deepcopy(baseline)
    m44["factors"] = [[5, 1], [7, 1]]  # prod = 35 != 455
    mutations.append((
        "MUT-44",
        W101_NEW_CODES["MUT-44"],
        "verify_gcd_factorization",
        [("missing_cofactor_13_on_G12", m44)],
    ))

    # MUT-45: inject Carmichael number 561 into prime_records
    m45 = copy.deepcopy(baseline)
    m45["prime_records"].append({"p": 561})
    mutations.append((
        "MUT-45",
        W101_NEW_CODES["MUT-45"],
        "verify_prime_records",
        [("carmichael_561", m45)],
    ))

    # MUT-46: invalid Pocklington witness (a=1 and a=cand_bad failing gcd/Fermat)
    m46_a1 = copy.deepcopy(baseline)
    m46_a1["pocklington_cert"]["witness_a"] = 1
    # Also test a composite p = 2*q_bad + 1 where witness_a fails Fermat check
    m46_bad_fermat = copy.deepcopy(baseline)
    m46_bad_fermat["pocklington_cert"]["p"] = m46_bad_fermat["pocklington_cert"]["p"] + 2
    mutations.append((
        "MUT-46",
        W101_NEW_CODES["MUT-46"],
        "verify_pocklington_witness",
        [("witness_a_equals_1", m46_a1), ("invalid_p_plus_2", m46_bad_fermat)],
    ))

    # MUT-47: false STRICT_UNSAT when B_C >= n (boundary tie B_C == n, and B_C > n)
    m47_tie = copy.deepcopy(baseline)
    m47_tie["fan_cert"].update({"B_C": 1200, "min_cost": 225})  # B_C == n, min_cost == H - n
    m47_gt = copy.deepcopy(baseline)
    m47_gt["fan_cert"].update({"B_C": 1205, "min_cost": 220})  # B_C > n, min_cost < H - n
    mutations.append((
        "MUT-47",
        W101_NEW_CODES["MUT-47"],
        "verify_fan_bound_strict",
        [("boundary_tie_BC_eq_n", m47_tie), ("strict_violation_BC_gt_n", m47_gt)],
    ))

    # MUT-48: tampered Wave 100 audit commit in 6-checkpoint lineage_chain
    m48 = copy.deepcopy(baseline)
    tampered = W100_AUDIT_COMMIT[:-1] + ("0" if W100_AUDIT_COMMIT[-1] != "0" else "1")
    m48["lineage_chain"][4]["commit_sha"] = tampered
    m48["lineage_chain"][5]["prev_commit"] = tampered
    mutations.append((
        "MUT-48",
        W101_NEW_CODES["MUT-48"],
        "verify_lineage_chain",
        [("flipped_last_hex_char_w100_sha", m48)],
    ))

    guard_map = {
        "verify_candidate_new_ge100": lambda rec: verify_candidate_new_ge100(rec, cohort),
        "verify_gcd_factorization": verify_gcd_factorization,
        "verify_prime_records": verify_prime_records,
        "verify_pocklington_witness": verify_pocklington_witness,
        "verify_fan_bound_strict": verify_fan_bound_strict,
        "verify_lineage_chain": verify_lineage_chain,
    }

    results: list[dict[str, Any]] = []
    killed_codes: list[str] = []
    all_killed = True

    for mut_id, expected_code, guard_name, cases in mutations:
        fn = guard_map[guard_name]
        sub_results = []
        mut_ok = True
        for label, payload in cases:
            try:
                fn(payload)
                mut_ok = False
                sub_results.append({"case": label, "killed": False, "got_code": None, "detail": "SURVIVED"})
            except W101VerificationError as exc:
                ok = exc.code == expected_code
                if not ok:
                    mut_ok = False
                sub_results.append({
                    "case": label,
                    "killed": True,
                    "got_code": exc.code,
                    "code_match": ok,
                    "detail": exc.message,
                })
        if mut_ok:
            killed_codes.append(expected_code)
        else:
            all_killed = False
        results.append({
            "id": mut_id,
            "expected_code": expected_code,
            "guard": guard_name,
            "passed": mut_ok,
            "cases": sub_results,
        })

    # Verify uniqueness of the 6 new W101_ERR_* codes
    new_codes_list = list(W101_NEW_CODES.values())
    new_unique = len(set(new_codes_list)) == 6
    new_suffixes = {c.split("_ERR_", 1)[1] for c in new_codes_list}

    # Check against /tmp/wave100_pkg/w100_redteam_and_manifest.py if present
    w100_present, w100_codes = load_w100_codes(W100_REF_PATH)
    exact_collisions: list[str] = []
    suffix_collisions: list[str] = []
    if w100_present:
        w100_set = set(w100_codes)
        w100_suffixes = {c.split("_ERR_", 1)[1] for c in w100_codes}
        exact_collisions = sorted(set(new_codes_list) & w100_set)
        suffix_collisions = sorted(new_suffixes & w100_suffixes)
        total_unique = len(w100_set | set(new_codes_list))
        collision_status = (
            "PASS_48_OF_48"
            if len(w100_set) == 42 and total_unique == 48 and not exact_collisions and not suffix_collisions
            else "CHECK_FAILED"
        )
    else:
        total_unique = len(set(new_codes_list))
        collision_status = "UNVERIFIED_W100_REF_ABSENT"

    summary = {
        "script": str(Path(__file__).resolve()),
        "python_optimize_flag": sys.flags.optimize,
        "python_dont_write_bytecode": sys.flags.dont_write_bytecode,
        "cohort_source": cohort["source"],
        "cohort_counts": cohort["counts"],
        "valid_open_sample_L": valid_open_L,
        "pocklington_demo_prime_bits": baseline["pocklington_cert"]["p"].bit_length(),
        "new_mutations_killed": f"{len(killed_codes)}/6",
        "new_codes_unique": f"{len(set(new_codes_list))}/6",
        "all_new_mutations_passed": all_killed and new_unique,
        "w100_ref_path": str(W100_REF_PATH),
        "w100_ref_present": w100_present,
        "w100_codes_found": len(w100_codes) if w100_present else None,
        "exact_collisions_with_w100": exact_collisions if w100_present else None,
        "suffix_collisions_with_w100": suffix_collisions if w100_present else None,
        "total_unique_codes": total_unique,
        "collision_check_status": collision_status,
        "results": results,
    }
    return summary


if __name__ == "__main__":
    out = run_suite()
    print(json.dumps(out, indent=2))
    if not out["all_new_mutations_passed"]:
        sys.exit(1)
    if out["w100_ref_present"] and out["collision_check_status"] != "PASS_48_OF_48":
        sys.exit(2)
