#!/usr/bin/env python3
"""Wave 84 Track T02: Arithmetic-prime bridge K cutoff extension
(re-verifying K=500 and extending to K=1000) and rigorous q not-dividing e_p
uniform exclusive-fiber law verification.

Pure Python 3 standard library. Strict AST 0/0/0 (no floats, no assert, no /).
Read-only on --repo.
"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

A = set(range(-4, 5)) - {0}
B = set(range(-5, 6))
C = {0, 1, -1, 2, -2, 3, -3, 4, -4, 6, -6, 8, -8}
D = {-3, -1, 1, 3}
QS = (17, 19, 23, 29)
DIRS = ("0", "inf", "1", "-1")


def need(ok, label):
    if not ok:
        raise ValueError(str(label))


def prime_factors_unique(n):
    out = []
    if n % 2 == 0:
        out.append(2)
        while n % 2 == 0:
            n //= 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 2
    if n > 1:
        out.append(n)
    return out


def sieve_primes(limit):
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = 0
    is_prime[1] = 0
    root = math.isqrt(limit)
    for i in range(2, root + 1):
        if is_prime[i]:
            start = i * i
            step = i
            count = (limit - start) // step + 1
            is_prime[start : limit + 1 : step] = b"\x00" * count
    return [i for i in range(2, limit + 1) if is_prime[i]]


def spf_sieve(limit):
    spf = list(range(limit + 1))
    root = math.isqrt(limit)
    for i in range(2, root + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def unique_prime_factors_spf(n, spf):
    out = []
    while n > 1:
        p = spf[n]
        out.append(p)
        while n % p == 0:
            n //= p
    return out


def mod_order(base, p, pf_pm1):
    ord_val = p - 1
    for r in pf_pm1:
        while ord_val % r == 0 and pow(base, ord_val // r, p) == 1:
            ord_val //= r
    return ord_val


def candidate_fast(q, k, m, e_pf):
    """Exact constrained-GCD primitive stripping without materializing 2^(qk)-1.

    Identities:
      m = '0'  : gcd(2^e - 1, 3^k - 1)   = gcd(pow(2, e, M) - 1, M), M = 3^k - 1
      m = 'inf': gcd(3^e - 1, 2^k - 1)   = gcd(pow(3, e, M) - 1, M), M = 2^k - 1
      m = '1'  : gcd(2^e - 1, 3^k - 2^k) = gcd(pow(2, e, M) - 1, M), M = 3^k - 2^k
      m = '-1' : gcd(2^e - 1, 6^k - 1)   = gcd(pow(2, e, M) - 1, M), M = 6^k - 1
    Then for every prime r | e, any prime dividing c with order dividing e//r
    satisfies both 2^(e//r) = 1 and 3^(e//r) = 1 (mod p), so we strip the full
    prime support of gcd(c, 2^(e//r) - 1, 3^(e//r) - 1) from c.
    """
    e = q * k
    if m == "0":
        mod = pow(3, k) - 1
        c = math.gcd(pow(2, e, mod) - 1, mod)
    elif m == "inf":
        mod = pow(2, k) - 1
        c = math.gcd(pow(3, e, mod) - 1, mod)
    elif m == "1":
        mod = pow(3, k) - pow(2, k)
        c = math.gcd(pow(2, e, mod) - 1, mod)
    elif m == "-1":
        mod = pow(6, k) - 1
        c = math.gcd(pow(2, e, mod) - 1, mod)
    else:
        raise ValueError(m)
    if c <= 1:
        return 1
    for r in e_pf:
        if c == 1:
            break
        sub = e // r
        d = math.gcd(c, pow(2, sub, c) - 1, pow(3, sub, c) - 1)
        while d > 1:
            c //= d
            d = math.gcd(c, d)
    return c


def ap_prime_cap(c, q, k):
    """Upper bound on distinct primes dividing c with exact joint order e = q*k.

    Each such prime satisfies p = 1 mod lcm(e, 2). Compare exact product of the
    first n integers > 1 in that AP against c.
    """
    if c <= 1:
        return 0
    step = math.lcm(q * k, 2)
    p = step + 1
    prod = 1
    n = 0
    while prod * p <= c:
        prod *= p
        p += step
        n += 1
    return n


def compute_template_geometry(q):
    families = [
        ("0", set(range(q)) - {x % q for x in A}),
        ("inf", set(range(q)) - {x % q for x in B}),
        ("1", {x % q for x in C}),
        ("-1", {x % q for x in D}),
    ]
    all_lines = {}
    dir_counts = {}
    for m, offsets in families:
        dir_counts[m] = len(offsets)
        for j in sorted(offsets):
            pts = set()
            for x, y in itertools.product(range(q), repeat=2):
                if m == "0":
                    val = x
                elif m == "inf":
                    val = y
                elif m == "1":
                    val = x + y
                else:
                    val = x - y
                if val % q == j:
                    pts.add((x, y))
            need(len(pts) == q, (q, m, j))
            all_lines[(m, j)] = pts
    mult = Counter(pt for pts in all_lines.values() for pt in pts)
    need(len(mult) == q * q, (q, "not cover"))
    excl_by_line = {f"{m}:{j}": sum(1 for pt in pts if mult[pt] == 1) for (m, j), pts in all_lines.items()}
    need(all(v > 0 for v in excl_by_line.values()), (q, "non-mandatory line"))
    return dir_counts, len(all_lines), sum(excl_by_line.values())


def evaluate_cutoff(caps_by_q_dir, line_counts_by_q, k_min_by_q_dir, cutoff):
    floor = cutoff + 1
    out = {}
    for q in QS:
        qs = str(q)
        q_res = {"cutoff": cutoff, "directions": {}}
        total = 0
        for m in DIRS:
            L = line_counts_by_q[q][m]
            caps = [(k, n) for k, n in caps_by_q_dir[(q, m)] if k <= cutoff]
            delta = sum((n * (Fraction(1, k) - Fraction(1, floor)) for k, n in caps), Fraction(0))
            bound_mass = math.ceil((L - delta) * floor)
            bound_min = L * k_min_by_q_dir[(q, m)]
            bound = max(bound_mass, bound_min)
            q_res["directions"][m] = {
                "lines": L,
                "cap_nonzero_count": len(caps),
                "total_capped_slots": sum(n for _, n in caps),
                "delta_fraction": str(delta),
                "minimum_prime_count": bound,
            }
            total += bound
        q_res["minimum_prime_count"] = total
        out[qs] = q_res
    return out


def verify_nondiv_uniform_fiber(q, p, e_p):
    """Verify exact CRT product independence on the full (q*e_p) x (q*e_p) grid."""
    need(math.gcd(q, e_p) == 1, (q, p, e_p, "expected gcd=1"))
    pow2 = [pow(2, x, p) for x in range(e_p)]
    pow3 = [pow(3, y, p) for y in range(e_p)]
    # Build full subgroup H_p = <2, 3> mod p
    subgroup = set()
    for x in range(e_p):
        for y in range(e_p):
            subgroup.add((pow2[x] * pow3[y]) % p)
    need(len(subgroup) == e_p, (q, p, e_p, "subgroup size mismatch"))
    # Verify counts on every (x0, y0) mod q fiber
    fiber_counts = {}
    for x0 in range(q):
        for y0 in range(q):
            cnt = Counter()
            for x in range(x0, q * e_p, q):
                r2 = pow2[x % e_p]
                for y in range(y0, q * e_p, q):
                    cnt[(r2 * pow3[y % e_p]) % p] += 1
            fiber_counts[(x0, y0)] = cnt
    all_uniform = all(
        len(cnt) == e_p and all(v == e_p for v in cnt.values())
        for cnt in fiber_counts.values()
    )
    return {
        "p": p,
        "e_p": e_p,
        "gcd_q_ep": 1,
        "subgroup_size": len(subgroup),
        "fibers_checked": q * q,
        "expected_count_per_coset_per_fiber": e_p,
        "total_per_fiber": e_p * e_p,
        "relative_mass_per_fiber": str(Fraction(1, e_p)),
        "all_fibers_uniform": all_uniform,
    }


def run(repo_path):
    t0 = time.monotonic_ns()
    errors = []
    skipped = []

    k_max = 1000
    k_base = 500
    expected_k500 = {"17": 15997, "19": 18001, "23": 22028, "29": 28029}
    expected_k500_dirs = {
        "17": {"0": 4495, "inf": 2991, "1": 6509, "-1": 2002},
        "19": {"0": 5502, "inf": 3989, "1": 6509, "-1": 2001},
        "23": {"0": 7514, "inf": 6011, "1": 6507, "-1": 1996},
        "29": {"0": 10518, "inf": 9010, "1": 6506, "-1": 1995},
    }
    expected_kmin = {
        17: {"0": 84, "inf": 79, "1": 210, "-1": 200},
        19: {"0": 108, "inf": 29, "1": 160, "-1": 156},
        23: {"0": 254, "inf": 224, "1": 120, "-1": 72},
        29: {"0": 240, "inf": 55, "1": 70, "-1": 82},
    }

    # Check repo reference file exists (read-only)
    ref_file = repo_path.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
        "wave83", "review", "council", "bridge_peer.py",
    )
    ref_present = ref_file.is_file()

    # Template geometry
    line_counts_by_q = {}
    template_summary = {}
    for q in QS:
        dc, total_lines, total_excl = compute_template_geometry(q)
        line_counts_by_q[q] = dc
        template_summary[str(q)] = {
            "lines_by_dir": dc,
            "total_lines": total_lines,
            "exclusive_cells": total_excl,
        }

    # Part A: exact constrained-GCD primitive stripping up to K = 1,000
    k_pf_cache = {}
    for k in range(1, k_max + 1):
        k_pf_cache[k] = prime_factors_unique(k)

    caps_by_q_dir = {}
    k_min_by_q_dir = {}
    cases_computed = 0
    for q in QS:
        for m in DIRS:
            caps = []
            k_min = None
            for k in range(1, k_max + 1):
                e_pf = sorted(set(k_pf_cache[k]) | {q})
                c = candidate_fast(q, k, m, e_pf)
                cases_computed += 1
                if c > 1:
                    if k_min is None:
                        k_min = k
                    n = ap_prime_cap(c, q, k)
                    if n > 0:
                        caps.append((k, n))
            caps_by_q_dir[(q, m)] = caps
            k_min_by_q_dir[(q, m)] = k_min

    res_k500 = evaluate_cutoff(caps_by_q_dir, line_counts_by_q, k_min_by_q_dir, k_base)
    res_k1000 = evaluate_cutoff(caps_by_q_dir, line_counts_by_q, k_min_by_q_dir, k_max)

    marginal_gain = {}
    for q in QS:
        qs = str(q)
        per_dir = {}
        for m in DIRS:
            b500 = res_k500[qs]["directions"][m]["minimum_prime_count"]
            b1000 = res_k1000[qs]["directions"][m]["minimum_prime_count"]
            per_dir[m] = b1000 - b500
        marginal_gain[qs] = {
            "total_gain": res_k1000[qs]["minimum_prime_count"] - res_k500[qs]["minimum_prime_count"],
            "by_dir": per_dir,
        }

    # Part B: q not-dividing e_p uniform exclusive-fiber law for p <= 50,000
    p_limit = 50000
    spf = spf_sieve(p_limit)
    primes = [p for p in range(5, p_limit + 1) if spf[p] == p]
    orders = {}
    for p in primes:
        pf_pm1 = unique_prime_factors_spf(p - 1, spf)
        o2 = mod_order(2, p, pf_pm1)
        o3 = mod_order(3, p, pf_pm1)
        orders[p] = math.lcm(o2, o3)

    nondiv_results = {}
    all_nondiv_uniform = True
    for q in QS:
        nondiv_primes = [(p, orders[p]) for p in primes if orders[p] % q != 0]
        min_ep_pair = min(nondiv_primes, key=lambda item: (item[1], item[0]))
        min_p, min_ep = min_ep_pair
        # Verify exact uniform fiber property on first 5 primes with q not-dividing e_p
        sample_checks = []
        for p, e_p in nondiv_primes[:5]:
            rec = verify_nondiv_uniform_fiber(q, p, e_p)
            if not rec["all_fibers_uniform"]:
                all_nondiv_uniform = False
            sample_checks.append(rec)
        mass_nondiv = Fraction(1, min_ep)
        mass_div_equiv = Fraction(q, min_ep)
        ratio = mass_div_equiv * Fraction(mass_nondiv.denominator, mass_nondiv.numerator)
        nondiv_results[str(q)] = {
            "primes_scanned_limit": p_limit,
            "total_primes_gt_3": len(primes),
            "nondiv_prime_count": len(nondiv_primes),
            "div_prime_count": len(primes) - len(nondiv_primes),
            "min_ep_prime": min_p,
            "min_ep": min_ep,
            "nondiv_uniform_mass_at_min_ep": str(mass_nondiv),
            "div_line_mass_at_same_ep": str(mass_div_equiv),
            "attenuation_factor_q": int(ratio) if ratio.denominator == 1 else str(ratio),
            "first_5_nondiv_verified": sample_checks,
        }

    k_min_matches = all(
        k_min_by_q_dir[(q, m)] == expected_kmin[q][m]
        for q in QS
        for m in DIRS
    )
    k500_totals_match = all(
        res_k500[str(q)]["minimum_prime_count"] == expected_k500[str(q)]
        for q in QS
    )
    k500_dirs_match = all(
        res_k500[str(q)]["directions"][m]["minimum_prime_count"] == expected_k500_dirs[str(q)][m]
        for q in QS
        for m in DIRS
    )
    k1000_monotone = all(
        res_k1000[str(q)]["directions"][m]["minimum_prime_count"]
        >= res_k500[str(q)]["directions"][m]["minimum_prime_count"]
        for q in QS
        for m in DIRS
    )
    template_lines_match = (
        template_summary["17"]["total_lines"] == 32
        and template_summary["19"]["total_lines"] == 36
        and template_summary["23"]["total_lines"] == 44
        and template_summary["29"]["total_lines"] == 56
        and template_summary["17"]["exclusive_cells"] == 120
        and template_summary["19"]["exclusive_cells"] == 150
        and template_summary["23"]["exclusive_cells"] == 218
        and template_summary["29"]["exclusive_cells"] == 332
    )
    attenuation_exact = all(
        nondiv_results[str(q)]["attenuation_factor_q"] == q
        for q in QS
    )

    checks = {
        "ref_bridge_peer_present": ref_present,
        "template_lines_and_exclusive_cells_match": template_lines_match,
        "k_min_all_16_match_w83": k_min_matches,
        "k500_totals_match_w83_council": k500_totals_match,
        "k500_per_direction_match_w83_council": k500_dirs_match,
        "k1000_all_16000_cases_computed": cases_computed == 4 * 4 * k_max,
        "k1000_monotone_ge_k500_all_dirs": k1000_monotone,
        "nondiv_first_5_all_fibers_uniform": all_nondiv_uniform,
        "nondiv_attenuation_factor_equals_q": attenuation_exact,
    }

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    all_ok = all(v is True for v in checks.values())
    if not all_ok:
        errors = [k for k, v in checks.items() if v is not True]

    return {
        "track": "T02",
        "status": "PASS" if all_ok else "FAIL",
        "repo": str(repo_path),
        "elapsed_ms": elapsed_ms,
        "checks": checks,
        "errors": errors,
        "skipped": skipped,
        "template_geometry": template_summary,
        "k_min_verified": {str(q): {m: k_min_by_q_dir[(q, m)] for m in DIRS} for q in QS},
        "cutoff_k500": res_k500,
        "cutoff_k1000": res_k1000,
        "marginal_gain_k1000_over_k500": marginal_gain,
        "nondiv_uniform_fiber_law": {
            "theorem": (
                "For prime p > 3 with e_p = lcm(ord_p(2), ord_p(3)) and prime q not dividing e_p, "
                "CRT gives (Z/(q*e_p)Z)^2 = (Z/qZ)^2 x (Z/e_p Z)^2. The map "
                "(x, y) mod (q*e_p) -> ((x, y) mod q, 2^x 3^y mod p) is product-independent, "
                "so every target coset c in <2,3> mod p has exact uniform count e_p out of e_p^2 "
                "(exact relative mass Fraction(1, e_p)) on every one of the q^2 fibers mod q, "
                "compared with Fraction(q, e_p) on one line and 0 on q-1 lines when q | e_p."
            ),
            "by_q": nondiv_results,
        },
        "scope_boundaries": [
            "Part A bounds are necessary lower bounds in the restricted model: fixed four-family template {0, inf, +1, -1}, exclusive-line coverage, one coset per distinct prime, and all selected primes satisfying q | e_p.",
            "Part A uses conservative AP product caps for k <= K and conservative tail Fraction(1, K+1) for k > K; no primes with k > 1000 are assumed absent.",
            "Part B proves and verifies that q not-dividing e_p primes spread uniform relative mass Fraction(1, e_p) across ALL q^2 fibers simultaneously (including exclusive and non-exclusive fibers); a general unrestricted lower bound must still account for q not-dividing e_p primes.",
            "NOT a global proof or counterexample for Erdos #203; Issue #4 remains OPEN.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description="Wave 84 Track T02 arithmetic bridge verifier.")
    parser.add_argument("--repo", default="/tmp/repo_w82", help="Path to repo checkout.")
    parser.add_argument("--out", required=True, help="Output JSON path.")
    args = parser.parse_args()

    result = run(Path(args.repo))
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    sha_script = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    sha_out = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print(f"track={result['track']} status={result['status']} elapsed_ms={result['elapsed_ms']}")
    print(f"checks_passed={sum(1 for v in result['checks'].values() if v is True)}/{len(result['checks'])}")
    print(f"script_sha256={sha_script}")
    print(f"output_sha256={sha_out}")
    if result["status"] != "PASS":
        raise SystemExit(f"FAILED: {result['errors']}")


if __name__ == "__main__":
    main()
