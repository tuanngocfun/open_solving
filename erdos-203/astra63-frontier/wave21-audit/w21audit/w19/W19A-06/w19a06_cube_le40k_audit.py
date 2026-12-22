#!/usr/bin/env python3
"""Wave 19A-06: Complete independent GMP cofactor & prime audit for Cube e <= 40,000."""
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from math import gcd, isqrt
from pathlib import Path
from sympy import isprime

WORKDIR = Path("/working_dir/c_efda0e1feb0744f7")
DEPS_MOD144 = Path("/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod144")
POOL_PATH = Path("/working_dir/c_05ebc1c45a6b7b9d/artifacts/wave12_release/inputs/dependencies/mod36/order35000_pool.txt")
CERTIFY_P37_PATH = Path("/working_dir/c_f1747e554a7d588a/wave17_pkg/02_cube_225k_p37_8847/certify_cube_p37_192orbits.py")
CUBE_COFACTOR_ORIG = Path("/working_dir/c_f1747e554a7d588a/wave18_council/cube_cofactor.cpp")
CUBE_COFACTOR_FAST = Path("/working_dir/c_7ba649e06705e4a9/cube_cofactor_fast.cpp")
W18A03_REPORT = Path("/working_dir/c_f1747e554a7d588a/wave18_pkg/01_division1_repairs/w18a03_cofactor_audit_report.json")
CERT_8841 = Path("/working_dir/c_f1747e554a7d588a/wave18_pkg/01_division1_repairs/cert_cube_p37_225k_unconditional_8841.json")
CERT_225K = Path("/working_dir/c_f1747e554a7d588a/wave17_pkg/02_cube_225k_p37_8847/cert_cube_universal_225k_complete.json")

CPP_SRC = WORKDIR / "cube_cofactor_le40k.cpp"
CPP_BIN = WORKDIR / "cube_cofactor_le40k"
OUT_REPORT = WORKDIR / "w19a06_cube_le40k_report.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distinct_prime_factors(n: int):
    out = []
    q = 2
    while q * q <= n:
        if n % q == 0:
            out.append(q)
            while n % q == 0:
                n //= q
        q += 1
    if n > 1:
        out.append(n)
    return out


def verify_prime_exact(p: int, e: int) -> tuple[bool, str]:
    if p < 2 or e < 1:
        return False, "range"
    # Deterministic trial division for p < 2^32, sympy.isprime (BPSW) for larger
    if p < (1 << 32):
        if p == 2:
            pass
        elif p % 2 == 0:
            return False, "composite_even"
        else:
            r = isqrt(p)
            for k in range(3, r + 1, 2):
                if p % k == 0:
                    return False, f"composite_div_{k}"
    else:
        if not isprime(p):
            return False, "composite_bpsw"
    if (p - 1) % e != 0:
        return False, "index_not_div"
    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
        return False, "not_order_div"
    for q in distinct_prime_factors(e):
        if pow(2, e // q, p) == 1 and pow(3, e // q, p) == 1:
            return False, f"nonminimal_q_{q}"
    return True, "ok"


def run_gmp_batch(label: str, order_list, groups, nthreads: int):
    in_path = WORKDIR / f"orders_{label}.txt"
    with in_path.open("w") as f:
        for e in order_list:
            ps = sorted(groups.get(e, []))
            f.write(f"{e} {len(ps)}")
            for p in ps:
                f.write(f" {p}")
            f.write("\n")

    t0 = time.time()
    proc = subprocess.run(
        [str(CPP_BIN), str(in_path), str(nthreads)],
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = time.time() - t0
    log_path = WORKDIR / f"gmp_{label}.log"
    log_path.write_text(proc.stdout + ("\n--- STDERR ---\n" + proc.stderr if proc.stderr else ""))

    failed_orders = []
    for line in proc.stderr.splitlines():
        if line.startswith("FAIL cofactor e="):
            failed_orders.append(line.strip())

    sq_orders = 0
    for line in proc.stdout.splitlines():
        if line.startswith("prime_square_orders "):
            sq_orders = int(line.split()[1])

    passed = len(order_list) - len(failed_orders) if proc.returncode in (0, 1) else 0
    return {
        "label": label,
        "input_file": str(in_path),
        "input_sha256": sha256_file(in_path),
        "log_file": str(log_path),
        "log_sha256": sha256_file(log_path),
        "returncode": proc.returncode,
        "checked": len(order_list),
        "passed": passed,
        "failed": len(failed_orders),
        "failed_details": failed_orders[:20],
        "prime_square_orders": sq_orders,
        "threads": nthreads,
        "elapsed_wall_s": round(elapsed, 3),
        "status": "PASS" if proc.returncode == 0 and len(failed_orders) == 0 else "FAIL",
    }


def main():
    t_total = time.time()
    sys.path.insert(0, str(DEPS_MOD144))
    import frontier_base as fb
    from fractions import Fraction

    # 1. Inspect pool & fb.known_extra
    pool_raw = POOL_PATH.read_bytes()
    pool_sha = hashlib.sha256(pool_raw).hexdigest()
    pool_lines = pool_raw.decode().splitlines()
    pool_pairs = [tuple(map(int, line.split())) for line in pool_lines]
    pool_dict = dict(pool_pairs)

    known_extra = dict(fb.known_extra)
    known_extra_bytes = "".join(f"{p} {e}\n" for p, e in sorted(known_extra.items())).encode()
    known_extra_sha = hashlib.sha256(known_extra_bytes).hexdigest()

    overlap = set(pool_dict) & set(known_extra)
    combined = {**pool_dict, **known_extra}

    groups_le35k = defaultdict(list)
    for p, e in pool_dict.items():
        groups_le35k[e].append(p)

    groups_35k_40k = defaultdict(list)
    for p, e in known_extra.items():
        groups_35k_40k[e].append(p)

    # 2. Verify every single prime in pool_dict and known_extra
    t_prim = time.time()
    prime_failures = []
    ge_2p32 = 0
    ge_2p64 = 0
    max_p = 0
    max_p_bits = 0
    for p, e in sorted(combined.items()):
        if p > max_p:
            max_p = p
        bl = p.bit_length()
        if bl > max_p_bits:
            max_p_bits = bl
        if p >= (1 << 32):
            ge_2p32 += 1
        if p >= (1 << 64):
            ge_2p64 += 1
        ok, reason = verify_prime_exact(p, e)
        if not ok:
            prime_failures.append({"p": str(p), "e": e, "reason": reason})
    prim_elapsed = time.time() - t_prim

    print(
        f"[PRIME CHECK] total={len(combined)} passed={len(combined) - len(prime_failures)} "
        f"failed={len(prime_failures)} ge_2p32={ge_2p32} ge_2p64={ge_2p64} "
        f"max_bits={max_p_bits} elapsed={prim_elapsed:.2f}s",
        flush=True,
    )

    # 3. Compile cube_cofactor_le40k.cpp
    t_comp = time.time()
    subprocess.run(
        ["g++", "-O3", "-std=c++17", "-fopenmp", str(CPP_SRC), "-lgmpxx", "-lgmp", "-o", str(CPP_BIN)],
        check=True,
    )
    comp_elapsed = time.time() - t_comp
    print(f"[COMPILE] cube_cofactor_le40k compiled in {comp_elapsed:.2f}s", flush=True)

    # 4. Run GMP exact primitive gcd cofactor verification over ALL 40,000 orders
    nthreads = min(4, os.cpu_count() or 2)
    res_le35k = run_gmp_batch("le35k", list(range(1, 35001)), groups_le35k, nthreads)
    print(f"[GMP 1..35000] {res_le35k['status']} checked={res_le35k['checked']} passed={res_le35k['passed']} "
          f"failed={res_le35k['failed']} wall={res_le35k['elapsed_wall_s']}s", flush=True)

    res_35k_40k = run_gmp_batch("35k_40k", list(range(35001, 40001)), groups_35k_40k, nthreads)
    print(f"[GMP 35001..40000] {res_35k_40k['status']} checked={res_35k_40k['checked']} passed={res_35k_40k['passed']} "
          f"failed={res_35k_40k['failed']} wall={res_35k_40k['elapsed_wall_s']}s", flush=True)

    # 5. Also count which orders in [1, 40000] belong to raw_exc (vs exact_tail_225k)
    cert225 = json.loads(CERT_225K.read_text())
    tail225 = {tuple(map(int, k.split(","))): Fraction(v["value"]) for k, v in cert225["exact_tail_225k"].items()}
    spf = list(range(40001))
    for i in range(2, isqrt(40000) + 1):
        if spf[i] == i:
            for j in range(i * i, 40001, i):
                if spf[j] == j:
                    spf[j] = i

    raw_exc_le35k = 0
    raw_exc_35k_40k = 0
    for e in range(1, 40001):
        g = gcd(e, 144)
        m = e
        while m % 2 == 0:
            m //= 2
        while m % 3 == 0:
            m //= 3
        b = 0 if m == 1 else (1 if g == 1 else 2)
        env = tail225.get((b, g))
        if env is None:
            is_exc = True
        else:
            num, den = 1, e
            while m > 1:
                q = spf[m]
                a = fb.fl.get(q)
                if a is None:
                    num *= q * q
                    den *= q * q - 1
                else:
                    num *= a.numerator
                    den *= a.denominator
                while m % q == 0:
                    m //= q
            is_exc = (num * env.denominator > den * env.numerator)
        if is_exc:
            if e <= 35000:
                raw_exc_le35k += 1
            else:
                raw_exc_35k_40k += 1

    total_checked = res_le35k["checked"] + res_35k_40k["checked"]
    total_passed = res_le35k["passed"] + res_35k_40k["passed"]
    total_failed = res_le35k["failed"] + res_35k_40k["failed"]
    missing_primes = 0 if (res_le35k["status"] == "PASS" and res_35k_40k["status"] == "PASS") else None

    overall_status = (
        "PASS"
        if (
            len(prime_failures) == 0
            and len(overlap) == 0
            and res_le35k["status"] == "PASS"
            and res_35k_40k["status"] == "PASS"
        )
        else "FAIL"
    )

    report = {
        "task": "Wave 19A-06 (Cube e <= 40,000 Complete Independent GMP Cofactor Audit)",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "overall_status": overall_status,
        "summary": {
            "checked": total_checked,
            "passed": total_passed,
            "failed": total_failed,
            "missing_primes": missing_primes,
            "prime_checks_total": len(combined),
            "prime_checks_passed": len(combined) - len(prime_failures),
            "prime_checks_failed": len(prime_failures),
            "overlap_le35k_vs_35k_40k": len(overlap),
            "raw_exc_orders_le35k_count": raw_exc_le35k,
            "raw_exc_orders_35k_40k_count": raw_exc_35k_40k,
            "raw_exc_orders_le40k_total": raw_exc_le35k + raw_exc_35k_40k,
            "total_elapsed_wall_s": round(time.time() - t_total, 3),
        },
        "certifier_handling_le40k": {
            "pool_file": str(POOL_PATH),
            "pool_sha256": pool_sha,
            "pool_entry_count": len(pool_pairs),
            "pool_unique_primes": len(pool_dict),
            "pool_min_order": min(pool_dict.values()),
            "pool_max_order": max(pool_dict.values()),
            "pool_orders_in_35001_40000": sum(1 for e in pool_dict.values() if 35001 <= e <= 40000),
            "fb_known_extra_source": "frontier_base.py:more(EEXT=40000) for e in [35001, 40000]",
            "fb_known_extra_sha256": known_extra_sha,
            "fb_known_extra_unique_primes": len(known_extra),
            "fb_known_extra_min_order": min(known_extra.values()),
            "fb_known_extra_max_order": max(known_extra.values()),
            "certify_p37_union": "{**fb.rows, **fb.known_extra, **extra_all} (certify_cube_p37_192orbits.py:339)",
            "exact_tail_start": 225001,
            "exact_tail_covers_35k_40k": False,
            "note": (
                "order35000_pool.txt stops at e=34,996 (5,713 primes). The (35,000, 40,000] band "
                "is NOT missing from the Cube certifier: frontier_base.py dynamically computes "
                "fb.known_extra (730 distinct primes, sha256=a98e845d...) across all 5,000 orders "
                "35,001 <= e <= 40,000 and merges {**fb.rows, **fb.known_extra, **extra_all} before "
                "building K_37-reduced profiles. exact_tail only covers e > 225,000."
            ),
        },
        "prime_verification": {
            "total_primes": len(combined),
            "passed": len(combined) - len(prime_failures),
            "failed": len(prime_failures),
            "failures_sample": prime_failures[:20],
            "primes_ge_2p32": ge_2p32,
            "primes_ge_2p64": ge_2p64,
            "max_prime_bits": max_p_bits,
            "max_prime_digits": len(str(max_p)),
            "method": "Exact trial division for p < 2^32; sympy.isprime (BPSW) for p >= 2^32; exact (p-1)%e==0, 2^e=3^e=1 mod p, and minimal order across all q|e.",
            "elapsed_wall_s": round(prim_elapsed, 3),
        },
        "gmp_cofactor_runs": {
            "orders_1_to_35000": res_le35k,
            "orders_35001_to_40000": res_35k_40k,
        },
        "checksums": {
            "w19a06_cube_le40k_audit_py": sha256_file(Path(__file__)),
            "cube_cofactor_le40k_cpp": sha256_file(CPP_SRC),
            "frontier_base_py": sha256_file(DEPS_MOD144 / "frontier_base.py"),
            "order35000_pool_txt": pool_sha,
            "certify_cube_p37_192orbits_py": sha256_file(CERTIFY_P37_PATH),
            "cube_cofactor_cpp_orig": sha256_file(CUBE_COFACTOR_ORIG),
            "cube_cofactor_fast_cpp": sha256_file(CUBE_COFACTOR_FAST),
            "w18a03_cofactor_audit_report_json": sha256_file(W18A03_REPORT),
            "cert_cube_p37_225k_unconditional_8841_json": sha256_file(CERT_8841),
            "cert_cube_universal_225k_complete_json": sha256_file(CERT_225K),
        },
    }

    OUT_REPORT.write_text(json.dumps(report, indent=2) + "\n")
    print(f"[DONE] overall_status={overall_status} report={OUT_REPORT} "
          f"total_wall={report['summary']['total_elapsed_wall_s']}s", flush=True)
    if overall_status != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
