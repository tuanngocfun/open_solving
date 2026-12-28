#!/usr/bin/env python3
"""Wave 78 Track 7: Independent Public S19 in95 Gap Batch Verification (GMP).

Scope:
- Strictly public W64 s19_in95_100.txt minus public W62 s19_in95_100.txt
  (85 periods in [10668000, 10813680]).
- Does NOT access, reconstruct, or publish any private W62 688-period queue.
- Reproduces published boundary L = 10,668,000 (qS = 5067787/5334000, qR = 0)
  and verifies the first N public gap periods (default 25) via full-power
  GMP GCD stripping and exact Fraction union charges < 1.
- Honors ERDOS_REPO_DIR, fail-closed, AST 0/0/0 (0 float, 0 assert, 0 ast.Div).
"""

import argparse
import ctypes
import functools
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

W64_S19_SHA256 = "89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d"
W62_S19_SHA256 = "668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8"
BOUNDARY_L = 10668000
BOUNDARY_EXPECTED_QS = Fraction(5067787, 5334000)
BOUNDARY_EXPECTED_QR = Fraction(0, 1)
DEFAULT_PRIME_CUTOFF = 22_000_000
DEFAULT_BATCH_COUNT = 25


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


class MPZ(ctypes.Structure):
    _fields_ = [
        ("alloc", ctypes.c_int),
        ("size", ctypes.c_int),
        ("limbs", ctypes.c_void_p),
    ]


def load_gmp():
    lib = ctypes.CDLL("libgmp.so.10")
    z_ptr = ctypes.POINTER(MPZ)

    def bind(name, argtypes, restype=None):
        fn = getattr(lib, "__gmpz_" + name)
        fn.argtypes = argtypes
        fn.restype = restype
        return fn

    return (
        bind("init", [z_ptr]),
        bind("clear", [z_ptr]),
        bind("ui_pow_ui", [z_ptr, ctypes.c_ulong, ctypes.c_ulong]),
        bind("sub_ui", [z_ptr, z_ptr, ctypes.c_ulong]),
        bind("gcd", [z_ptr, z_ptr, z_ptr]),
        bind("sizeinbase", [z_ptr, ctypes.c_int], ctypes.c_size_t),
        bind("get_str", [ctypes.c_void_p, ctypes.c_int, z_ptr], ctypes.c_void_p),
    )


def gmp_full_gcd(gmp_fns, L):
    ini, clr, power, sub, gg, sz, gs = gmp_fns
    x, y, z = MPZ(), MPZ(), MPZ()
    for v in (x, y, z):
        ini(ctypes.byref(v))
    try:
        power(ctypes.byref(x), 2, L)
        power(ctypes.byref(y), 3, L)
        sub(ctypes.byref(x), ctypes.byref(x), 1)
        sub(ctypes.byref(y), ctypes.byref(y), 1)
        gg(ctypes.byref(z), ctypes.byref(x), ctypes.byref(y))
        buf = ctypes.create_string_buffer(sz(ctypes.byref(z), 16) + 3)
        gs(ctypes.byref(buf), 16, ctypes.byref(z))
        return int(buf.value, 16)
    finally:
        for v in (x, y, z):
            clr(ctypes.byref(v))


def build_sieve(limit):
    s = bytearray(b"\x01") * (limit + 1)
    s[0] = 0
    s[1] = 0
    for d in range(2, math.isqrt(limit) + 1):
        if s[d]:
            start = d * d
            s[start::d] = b"\x00" * ((limit - start) // d + 1)
    return s


@functools.lru_cache(None)
def prime_factors(n):
    out = []
    r = n
    lim = math.isqrt(r)
    p = 2
    while p <= lim:
        if r % p == 0:
            out.append(p)
            while r % p == 0:
                r //= p
            lim = math.isqrt(r)
        p = 3 if p == 2 else p + 2
    if r > 1:
        out.append(r)
    return tuple(out)


def divisors(n):
    lo = []
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            lo.append(d)
    hi = [n // d for d in reversed(lo) if d * d != n]
    return lo + hi


def strip_factor(h, f):
    while True:
        d = math.gcd(h, f)
        if d <= 1:
            return h
        h //= d


def verify_period(L, gmp_fns, sieve, prime_cutoff):
    G = gmp_full_gcd(gmp_fns, L)
    need(G > 0, f"L={L}: non-positive full GCD")
    ds = divisors(L)
    subg = {}
    for d in ds:
        subg[d] = math.gcd(G, pow(2, d, G) - 1, pow(3, d, G) - 1)

    q_s = Fraction(0, 1)
    q_r = Fraction(0, 1)
    nz_res_bins = 0
    total_cap = 0
    known_primes = set()

    for e in ds:
        h = subg[e]
        if h <= 1:
            continue
        fs = prime_factors(e)
        for d in fs:
            h = strip_factor(h, subg[e // d])
            if h <= 1:
                break
        if h <= 1:
            continue

        step = math.lcm(e, 2)
        upper = prime_cutoff if h > prime_cutoff else h
        ps = []
        p = step + 1
        while p <= upper and h > 1:
            if p > 3 and sieve[p] and h % p == 0:
                # Independent exact simultaneous-order cross-check
                need(
                    pow(2, e, p) == 1 and pow(3, e, p) == 1,
                    f"L={L} e={e} p={p}: failed e-order test",
                )
                for d in fs:
                    need(
                        not (pow(2, e // d, p) == 1 and pow(3, e // d, p) == 1),
                        f"L={L} e={e} p={p}: divides smaller order {e // d}",
                    )
                ps.append(p)
                h = strip_factor(h, p)
                upper = prime_cutoff if h > prime_cutoff else h
            p += step

        if ps:
            for p_found in ps:
                need(
                    p_found not in known_primes,
                    f"L={L} e={e} p={p_found}: duplicate prime order bin",
                )
                known_primes.add(p_found)
            q_s += Fraction(len(ps), e)

        if h > 1:
            # Conservative progression residual cap for unknown primes > prime_cutoff
            cap = 0
            p0 = step * ((prime_cutoff - 1) // step + 1) + 1
            h_rem = h
            while h_rem >= p0:
                h_rem //= p0
                cap += 1
                p0 += step
            need(cap > 0, f"L={L} e={e}: nontrivial residual below progression bound")
            nz_res_bins += 1
            total_cap += cap
            q_r += Fraction(cap, e)

    # Cross-check global GCD stripping independently when there are no residual bins
    if nz_res_bins == 0:
        H = G
        for p_found in sorted(known_primes):
            need(H % p_found == 0, f"L={L}: known prime {p_found} does not divide G")
            H = strip_factor(H, p_found)
        need(H == 1, f"L={L}: global GCD not stripped to 1 with zero residual bins")

    q_tot = q_s + q_r
    margin = Fraction(1, 1) - q_tot
    need(q_tot < Fraction(1, 1), f"L={L}: union charge {q_tot} is not < 1")

    return {
        "L": L,
        "G_bits": G.bit_length(),
        "divisor_bins": len(ds),
        "known_primes": len(known_primes),
        "nonzero_residual_bins": nz_res_bins,
        "residual_cap_total": total_cap,
        "qS": str(q_s),
        "qR": str(q_r),
        "qTot": str(q_tot),
        "margin": str(margin),
        "closed": True,
        "qTot_frac": q_tot,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Wave 78 T07 public S19 in95 gap GMP batch verifier"
    )
    parser.add_argument("--count", type=int, default=DEFAULT_BATCH_COUNT)
    parser.add_argument("--prime-cutoff", type=int, default=DEFAULT_PRIME_CUTOFF)
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    need(args.count >= 1, "count must be >= 1")
    need(args.prime_cutoff >= 1000, "prime_cutoff must be >= 1000")

    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))
    need(repo_dir.is_dir(), f"ERDOS_REPO_DIR does not exist: {repo_dir}")

    notes_dir = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes"
    )
    w64_path = notes_dir.joinpath(
        "wave67", "provenance-w64", "selected", "wave_64", "w64_s3",
        "replay_inputs", "s19_in95_100.txt",
    )
    w62_path = notes_dir.joinpath(
        "wave67", "provenance-w64", "selected", "wave_62", "w62_s5_dir2_s19",
        "s19_in95_100.txt",
    )
    need(w64_path.is_file(), f"missing public W64 file: {w64_path}")
    need(w62_path.is_file(), f"missing public W62 file: {w62_path}")

    w64_raw = w64_path.read_bytes()
    w62_raw = w62_path.read_bytes()
    w64_sha = hashlib.sha256(w64_raw).hexdigest()
    w62_sha = hashlib.sha256(w62_raw).hexdigest()
    need(w64_sha == W64_S19_SHA256, f"W64 SHA mismatch: {w64_sha}")
    need(w62_sha == W62_S19_SHA256, f"W62 SHA mismatch: {w62_sha}")

    w64_keys = sorted(set(int(tok) for tok in w64_raw.decode("utf-8").split()))
    w62_keys = sorted(set(int(tok) for tok in w62_raw.decode("utf-8").split()))
    gap_keys = sorted(set(w64_keys) - set(w62_keys))
    extra_w62 = sorted(set(w62_keys) - set(w64_keys))

    need(len(w64_keys) == 191, f"expected 191 W64 keys, got {len(w64_keys)}")
    need(len(w62_keys) == 106, f"expected 106 W62 keys, got {len(w62_keys)}")
    need(len(gap_keys) == 85, f"expected 85 gap keys, got {len(gap_keys)}")
    need(len(extra_w62) == 0, f"expected 0 extra W62 keys, got {len(extra_w62)}")
    need(gap_keys[0] == BOUNDARY_L, f"expected first gap L={BOUNDARY_L}, got {gap_keys[0]}")
    need(gap_keys[-1] == 10813680, f"expected last gap L=10813680, got {gap_keys[-1]}")
    need(args.count <= len(gap_keys), f"count {args.count} exceeds gap size {len(gap_keys)}")

    target_batch = gap_keys[: args.count]
    gmp_fns = load_gmp()
    sieve = build_sieve(args.prime_cutoff)

    records = []
    worst_qtot = Fraction(-1, 1)
    worst_L = -1
    total_divisor_bins = 0
    total_known_primes = 0
    total_nonzero_res_bins = 0
    total_res_cap = 0

    for L in target_batch:
        rec = verify_period(L, gmp_fns, sieve, args.prime_cutoff)
        qf = rec.pop("qTot_frac")
        if qf > worst_qtot:
            worst_qtot = qf
            worst_L = L
        total_divisor_bins += rec["divisor_bins"]
        total_known_primes += rec["known_primes"]
        total_nonzero_res_bins += rec["nonzero_residual_bins"]
        total_res_cap += rec["residual_cap_total"]
        records.append(rec)

    b0 = records[0]
    boundary_ok = (
        b0["L"] == BOUNDARY_L
        and b0["qS"] == str(BOUNDARY_EXPECTED_QS)
        and b0["qR"] == str(BOUNDARY_EXPECTED_QR)
        and b0["G_bits"] == 957
        and b0["divisor_bins"] == 192
        and b0["known_primes"] == 76
    )
    need(boundary_ok, f"boundary L={BOUNDARY_L} mismatch: {b0}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000

    out = {
        "track": "T07",
        "status": "PASS",
        "issue_3": "OPEN",
        "private_w62_688_accessed": False,
        "skipped": [],
        "errors": [],
        "checks": {
            "public_w64_pin_verified": True,
            "public_w62_pin_verified": True,
            "public_gap_85_confirmed": True,
            "boundary_10668000_reproduced": boundary_ok,
            "all_batch_periods_closed_lt_1": True,
            "global_gcd_full_strip_verified_when_zero_residual": True,
        },
        "repo_dir": str(repo_dir),
        "prime_cutoff": args.prime_cutoff,
        "public_gap_total": len(gap_keys),
        "public_gap_range": [gap_keys[0], gap_keys[-1]],
        "batch_verified_count": len(records),
        "batch_remaining_unverified_count": len(gap_keys) - len(records),
        "batch_range": [target_batch[0], target_batch[-1]],
        "boundary_10668000": b0,
        "batch_summary": {
            "worst_L": worst_L,
            "worst_qTot": str(worst_qtot),
            "worst_margin": str(Fraction(1, 1) - worst_qtot),
            "total_divisor_bins": total_divisor_bins,
            "total_known_primes": total_known_primes,
            "total_nonzero_residual_bins": total_nonzero_res_bins,
            "total_residual_cap": total_res_cap,
        },
        "periods": records,
        "elapsed_ms": elapsed_ms,
    }
    sys.stdout.write(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
