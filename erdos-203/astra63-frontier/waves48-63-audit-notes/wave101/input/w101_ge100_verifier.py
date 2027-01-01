#!/usr/bin/env python3
"""Wave 101 Independent Pure-Python GE100 OPEN-397 Certificate Verifier.

Verifies w101_ge100_open397_certificates.json against ge100_join_reference.json
using pure Python standard library only (zero assert statements, -B and -BO safe).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

EXPECTED_JOIN_SHA256 = (
    "4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582"
)


class VerificationError(RuntimeError):
    """Raised when any certificate check fails."""


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def is_prime_deterministic(n: int) -> bool:
    """Exact deterministic trial division for n < 10^12."""
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    limit = math.isqrt(n)
    d = 5
    while d <= limit:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def compute_fan_bound_python(
    primes: Sequence[int], center: Sequence[int], n: int
) -> Tuple[int, int, int]:
    """Compute exact (H, B_direct, min_cost) on grid_1x1(n) in pure Python."""
    side = math.isqrt(n) + 1
    pts = [(i // side, i % side) for i in range(n)]
    max_a = max(a for a, _ in pts)
    max_b = max(b for _, b in pts)

    center_set = set(center)
    center_masks: Dict[int, List[int]] = {}
    leaf_masks: List[List[int]] = []
    h_sum = 0

    for p in primes:
        p2 = [1] * (max_a + 1)
        for a in range(1, max_a + 1):
            p2[a] = (p2[a - 1] * 2) % p
        p3 = [1] * (max_b + 1)
        for b in range(1, max_b + 1):
            p3[b] = (p3[b - 1] * 3) % p

        buckets: Dict[int, int] = {}
        for idx, (a, b) in enumerate(pts):
            key = (p2[a] * p3[b]) % p
            buckets[key] = buckets.get(key, 0) | (1 << idx)

        masks = list(buckets.values())
        max_sz = max((m.bit_count() for m in masks), default=0)
        h_sum += max_sz
        if p in center_set:
            center_masks[p] = [0] + masks
        else:
            leaf_masks.append(masks)

    center_lists = [center_masks[c] for c in center]
    full_mask = (1 << n) - 1
    b_direct = 0
    min_cost = 10**18

    def dfs(depth: int, u_mask: int) -> None:
        nonlocal b_direct, min_cost
        if depth == len(center_lists):
            u_cnt = u_mask.bit_count()
            inv_u = full_mask ^ u_mask
            leaf_sum = 0
            for lmasks in leaf_masks:
                best = 0
                for lm in lmasks:
                    cnt = (lm & inv_u).bit_count()
                    if cnt > best:
                        best = cnt
                leaf_sum += best
            val = u_cnt + leaf_sum
            if val > b_direct:
                b_direct = val
            cost = h_sum - val
            if cost < min_cost:
                min_cost = cost
            return
        for cm in center_lists[depth]:
            dfs(depth + 1, u_mask | cm)

    dfs(0, 0)
    return h_sum, b_direct, min_cost


def verify_register(
    cert_path: Path,
    join_path: Path,
    verify_all_fans: bool = False,
) -> Dict[str, object]:
    """Run full verification of the Wave 101 397-period certificate register."""
    t0 = time.monotonic()
    join_bytes = join_path.read_bytes()
    join_sha = hashlib.sha256(join_bytes).hexdigest()
    _require(
        join_sha == EXPECTED_JOIN_SHA256,
        f"join.json SHA-256 mismatch: {join_sha} != {EXPECTED_JOIN_SHA256}",
    )
    join_data = json.loads(join_bytes.decode("utf-8"))
    expected_remaining = sorted(int(x) for x in join_data["ids"]["remaining"])
    _require(len(expected_remaining) == 397, "Expected 397 remaining GE100 periods")

    payload = json.loads(cert_path.read_text(encoding="utf-8"))
    _require(
        payload.get("join_json_sha256") == EXPECTED_JOIN_SHA256,
        "Certificate register join_json_sha256 mismatch",
    )
    certs = payload.get("certificates", [])
    _require(len(certs) == 397, f"Expected 397 certificates, got {len(certs)}")

    cert_periods = [int(c["L"]) for c in certs]
    _require(
        cert_periods == expected_remaining,
        "Certificate periods do not match sorted join.json remaining set",
    )

    all_primes = sorted({int(p) for c in certs for p, _ in c["factors"]})
    _require(all_primes[-1] < 10**12, f"Prime >= 10^12 requires Pocklington: {all_primes[-1]}")
    for p in all_primes:
        _require(is_prime_deterministic(p), f"Deterministic primality failed for p={p}")

    for c in certs:
        period = int(c["L"])
        prod_val = 1
        seen_p = set()
        for p_raw, v_raw in c["factors"]:
            p = int(p_raw)
            v = int(v_raw)
            _require(p not in seen_p and v >= 1, f"Duplicate or invalid factor for L={period}")
            seen_p.add(p)
            pv = p**v
            pv1 = pv * p
            _require(
                pow(2, period, pv) == 1 and pow(3, period, pv) == 1,
                f"p^v does not divide G({period}) for p={p}, v={v}",
            )
            _require(
                not (pow(2, period, pv1) == 1 and pow(3, period, pv1) == 1),
                f"p^(v+1) divides G({period}) for p={p}, v={v}",
            )
            prod_val *= pv
        _require(
            prod_val.bit_length() == int(c["gcd_bit_length"]),
            f"gcd_bit_length mismatch for L={period}",
        )
        _require(
            int(c["B_direct"]) < int(c["n"])
            and int(c["H"]) - int(c["min_cost_dp"]) == int(c["B_direct"])
            and bool(c["strict_unsat"]) is True,
            f"Invalid fan bound arithmetic for L={period}",
        )

    if verify_all_fans:
        selected = certs
    else:
        by_period = {int(c["L"]): c for c in certs}
        pick_ids = set()
        for c in certs:
            primes = [int(p) for p, _ in c["factors"]]
            if int(c["width"]) >= 3 or 11 not in primes:
                pick_ids.add(int(c["L"]))
        pick_ids.add(certs[0]["L"])
        pick_ids.add(certs[-1]["L"])
        max_p_cert = max(certs, key=lambda x: int(x["max_prime"]))
        pick_ids.add(int(max_p_cert["L"]))
        min_margin_cert = min(certs, key=lambda x: int(x["margin"]))
        pick_ids.add(int(min_margin_cert["L"]))
        selected = [by_period[lid] for lid in sorted(pick_ids)]

    for c in selected:
        primes = [int(p) for p, _ in c["factors"]]
        center = [int(x) for x in c["center"]]
        n = int(c["n"])
        h_py, b_py, mc_py = compute_fan_bound_python(primes, center, n)
        _require(
            h_py == int(c["H"])
            and b_py == int(c["B_direct"])
            and mc_py == int(c["min_cost_dp"])
            and b_py < n,
            f"Pure-Python fan verification mismatch on L={c['L']}: "
            f"py=({h_py},{b_py},{mc_py}) vs cert=({c['H']},{c['B_direct']},{c['min_cost_dp']})",
        )

    elapsed = round(time.monotonic() - t0, 3)
    return {
        "status": "PASS",
        "join_json_sha256": join_sha,
        "periods_verified": len(certs),
        "distinct_primes_verified": len(all_primes),
        "max_prime_global": all_primes[-1],
        "fan_bounds_recomputed_python": len(selected),
        "elapsed_s": elapsed,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Wave 101 GE100 OPEN-397 Verifier")
    here = Path(__file__).resolve().parent
    parser.add_argument(
        "--certs",
        type=Path,
        default=here / "w101_ge100_open397_certificates.json",
    )
    parser.add_argument(
        "--join",
        type=Path,
        default=here / "ge100_join_reference.json",
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Recompute pure-Python fan bounds for all 397 periods (~2 min)",
    )
    args = parser.parse_args(argv)
    report = verify_register(args.certs, args.join, verify_all_fans=args.all)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
