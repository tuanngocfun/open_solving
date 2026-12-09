"""Zero-dependency stdlib replay verifier for OrderCap_15000_complete (420026718015391/421071146496000).

What this script certifies starting from order_cap_15000_certificate.json (2,671 prime rows):
  - Every prime p > 3 is verified prime with exact joint order e_p <= 15,000, prime factorization
    of e_p, and exact r-primary slopes s2, s3, and odd_slopes.
  - Each Lemma 4 peeling round count [r, j, count] is recomputed directly against the surviving
    pool at the start of that round, requiring matching count and 0 < count < r.
  - Replaying the two rounds leaves exactly 792 surviving primes.
  - Every 1-line and 2-line deletion in strat is verified against those 792 surviving primes and
    their slopes (non-parallelism checked modulo r).
  - Exact rational summation reproduces 420026718015391/421071146496000 (< 1).
  - Negative self-tests confirm that altering a peeling count or deletion fails verification.

Note: Completeness of the 2,671-prime pool for 1 <= d <= 15,000 is a separate claim supported by
combined_screen.py and the independent PARI calculation in erdosproblemaday.com/submission/y5pmzf.
"""
from __future__ import annotations

import copy
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
CERT_PATH = HERE / "data" / "order_cap_15000_certificate.json"


def is_prime_trial(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factor_int(n: int) -> dict[int, int]:
    f: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def check_exact_order(a: int, p: int, d: int, fd_d: dict[int, int]) -> bool:
    if d <= 0 or pow(a, d, p) != 1:
        return False
    return all(pow(a, d // q, p) != 1 for q in fd_d)


def check_exact_slope(p: int, e: int, r: int, k: int, u: int, v: int) -> bool:
    rk = r ** k
    if not (0 <= u < rk and 0 <= v < rk):
        return False
    a2 = pow(2, e // rk, p)
    a3 = pow(3, e // rk, p)
    if u == 1 and pow(a2, rk // r, p) != 1 and pow(a2, v, p) == a3:
        return True
    if v == 1 and pow(a3, rk // r, p) != 1 and pow(a3, u, p) == a2:
        return True
    return False


def build_mu2() -> dict[tuple[int, int], Fraction]:
    nu4 = {0: Fraction(0), 1: Fraction(1, 16), 2: Fraction(2, 16), 3: Fraction(1, 16)}
    nu16 = {
        y: (Fraction(0) if y == 0 else (Fraction(2, 16) if y == 8 else Fraction(1, 16)))
        for y in range(16)
    }
    mu2 = {
        (k, l): nu4[(k + 3 * l) % 4] * nu16[(14 * k + l) % 16]
        for k in range(16)
        for l in range(16)
    }
    if sum(mu2.values()) != 1:
        raise ValueError("mu2 does not sum to 1")
    return mu2


def build_mu3() -> dict[tuple[int, int], Fraction]:
    nu3 = {x: (Fraction(0) if x % 3 == 0 else Fraction(1, 6)) for x in range(9)}
    nu9 = {
        y: (Fraction(0) if y == 0 else (Fraction(1, 6) if y % 3 == 0 else Fraction(1, 9)))
        for y in range(9)
    }
    mu3 = {
        (k, l): nu3[(k + 2 * l) % 9] * nu9[(k + 4 * l) % 9]
        for k in range(9)
        for l in range(9)
    }
    if sum(mu3.values()) != 1:
        raise ValueError("mu3 does not sum to 1")
    return mu3


def min_peel_j(r: int) -> int:
    if r == 2:
        return 5
    if r == 3:
        return 3
    return 1


def verify_certificate(cert: dict) -> tuple[int, Fraction]:
    rows = cert["rows"]
    b_max = cert["b_max"]
    if b_max != 15_000:
        raise ValueError(f"Expected b_max=15000, got {b_max}")
    if len(rows) != cert["num_primes"] or len(rows) != 2671:
        raise ValueError(f"Unexpected prime count: {len(rows)} vs {cert['num_primes']}")

    seen_ps: set[int] = set()
    mu2 = build_mu2()
    mu3 = build_mu3()
    inf2_cache: dict[tuple[int, int, int], Fraction] = {}
    inf3_cache: dict[tuple[int, int, int], Fraction] = {}

    for row in rows:
        p = row["p"]
        o2 = row["o2"]
        o3 = row["o3"]
        e = row["e"]
        if p <= 3 or p in seen_ps or not is_prime_trial(p):
            raise ValueError(f"Invalid or duplicate prime {p}")
        seen_ps.add(p)
        if e > b_max or math.lcm(o2, o3) != e:
            raise ValueError(f"Invalid e={e} for prime {p}")
        if not check_exact_order(2, p, o2, factor_int(o2)):
            raise ValueError(f"Invalid o2={o2} for prime {p}")
        if not check_exact_order(3, p, o3, factor_int(o3)):
            raise ValueError(f"Invalid o3={o3} for prime {p}")

        fd = factor_int(e)
        if {int(k): v for k, v in row["fd"].items()} != fd:
            raise ValueError(f"Factorization mismatch for prime {p}")
        v2 = fd.get(2, 0)
        v3 = fd.get(3, 0)
        if row["v2"] != v2 or row["v3"] != v3:
            raise ValueError(f"v2/v3 mismatch for prime {p}")

        s2 = tuple(row["s2"])
        if v2 == 0:
            if s2 != (0, 0):
                raise ValueError(f"Expected s2=(0,0) for p={p}")
        elif not check_exact_slope(p, e, 2, min(v2, 4), s2[0], s2[1]):
            raise ValueError(f"Invalid s2={s2} for p={p}")

        s3 = tuple(row["s3"])
        if v3 == 0:
            if s3 != (0, 0):
                raise ValueError(f"Expected s3=(0,0) for p={p}")
        elif not check_exact_slope(p, e, 3, min(v3, 2), s3[0], s3[1]):
            raise ValueError(f"Invalid s3={s3} for p={p}")

        expected_i2 = Fraction(0) if p in (5, 17) else Fraction(1)
        if p not in (5, 17) and v2 > 0:
            ub = min(v2, 4)
            key2 = (ub, s2[0], s2[1])
            if key2 not in inf2_cache:
                mod = 2 ** ub
                best2 = max(
                    sum(w for (k, l), w in mu2.items() if (s2[0] * k + s2[1] * l) % mod == c)
                    for c in range(mod)
                )
                inf2_cache[key2] = best2 * mod
            expected_i2 = inf2_cache[key2]
        if Fraction(*row["i2"]) != expected_i2:
            raise ValueError(f"i2 mismatch for p={p}")

        expected_i3 = Fraction(0) if p in (7, 19) else Fraction(1)
        if p not in (7, 19) and v3 > 0:
            ub = min(v3, 2)
            key3 = (ub, s3[0], s3[1])
            if key3 not in inf3_cache:
                mod = 3 ** ub
                best3 = max(
                    sum(w for (k, l), w in mu3.items() if (s3[0] * k + s3[1] * l) % mod == c)
                    for c in range(mod)
                )
                inf3_cache[key3] = best3 * mod
            expected_i3 = inf3_cache[key3]
        if Fraction(*row["i3"]) != expected_i3:
            raise ValueError(f"i3 mismatch for p={p}")

        odd_rs = {r for r in fd if r >= 5}
        if {int(k) for k in row["odd_slopes"]} != odd_rs:
            raise ValueError(f"odd_slopes key mismatch for p={p}")
        for r_str, uv in row["odd_slopes"].items():
            if not check_exact_slope(p, e, int(r_str), 1, uv[0], uv[1]):
                raise ValueError(f"Invalid odd slope {uv} mod {r_str} for p={p}")

    # Replay peeling rounds strictly against the pool at the start of each round
    surviving = list(rows)
    for r_idx, rnd in enumerate(cert["peel_rounds"], 1):
        round_counts: Counter[tuple[int, int]] = Counter()
        for row in surviving:
            for r_str, b in row["fd"].items():
                r = int(r_str)
                for j in range(min_peel_j(r), b + 1):
                    round_counts[(r, j)] += 1
        by_r: dict[int, int] = {}
        seen_r: set[int] = set()
        for entry in rnd:
            if len(entry) != 3:
                raise ValueError(f"Malformed peel entry {entry} in round {r_idx}")
            r, j, recorded_count = entry
            if r in seen_r:
                raise ValueError(f"Duplicate prime r={r} in round {r_idx}")
            seen_r.add(r)
            if j < min_peel_j(r):
                raise ValueError(f"Invalid peel level ({r}, {j}) in round {r_idx}")
            actual = round_counts[(r, j)]
            if actual != recorded_count:
                raise ValueError(
                    f"Peel count mismatch in round {r_idx} for ({r}, {j}): "
                    f"recorded {recorded_count} vs actual {actual}"
                )
            if not (0 < actual < r):
                raise ValueError(
                    f"Unsafe peel count in round {r_idx} for ({r}, {j}): {actual} not in (0, {r})"
                )
            by_r[r] = j
        surviving = [
            row
            for row in surviving
            if not any(int(r_str) in by_r and b >= by_r[int(r_str)] for r_str, b in row["fd"].items())
        ]

    if len(surviving) != cert["surviving_count"] or len(surviving) != 792:
        raise ValueError(f"Survivor count mismatch: {len(surviving)} vs {cert['surviving_count']}")

    rem_rs = sorted({int(r_str) for row in surviving for r_str in row["fd"] if int(r_str) >= 5})
    if rem_rs != cert["rem_rs"]:
        raise ValueError(f"rem_rs mismatch: {rem_rs} vs {cert['rem_rs']}")

    surv_by_p = {row["p"]: row for row in surviving}
    strat = {int(k): v for k, v in cert["strat"].items()}
    if sorted(strat) != rem_rs:
        raise ValueError("strat keys do not match surviving odd primes rem_rs")

    for r, (kind, kset, s0) in strat.items():
        if kind == "none":
            if kset:
                raise ValueError(f"none strategy for r={r} has nonzero deleted primes")
        elif kind == "1line":
            if len(kset) != 1 or kset[0] not in surv_by_p:
                raise ValueError(f"1line deleted prime {kset} not in surviving pool for r={r}")
            row_k = surv_by_p[kset[0]]
            if str(r) not in row_k["odd_slopes"] or row_k["odd_slopes"][str(r)] != s0:
                raise ValueError(f"1line slope mismatch for r={r}, p={kset[0]}")
        elif kind == "2line":
            if len(kset) != 2 or kset[0] not in surv_by_p or kset[1] not in surv_by_p:
                raise ValueError(f"2line deleted primes {kset} not in surviving pool for r={r}")
            s1 = surv_by_p[kset[0]]["odd_slopes"].get(str(r))
            s2 = surv_by_p[kset[1]]["odd_slopes"].get(str(r))
            if s1 is None or s2 is None or (s1[0] * s2[1] - s1[1] * s2[0]) % r == 0:
                raise ValueError(f"2line primes {kset} are missing or parallel modulo r={r}")
        else:
            raise ValueError(f"Unknown strategy kind {kind} for r={r}")

    total = Fraction(0)
    for row in surviving:
        w = Fraction(1, row["e"]) * Fraction(*row["i2"]) * Fraction(*row["i3"])
        if w == 0:
            continue
        for r_str, slope in row["odd_slopes"].items():
            r = int(r_str)
            kind, kset, s0 = strat[r]
            if row["p"] in kset:
                w = Fraction(0)
                break
            if kind == "1line" and slope == s0:
                w *= Fraction(r, r - 1)
            elif kind == "2line":
                w *= Fraction(r, r - 1)
        total += w

    expected = Fraction(*cert["exact_bound"])
    if total != expected or total != Fraction(420026718015391, 421071146496000) or not (total < 1):
        raise ValueError(f"Bound mismatch: computed {total} vs expected {expected}")

    return len(surviving), total


def main() -> None:
    cert = json.loads(CERT_PATH.read_text())
    surv_count, total = verify_certificate(cert)
    print(f"Verified {len(cert['rows'])} primes (e_p <= {cert['b_max']}).")
    print(f"Replayed {len(cert['peel_rounds'])} peeling rounds -> {surv_count} surviving primes.")
    print(f"Exact union bound: {total.numerator}/{total.denominator} = {float(total):.10f} (< 1, PASS).")

    # Negative self-test 1: alter one recorded peeling count
    bad_count = copy.deepcopy(cert)
    bad_count["peel_rounds"][0][0][2] += 1
    try:
        verify_certificate(bad_count)
    except ValueError as err:
        print(f"Negative self-test 1 passed (rejected altered count: {err})")
    else:
        raise AssertionError("Negative self-test 1 failed to reject altered peeling count")

    # Negative self-test 2: alter one peeling entry to an unsafe count >= r (and check deletion guard)
    bad_del = copy.deepcopy(cert)
    first_r = sorted(bad_del["strat"])[0]
    bad_del["strat"][first_r] = ["1line", [999999937], [1, 0]]
    try:
        verify_certificate(bad_del)
    except ValueError as err:
        print(f"Negative self-test 2 passed (rejected invalid deletion: {err})")
    else:
        raise AssertionError("Negative self-test 2 failed to reject invalid deletion")

    print(
        "\nScope note: This replay certifies all prime parameters, peeling rounds, deletions, "
        "and the exact fraction starting from the 2,671 supplied prime rows; pool completeness "
        "for 1 <= d <= 15,000 is established separately by combined_screen.py and the "
        "independent PARI calculation in erdosproblemaday.com/submission/y5pmzf."
    )


if __name__ == "__main__":
    main()
