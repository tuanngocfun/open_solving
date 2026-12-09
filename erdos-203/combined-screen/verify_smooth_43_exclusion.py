"""Zero-dependency stdlib verifier for the complete Smooth_43_le100000 pure-cover exclusion.

What this script certifies starting from smooth_43_certificate.json (2,156 prime rows):
  1. Every prime p > 3 is verified prime with exact orders o2, o3, 43-smooth joint order
     e_p = lcm(o2, o3) <= 100,000, factorization, mu2/mu3 inflations, and r-primary slopes
     (including mod-43 directions recomputed directly from 2^{e_p/43}, 3^{e_p/43} mod p).
  2. Replaying Lemma 4 peeling on Smooth_41 (1,964 -> 1,855) and Smooth_43 (2,156 -> 2,040)
     confirms identical r <= 41 peeling levels, with only 7 extra 43-divisible primes peeled:
     - 1 prime (p=90989, e=90,988) raising Round-1 (23, 2) count from 20 to 21 < 23;
     - 6 primes with 43^2 | e_p (smallest e=22,188) peeled in Round 1 at (43, 2) (count 6 < 43).
  3. On the 2,040-prime core (1,855 old + 185 new v_43 = 1 survivors) under ONE common
     complementary measure mu_other (from Smooth_41's strategy):
     - Full-survivor {2,3}|{5..41} overlap proves escaping complementary mass E >= E_min
       = 1530065992539070604047 / 118020076416648806400000 (~0.0129644552).
     - None of the 185 surviving 43-divisible primes is deleted or hits a Smooth_41 peel
       threshold; their capped Markov average over escaping fibers is strictly bounded by
       78759170127806510076987 / 1530065992539070604047 (~51.4743615712, 21 terms capped at 1).
     - The 185 primes occupy 43 of 44 directions mod 43 (normalized pair (1, 40) absent,
       max parallel multiplicity 13 < 43), so Blokhuis's theorem on PG(2, 43)* forces at
       least 3*(43+1)/2 - 1 = 65 active 43-primes on every escaping fiber -> CONTRADICTION!
  4. Negative self-tests reject a tampered peeling count and a synthetic (1, 40) slope.

Scope: Pool completeness across all 43-smooth orders 1 <= d <= 100,000 is established by
combined_screen.py; this stdlib verifier certifies every theorem/certificate step from the
supplied 2,156 prime rows (no gmpy2 or sympy required).
"""
from __future__ import annotations

import copy
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CERT_PATH = HERE / "smooth_43_certificate.json"

SMOOTH_43_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
MR_BASES_DET = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime_det(n: int) -> bool:
    """Deterministic primality check for n < 3.317 * 10^24 via trial division + Miller-Rabin."""
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
    if n < 41 * 41:
        return True
    assert n < 3_317_044_064_679_887_385_961_981, f"Prime {n} exceeds deterministic MR bound"
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES_DET:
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


def factor_int(n: int) -> dict[int, int]:
    """Factor positive integer n by trial division."""
    f: dict[int, int] = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            c = 0
            while n % d == 0:
                n //= d
                c += 1
            f[d] = c
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def check_exact_order(a: int, p: int, d: int, fd_d: dict[int, int]) -> bool:
    if d <= 0 or pow(a, d, p) != 1:
        return False
    return all(pow(a, d // q, p) != 1 for q in fd_d)


def extract_slope(p: int, e: int, r: int, k: int) -> tuple[int, int]:
    rk = r ** k
    a2 = pow(2, e // rk, p)
    a3 = pow(3, e // rk, p)
    if pow(a2, rk // r, p) != 1:
        cur = 1
        for v in range(rk):
            if cur == a3:
                return (1, v)
            cur = (cur * a2) % p
    else:
        assert pow(a3, rk // r, p) != 1
        cur = 1
        for u in range(rk):
            if cur == a2:
                return (u, 1)
            cur = (cur * a3) % p
    raise ValueError(f"Failed slope extraction for p={p}, e={e}, r={r}, k={k}")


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
    assert sum(mu2.values()) == 1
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
    assert sum(mu3.values()) == 1
    return mu3


def min_peel_j(r: int) -> int:
    if r == 2:
        return 5
    if r == 3:
        return 3
    return 1


def replay_peeling(rows: list[dict], recorded_rounds: list[list[list[int]]]) -> list[dict]:
    """Replay recorded peeling rounds verifying start-of-round counts and safety (0 < c < r)."""
    surviving = list(rows)
    for r_idx, rnd in enumerate(recorded_rounds, 1):
        round_counts: Counter[tuple[int, int]] = Counter()
        for row in surviving:
            for r_str, b in row["fd"].items():
                r = int(r_str)
                for j in range(min_peel_j(r), b + 1):
                    round_counts[(r, j)] += 1
        by_r: dict[int, int] = {}
        seen_r: set[int] = set()
        for r, j, recorded_cnt in rnd:
            if r in seen_r or j < min_peel_j(r):
                raise ValueError(f"Invalid peel entry ({r}, {j}) in round {r_idx}")
            seen_r.add(r)
            actual = round_counts[(r, j)]
            if actual != recorded_cnt:
                raise ValueError(
                    f"Peel count mismatch in round {r_idx} for ({r}, {j}): recorded {recorded_cnt} vs actual {actual}"
                )
            if not (0 < actual < r):
                raise ValueError(f"Unsafe peel count in round {r_idx} for ({r}, {j}): {actual} vs {r}")
            by_r[r] = j
        surviving = [
            row
            for row in surviving
            if not any(int(rs) in by_r and b >= by_r[int(rs)] for rs, b in row["fd"].items())
        ]
    return surviving


def mu_other_weight(
    row: dict,
    strat41: dict[int, tuple[str, list[int], tuple[int, int] | None]],
    rem41: set[int],
    strip_43: bool = False,
) -> Fraction:
    """Complementary weight under Smooth_41's fixed strategy mu_other."""
    denom_e = row["e"] // (43 ** row["fd"].get("43", 0)) if strip_43 else row["e"]
    w = Fraction(1, denom_e) * Fraction(*row["i2"]) * Fraction(*row["i3"])
    if w == 0:
        return Fraction(0)
    for r_str, sl in row["odd_slopes"].items():
        r = int(r_str)
        if r == 43 or r not in rem41:
            continue
        kind, kset, s0 = strat41[r]
        if row["p"] in kset:
            return Fraction(0)
        if kind == "1line" and tuple(sl) == s0:
            w *= Fraction(r, r - 1)
        elif kind == "2line":
            w *= Fraction(r, r - 1)
    return w


def verify_certificate(cert: dict) -> dict:
    """Verify every step of the Smooth_43_le100000 pure-cover exclusion."""
    rows43 = cert["rows"]
    if len(rows43) != 2156:
        raise ValueError(f"Expected 2,156 rows, got {len(rows43)}")

    mu2 = build_mu2()
    mu3 = build_mu3()
    inf2_cache: dict[tuple[int, int, int], Fraction] = {}
    inf3_cache: dict[tuple[int, int, int], Fraction] = {}
    seen_ps: set[int] = set()

    for row in rows43:
        p = row["p"]
        o2, o3, e = row["o2"], row["o3"], row["e"]
        if p <= 3 or p in seen_ps or not is_prime_det(p):
            raise ValueError(f"Invalid or duplicate prime {p}")
        seen_ps.add(p)
        if e > 100_000 or math.lcm(o2, o3) != e:
            raise ValueError(f"Invalid e={e} for prime {p}")
        fd = factor_int(e)
        if not set(fd).issubset(SMOOTH_43_PRIMES):
            raise ValueError(f"Order {e} for p={p} is not 43-smooth")
        if {int(k): v for k, v in row["fd"].items()} != fd:
            raise ValueError(f"Factorization mismatch for p={p}")
        if not check_exact_order(2, p, o2, factor_int(o2)) or not check_exact_order(3, p, o3, factor_int(o3)):
            raise ValueError(f"Invalid o2/o3 for p={p}")

        v2, v3 = fd.get(2, 0), fd.get(3, 0)
        s2 = extract_slope(p, e, 2, min(v2, 4)) if v2 > 0 else (0, 0)
        s3 = extract_slope(p, e, 3, min(v3, 2)) if v3 > 0 else (0, 0)
        if list(s2) != row["s2"] or list(s3) != row["s3"]:
            raise ValueError(f"s2/s3 slope mismatch for p={p}")

        if p in (5, 17):
            i2 = Fraction(0)
        elif v2 == 0:
            i2 = Fraction(1)
        else:
            ub = min(v2, 4)
            key2 = (ub, s2[0], s2[1])
            if key2 not in inf2_cache:
                mod = 2 ** ub
                inf2_cache[key2] = max(
                    sum(w for (k, l), w in mu2.items() if (s2[0] * k + s2[1] * l) % mod == c)
                    for c in range(mod)
                ) * mod
            i2 = inf2_cache[key2]

        if p in (7, 19):
            i3 = Fraction(0)
        elif v3 == 0:
            i3 = Fraction(1)
        else:
            ub = min(v3, 2)
            key3 = (ub, s3[0], s3[1])
            if key3 not in inf3_cache:
                mod = 3 ** ub
                inf3_cache[key3] = max(
                    sum(w for (k, l), w in mu3.items() if (s3[0] * k + s3[1] * l) % mod == c)
                    for c in range(mod)
                ) * mod
            i3 = inf3_cache[key3]

        if Fraction(*row["i2"]) != i2 or Fraction(*row["i3"]) != i3:
            raise ValueError(f"i2/i3 inflation mismatch for p={p}")

        odd_rs = sorted(r for r in fd if r >= 5)
        if sorted(int(k) for k in row["odd_slopes"]) != odd_rs:
            raise ValueError(f"odd_slopes key mismatch for p={p}")
        for r in odd_rs:
            if list(extract_slope(p, e, r, 1)) != row["odd_slopes"][str(r)]:
                raise ValueError(f"Odd slope mismatch mod {r} for p={p}")

    # Split 2,156 = 1,964 (41-smooth) + 192 (43-divisible) and replay peeling
    rows41 = [r for r in rows43 if "43" not in r["fd"]]
    rows_div43 = [r for r in rows43 if "43" in r["fd"]]
    if len(rows41) != 1964 or len(rows_div43) != 192:
        raise ValueError(f"Unexpected pool split: {len(rows41)} + {len(rows_div43)}")

    surv41 = replay_peeling(rows41, cert["smooth41_peel_rounds"])
    surv43 = replay_peeling(rows43, cert["smooth43_peel_rounds"])
    if len(surv41) != 1855 or len(surv43) != 2040:
        raise ValueError(f"Unexpected survivor counts: {len(surv41)}, {len(surv43)}")

    surv41_ps = {r["p"] for r in surv41}
    surv43_ps = {r["p"] for r in surv43}
    core_div43 = [r for r in surv43 if r["p"] not in surv41_ps]
    if surv41_ps - surv43_ps or len(core_div43) != 185:
        raise ValueError("2,040-prime core does not decompose cleanly into 1,855 + 185")
    if any(r["fd"].get("43") != 1 for r in core_div43):
        raise ValueError("Expected v_43(e_p) == 1 for every surviving 43-divisible prime")

    # Audit the 7 extra peeled 43-divisible primes (1 at (23, 2), 6 at (43, 2))
    peeled_div43 = [r for r in rows_div43 if r["p"] not in surv43_ps]
    if len(peeled_div43) != 7:
        raise ValueError(f"Expected 7 peeled 43-divisible primes, got {len(peeled_div43)}")
    peeled_23 = [r for r in peeled_div43 if r["fd"].get("23", 0) >= 2]
    peeled_43_sq = [r for r in peeled_div43 if r["fd"].get("43", 0) >= 2]
    if len(peeled_23) != 1 or peeled_23[0]["e"] != 90988 or len(peeled_43_sq) != 6:
        raise ValueError("Unexpected breakdown of the 7 peeled 43-divisible primes")

    # Verify Smooth_41's strategy on surv41 and confirm no core_div43 prime is deleted or peeled under it
    rem41 = set(cert["smooth41_rem_rs"])
    strat41 = {
        int(k): (v[0], v[1], tuple(v[2]) if v[2] else None)
        for k, v in cert["smooth41_strat"].items()
    }
    surv41_by_p = {r["p"]: r for r in surv41}
    deleted41 = {5, 17, 7, 19}
    for r, (kind, kset, s0) in strat41.items():
        deleted41.update(kset)
        if kind == "1line":
            assert len(kset) == 1 and tuple(surv41_by_p[kset[0]]["odd_slopes"][str(r)]) == s0
        elif kind == "2line":
            assert len(kset) == 2
            u1, v1 = surv41_by_p[kset[0]]["odd_slopes"][str(r)]
            u2, v2 = surv41_by_p[kset[1]]["odd_slopes"][str(r)]
            assert (u1 * v2 - v1 * u2) % r != 0

    peel41_thresholds: dict[int, int] = {}
    for rnd in cert["smooth41_peel_rounds"]:
        for r, j, _ in rnd:
            peel41_thresholds[r] = min(peel41_thresholds.get(r, 999), j)
    for row in core_div43:
        if row["p"] in deleted41:
            raise ValueError(f"Core 43-prime {row['p']} is deleted in Smooth_41")
        for r_str, b in row["fd"].items():
            r = int(r_str)
            if r in peel41_thresholds and b >= peel41_thresholds[r]:
                raise ValueError(f"Core 43-prime {row['p']} hits Smooth_41 peel threshold ({r}, {b})")

    # Compute exact complementary escaping mass E >= E_min under mu_other on the 1,855 old survivors
    ws41 = [(r, mu_other_weight(r, strat41, rem41, strip_43=False)) for r in surv41]
    w_peel_41 = sum((w for _, w in ws41), Fraction(0))
    s_a_41 = sum((w for r, w in ws41 if not r["odd_slopes"]), Fraction(0))
    s_b_41 = sum((w for r, w in ws41 if r["e"] % 2 != 0 and r["e"] % 3 != 0), Fraction(0))
    assert w_peel_41 == Fraction(8576281624411604657, 8537331916713600000)
    assert s_a_41 < 1 and s_b_41 < 1
    bound_41 = w_peel_41 - s_a_41 * s_b_41
    assert bound_41 == Fraction(116490010424109735795953, 118020076416648806400000)
    e_min = 1 - bound_41
    assert e_min > 0

    # Capped Markov average over escaping complementary fibers for the 185 new core primes
    ws_other_43 = [mu_other_weight(r, strat41, rem41, strip_43=True) for r in core_div43]
    capped_terms = [min(Fraction(1), w / e_min) for w in ws_other_43]
    capped_count = sum(1 for t in capped_terms if t == 1)
    max_avg_active = sum(capped_terms, Fraction(0))
    assert capped_count == 21
    assert max_avg_active == Fraction(78759170127806510076987, 1530065992539070604047)

    # Blokhuis (1994) nontrivial blocking-set conditions on F_43^2
    dirs = Counter(tuple(r["odd_slopes"]["43"]) for r in core_div43)
    all_dirs = [(1, v) for v in range(43)] + [(0, 1)]
    missing_dirs = [d for d in all_dirs if d not in dirs]
    max_mult = max(dirs.values())
    if len(missing_dirs) == 0 or max_mult >= 43:
        raise ValueError(
            f"Blocking-set nontriviality failed: missing={missing_dirs}, max_mult={max_mult}"
        )
    blokhuis_bound = (3 * (43 + 1)) // 2 - 1  # 65 active affine lines needed on every escaping fiber
    if not (max_avg_active < blokhuis_bound):
        raise ValueError(f"Contradiction failed: {float(max_avg_active)} >= {blokhuis_bound}")

    return {
        "e_min": e_min,
        "max_avg_active": max_avg_active,
        "capped_count": capped_count,
        "distinct_dirs": len(dirs),
        "missing_dirs": missing_dirs,
        "max_mult": max_mult,
        "blokhuis_bound": blokhuis_bound,
    }


def main() -> None:
    cert = json.loads(CERT_PATH.read_text())
    res = verify_certificate(cert)

    print("Verified 2,156 prime rows of Smooth_43_le100000 (1,964 41-smooth + 192 with 43 | e_p) via stdlib Python:")
    print("  Recomputed primality, o2, o3, 43-smoothness, e_p <= 100,000, mu2/mu3 inflations, and slopes.")
    print("  Core peel replay: 2,040 survivors (1,855 old + 185 new with v_43(e_p)=1).")
    print("  7 extra peeled 43-primes: 1 at (23, 2) [p=90989, e=90988, count 21 < 23], 6 at (43, 2) [count 6 < 43].")
    print(f"  Complementary escape mass E >= {res['e_min']} ({float(res['e_min']):.10f}).")
    print(f"  Capped Markov average active 43-primes <= {res['max_avg_active']} ({float(res['max_avg_active']):.10f}; {res['capped_count']} capped at 1).")
    print(
        f"  F_43^2 geometry: {res['distinct_dirs']}/44 directions occupied, missing {res['missing_dirs']}, "
        f"max multiplicity {res['max_mult']} < 43 -> Blokhuis bound >= {res['blokhuis_bound']}."
    )
    print(f"  CONTRADICTION: {float(res['max_avg_active']):.6f} < {res['blokhuis_bound']} -> NO PURE COVER IN Smooth_43_le100000!")

    # Negative self-test 1: altered peeling count in smooth43_peel_rounds
    bad_peel = copy.deepcopy(cert)
    for entry in bad_peel["smooth43_peel_rounds"][0]:
        if entry[0] == 23:
            entry[2] = 23
    try:
        verify_certificate(bad_peel)
        raise AssertionError("Expected altered peel count to fail")
    except ValueError as exc:
        print(f"Negative self-test 1 passed (rejected altered peel count: {exc})")

    # Negative self-test 2: synthetic mutation filling missing (1, 40) direction
    bad_dir = copy.deepcopy(cert)
    surv41_set = {r["p"] for r in replay_peeling([r for r in cert["rows"] if "43" not in r["fd"]], cert["smooth41_peel_rounds"])}
    target_row = next(r for r in bad_dir["rows"] if "43" in r["fd"] and r["p"] not in surv41_set and r["fd"].get("43") == 1)
    target_row["odd_slopes"]["43"] = [1, 40]
    try:
        verify_certificate(bad_dir)
        raise AssertionError("Expected missing-direction mutation to fail")
    except ValueError as exc:
        print(f"Negative self-test 2 passed (rejected tampered mod-43 slope: {exc})")

    print("\nScope note: Completeness of the 2,156-prime table for 43-smooth 1 <= d <= 100,000 is established separately by combined_screen.py.")


if __name__ == "__main__":
    main()
