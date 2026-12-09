"""Zero-dependency Python stdlib replay verifier for the 473-prime lower bound.

Recomputes every prime parameter (primality, o2, o3, e_p, primary slopes, mu2/mu3
inflations), the 1/2304 tail bound for d > 10,000, all 372 Lemma 5 alignment checks,
the hybrid allowance (129189 / 10^9), all 740 padded allocations at K = 472 and K = 473
for strat473, and the strat3 regression check at K = 344 and K = 345.

Scope: Uses the supplied 1,859-prime table in order_cap_10000_data.json; completeness of
that table across 1 <= d <= 10,000 is separately certified by verify_order_cap_and_min_primes.py
and OrderCap10000.lean. Uses ONLY the Python standard library (no gmpy2 or sympy).
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
DATA_PATH = HERE / "data" / "order_cap_10000_data.json"


def is_prime_trial(n: int) -> bool:
    """Deterministic trial-division primality check for small/medium integers."""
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


def factor_int(n: int) -> dict[int, int]:
    """Factor a positive integer n into {prime: exponent} using trial division."""
    factors: dict[int, int] = {}
    for q in (2, 3):
        if n % q == 0:
            c = 0
            while n % q == 0:
                n //= q
                c += 1
            factors[q] = c
    d = 5
    while d * d <= n:
        for step in (d, d + 2):
            if n % step == 0:
                c = 0
                while n % step == 0:
                    n //= step
                    c += 1
                factors[step] = c
        d += 6
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def all_divisors_from_factors(fd: dict[int, int]) -> list[int]:
    """Generate sorted positive divisors of an integer given its prime factorization."""
    divs = [1]
    for q, exp in fd.items():
        nxt = []
        q_pow = 1
        for _ in range(exp + 1):
            for d in divs:
                nxt.append(d * q_pow)
            q_pow *= q
        divs = nxt
    divs.sort()
    return divs


def ord_mod_from_divs(a: int, p: int, divs: list[int]) -> int:
    """Compute multiplicative order of a modulo p using sorted divisors of p - 1."""
    for d in divs:
        if pow(a, d, p) == 1:
            return d
    raise RuntimeError(f"Order not found for a={a}, p={p}")


def padic_val(q: int, n: int) -> int:
    """Return q-adic valuation v_q(n)."""
    c = 0
    while n % q == 0:
        n //= q
        c += 1
    return c


def get_r_slope_mod_rk(p: int, e: int, r: int, k: int) -> tuple[int, int]:
    """Extract normalized r-primary slope (u, v) mod r^k from p and e directly."""
    rk = r**k
    a2 = pow(2, e // rk, p)
    a3 = pow(3, e // rk, p)
    if pow(a2, rk // r, p) != 1:
        cur = 1
        for v in range(rk):
            if cur == a3:
                return (1, v)
            cur = (cur * a2) % p
    else:
        cur = 1
        for u in range(rk):
            if cur == a2:
                return (u, 1)
            cur = (cur * a3) % p
    raise RuntimeError(f"Failed slope extraction for p={p}, e={e}, r={r}, k={k}")


def build_mu2() -> dict[tuple[int, int], Fraction]:
    """Construct mu2 on (Z/16Z)^2 avoiding p = 5 and p = 17."""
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
    """Construct mu3 on (Z/9Z)^2 avoiding p = 7 and p = 19."""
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


def prefix_sums(ws: list[Fraction]) -> list[Fraction]:
    """Compute exact Fraction prefix sums starting at 0."""
    out = [Fraction(0)]
    for w in ws:
        out.append(out[-1] + w)
    return out


def eval_overlap(
    rows: list[dict],
    weights_by_p: dict[int, Fraction],
    tail_cap: Fraction,
    alg_bound: Fraction,
    k_tot: int,
) -> tuple[Fraction, Fraction, tuple[int, int, int], tuple[int, int, int]]:
    """Evaluate worst (kA, kB, kC) overlap bound with padded tail cap."""
    wA: list[Fraction] = []
    wB: list[Fraction] = []
    wC: list[Fraction] = []
    for row in rows:
        w = weights_by_p[row["p"]]
        if w <= tail_cap:
            continue
        if not row["odd_slopes"]:
            wA.append(w)
        elif row["e"] % 2 != 0 and row["e"] % 3 != 0:
            wB.append(w)
        else:
            wC.append(w)
    wA.sort(reverse=True)
    wB.sort(reverse=True)
    wC.sort(reverse=True)

    pA, pB, pC = prefix_sums(wA), prefix_sums(wB), prefix_sums(wC)
    assert pA[-1] < 1 and pB[-1] < 1

    best_pure = Fraction(0)
    best_alloc = (0, 0, 0)
    for kA in range(min(k_tot, len(wA)) + 1):
        a = pA[kA]
        for kB in range(min(k_tot - kA, len(wB)) + 1):
            kC = k_tot - kA - kB
            c_val = pC[kC] if kC <= len(wC) else pC[-1] + (kC - len(wC)) * tail_cap
            val = a + pB[kB] - a * pB[kB] + c_val
            if val > best_pure:
                best_pure = val
                best_alloc = (kA, kB, kC)
    return best_pure, best_pure + alg_bound, best_alloc, (len(wA), len(wB), len(wC))


def main() -> None:
    data = json.loads(DATA_PATH.read_text())
    rows = data["rows"]
    b_max = data["b_max"]
    assert b_max == 10_000 and len(rows) == 1859

    mu2 = build_mu2()
    mu3 = build_mu3()
    inf2_cache: dict[tuple[int, int, int], Fraction] = {}
    inf3_cache: dict[tuple[int, int, int], Fraction] = {}

    seen_p: set[int] = set()
    recomputed_by_p: dict[int, dict] = {}
    for row in rows:
        p = row["p"]
        assert p > 3 and p not in seen_p and is_prime_trial(p)
        seen_p.add(p)

        divs = all_divisors_from_factors(factor_int(p - 1))
        o2 = ord_mod_from_divs(2, p, divs)
        o3 = ord_mod_from_divs(3, p, divs)
        e = math.lcm(o2, o3)
        assert e <= b_max
        assert o2 == row["o2"] and o3 == row["o3"] and e == row["e"]

        fd = factor_int(e)
        assert {str(k): v for k, v in fd.items()} == row["fd"]
        v2 = fd.get(2, 0)
        v3 = fd.get(3, 0)
        s2 = get_r_slope_mod_rk(p, e, 2, min(v2, 4)) if v2 > 0 else (0, 0)
        s3 = get_r_slope_mod_rk(p, e, 3, min(v3, 2)) if v3 > 0 else (0, 0)
        assert list(s2) == row["s2"] and list(s3) == row["s3"]

        if p in (5, 17):
            i2 = Fraction(0)
        elif v2 == 0:
            i2 = Fraction(1)
        else:
            use_b = min(v2, 4)
            key2 = (use_b, s2[0], s2[1])
            if key2 not in inf2_cache:
                mod = 2**use_b
                inf2_cache[key2] = (
                    max(
                        sum(w for (k, l), w in mu2.items() if (s2[0] * k + s2[1] * l) % mod == c)
                        for c in range(mod)
                    )
                    * mod
                )
            i2 = inf2_cache[key2]

        if p in (7, 19):
            i3 = Fraction(0)
        elif v3 == 0:
            i3 = Fraction(1)
        else:
            use_b = min(v3, 2)
            key3 = (use_b, s3[0], s3[1])
            if key3 not in inf3_cache:
                mod = 3**use_b
                inf3_cache[key3] = (
                    max(
                        sum(w for (k, l), w in mu3.items() if (s3[0] * k + s3[1] * l) % mod == c)
                        for c in range(mod)
                    )
                    * mod
                )
            i3 = inf3_cache[key3]

        assert [i2.numerator, i2.denominator] == row["i2"]
        assert [i3.numerator, i3.denominator] == row["i3"]

        odd_slopes = {
            str(r): list(get_r_slope_mod_rk(p, e, r, 1))
            for r in fd
            if r >= 5
        }
        assert odd_slopes == row["odd_slopes"]
        recomputed_by_p[p] = {
            "p": p,
            "e": e,
            "i2": i2,
            "i3": i3,
            "odd_slopes": odd_slopes,
        }

    # Verify sharper tail bound alpha(d)/d <= 1/2304 for all d > 10,000
    tail_2304 = Fraction(1, 2304)
    assert Fraction(1, 2) * Fraction(1, 2) * Fraction(1, 4) * Fraction(1, 6) * Fraction(1, 10) * Fraction(1, 12) == Fraction(1, 11520) < tail_2304
    assert Fraction(77, 16 * 11088) == tail_2304
    tail_max = Fraction(0)
    tail_max_ds: list[int] = []
    for d in range(b_max + 1, 11088):
        fd_d = factor_int(d)
        num, den = 1, 1
        if fd_d.get(2, 0) >= 2:
            num *= 2
        if fd_d.get(3, 0) >= 1:
            num *= 3
            den *= 2
        for r in fd_d:
            if r >= 5:
                num *= r
                den *= r - 1
        val = Fraction(num, den * d)
        if val > tail_max:
            tail_max = val
            tail_max_ds = [d]
        elif val == tail_max:
            tail_max_ds.append(d)
    assert tail_max == tail_2304 and tail_max_ds == [10080, 10920]

    def verify_and_score_strategy(strat_raw: dict) -> tuple[dict[int, Fraction], Fraction]:
        strat = {
            int(r_s): (v[0], list(v[1]), tuple(v[2]) if v[2] is not None else None)
            for r_s, v in strat_raw.items()
        }
        assert len(strat) == 372
        for q, (kind, kset, s0) in strat.items():
            assert q >= 5 and is_prime_trial(q)
            assert any(padic_val(q, recomputed_by_p[kp]["e"]) == padic_val(q, kp - 1) for kp in kset)
            if kind == "1line":
                assert len(kset) == 1 and tuple(recomputed_by_p[kset[0]]["odd_slopes"][str(q)]) == s0
            elif kind == "2line":
                assert len(kset) == 2
                u1, v1 = recomputed_by_p[kset[0]]["odd_slopes"][str(q)]
                u2, v2 = recomputed_by_p[kset[1]]["odd_slopes"][str(q)]
                assert (u1 * v2 - v1 * u2) % q != 0
            else:
                raise RuntimeError(f"Unexpected strategy kind {kind}")

        missing_q = [q for q in range(5, b_max + 1) if is_prime_trial(q) and q not in strat]
        assert len(missing_q) == 855
        miss_num = sum(10**9 // (q * q) + 1 for q in missing_q)
        assert miss_num == 79_189
        alg_bound = Fraction(miss_num + 50_000, 10**9)

        weights: dict[int, Fraction] = {}
        for p, rec in recomputed_by_p.items():
            w = Fraction(1, rec["e"]) * rec["i2"] * rec["i3"]
            if w > 0:
                for r_str, sl in rec["odd_slopes"].items():
                    r = int(r_str)
                    if r not in strat:
                        continue
                    kind, kset, s0 = strat[r]
                    if p in kset:
                        w = Fraction(0)
                        break
                    if kind == "1line" and tuple(sl) == s0:
                        w *= Fraction(r, r - 1)
                    elif kind == "2line":
                        w *= Fraction(r, r - 1)
            weights[p] = w
        return weights, alg_bound

    # 1. Regression check on strat3 (345 bound, tail = 77/160016)
    w3, alg3 = verify_and_score_strategy(data["strat3"])
    tail_345 = Fraction(77, 16 * (b_max + 1))
    p344, h344, a344, s344 = eval_overlap(rows, w3, tail_345, alg3, 344)
    p345, h345, a345, _ = eval_overlap(rows, w3, tail_345, alg3, 345)
    assert s344 == (19, 42, 376) and a344 == (18, 25, 301) and p344 < 1 and h344 < 1
    assert a345 == (18, 25, 302) and p345 > 1 and h345 > 1

    # 2. Main check on strat473 (473 bound, tail = 1/2304, all 740 allocations at 472 & 473)
    w473, alg473 = verify_and_score_strategy(data["strat473"])
    p472, h472, a472, s472 = eval_overlap(rows, w473, tail_2304, alg473, 472)
    p473, h473, a473, _ = eval_overlap(rows, w473, tail_2304, alg473, 473)
    assert s472 == (19, 36, 345)
    assert a472 == (19, 30, 423) and p472 < 1 and h472 < 1
    assert a473 == (19, 30, 424) and p473 > 1 and h473 > 1

    print(f"Stdlib verification using the supplied {len(rows)}-prime table in {DATA_PATH.name} (no gmpy2/sympy):")
    print(f"  Recomputed primality, o2, o3, e_p, slopes, and exact mu2/mu3 inflations for all {len(rows)} primes.")
    print(f"  Tail alpha(d)/d <= {tail_2304} verified (max on [10001,11087] attained at {tail_max_ds}).")
    print(f"  Hybrid allowance verified: 372 Lemma 5 deletions + 855 unzeroed <= 79189/10^9 + tail 50000/10^9 = {alg473}.")
    print(f"  Regression (strat3, tail 77/160016, {s344}): K=344 {a344} pure={float(p344):.10f} hybrid={float(h344):.10f} (<1); K=345 {a345} hybrid={float(h345):.10f} (>1)")
    print(f"  473 bound (strat473, tail 1/2304, {s472}, 740 allocs):")
    print(f"    K=472 worst {a472}: pure={float(p472):.10f} hybrid={float(h472):.10f} (< 1, EXCLUDES <= 472)")
    print(f"    K=473 worst {a473}: pure={float(p473):.10f} hybrid={float(h473):.10f} (> 1)")
    print("\nScope note: This script uses the supplied 1,859-prime table; pool completeness across 1 <= d <= 10,000 is certified by verify_order_cap_and_min_primes.py and OrderCap10000.lean.")


if __name__ == "__main__":
    main()
