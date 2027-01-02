#!/usr/bin/env python3
"""Complete deterministic joint-order census and four external-prime budgets.

No probabilistic primality test or external dependency. For 1 <= e <= cap,
factor gcd(2**e-1, 3**e-1) by integer trial division and verify its complete
factor product. The first occurrence of each prime is its exact joint order;
independently certify minimality using the prime divisors of that order.
"""
from argparse import ArgumentParser
from math import gcd, isqrt, prod
import json

CASES = ((10004400, 1000, 46), (10208880, 1000, 74),
         (10462320, 500, 62), (10462320, 1000, 74))
CHECKPOINTS = (100, 200, 300, 400, 500, 600, 647, 648, 700, 800,
               802, 803, 900, 1000, 1030, 1031, 1100)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def factor_trial(n):
    require(type(n) is int and n >= 1, "factor domain")
    rem = n
    d = 2
    out = []
    while d * d <= rem:
        v = 0
        while rem % d == 0:
            rem //= d
            v += 1
        if v:
            out.append((d, v))
        d += 1 if d == 2 else 2
    if rem > 1:
        out.append((rem, 1))
    return out


def prime_trial(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def census(cap):
    require(type(cap) is int and cap >= 1, "cap must be a positive integer")
    support = {}
    factor_records = []
    certified = set()
    for e in range(1, cap + 1):
        g = gcd((1 << e) - 1, 3**e - 1)
        fac = factor_trial(g)
        require(prod(p**v for p, v in fac) == g, f"incomplete gcd factorization e={e}")
        for p, v in fac:
            if p not in certified:
                require(p >= 5 and prime_trial(p), f"nonprime factor {p}")
                certified.add(p)
            require(v >= 1, "bad valuation")
            support.setdefault(p, e)
            require(e % support[p] == 0, f"nonmultiple joint order p={p}, e={e}")
        factor_records.append({"e": e, "gcd": str(g), "factors": fac})
    for p, e in support.items():
        require((p - 1) % e == 0, f"order not divisor of p-1: {p}")
        require(pow(2, e, p) == pow(3, e, p) == 1, f"order does not annihilate: {p}")
        for r, _ in factor_trial(e):
            require(pow(2, e // r, p) != 1 or pow(3, e // r, p) != 1,
                    f"nonminimal joint order: {p}")
    # Independently strip every exact gcd using the resulting support at its
    # mathematically necessary order divisibility, then ensure remainder 1.
    for record in factor_records:
        e = record["e"]
        rem = int(record["gcd"])
        for p, order in support.items():
            if e % order == 0:
                require(rem % p == 0, f"missing support incidence {p} at {e}")
                while rem % p == 0:
                    rem //= p
        require(rem == 1, f"unaccounted remainder at {e}")
    rows = sorted(support.items(), key=lambda pe: (pe[1], pe[0]))
    cases = []
    for L, cutoff, K in CASES:
        eligible = [(p, e) for p, e in rows if p > cutoff and L % e != 0]
        crossing = eligible[K][1] if len(eligible) > K else None
        last_safe = cap if crossing is None else crossing - 1
        admitted = [(p, e) for p, e in eligible if e <= last_safe]
        at_crossing = [] if crossing is None else [(p, e) for p, e in eligible if e == crossing]
        cross_count = None if crossing is None else sum(e <= crossing for _, e in eligible)
        require(len(admitted) <= K, "safe count exceeds budget")
        if crossing is not None:
            require(cross_count > K, "crossing does not violate budget")
        cases.append({"L": L, "q_min_strict": cutoff, "K_threshold": K,
                      "first_crossing": crossing, "last_safe_cap": last_safe,
                      "safe_external_count": len(admitted), "at_crossing_count": cross_count,
                      "at_crossing_new_primes": at_crossing, "safe_external": admitted,
                      "at_input_cap_count": len(eligible)})
    summary = [{"M": M,"prime_count":sum(e<=M for _,e in rows),
                "external_counts":[sum(e<=M and p>q and L%e!=0 for p,e in rows)
                                   for L,q,_ in CASES]}
               for M in sorted({x for x in CHECKPOINTS if x <= cap} | {cap})]
    return {"schema":"w105_followup_exact_joint_order_v1", "cap":cap,
            "gcd_factorizations_verified": len(factor_records),
            "gcd_support_strip_verified": len(factor_records),
            "primality_trial_verified":len(certified), "exact_order_minimality_verified":len(support),
            "max_prime":max(support, default=None), "prime_count":len(support),
            "summary":summary, "cases":cases, "support":rows, "gcd_records":factor_records}


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--cap", type=int, default=1100)
    ap.add_argument("--pretty", action="store_true")
    args=ap.parse_args()
    result=census(args.cap)
    print(json.dumps(result, indent=2) if args.pretty else json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
