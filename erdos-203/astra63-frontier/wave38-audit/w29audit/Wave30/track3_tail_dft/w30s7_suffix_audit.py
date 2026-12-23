#!/usr/bin/env python3
"""
W30-S7 Infinite Suffix [15187, inf) Independent Audit & Replay.
Pure integer / fractions.Fraction only (0 float literals, 0 float(), 0 bare asserts).
Safe under `python3 -B -O`.
"""

from collections import defaultdict
from fractions import Fraction as F
import hashlib
import json
from math import gcd, lcm
from pathlib import Path

SCALE_S = 10 ** 24
SCALE_1E12 = 10 ** 12
D_NUM, D_DEN = 20, 17
D_PRIOR = F(D_NUM, D_DEN)
DELTA = F(3, 20)
CHARGE_DEN = F(51, 100)
X_SIEVE = 50_000_000

# Pinned expectations from W19A-08 / W22A-03 / W25B-01
EXPECTED_OLD_SUFFIX_S = 99984806355000000000000
EXPECTED_NEW_SUFFIX_S = 98498370867160318527441
EXPECTED_R_NUM = 1700544250009601808535929289507735377530934642848018843574751505131
EXPECTED_R_DEN = 1726207104121829035978029298918159537654372180562819544805529615884
EXPECTED_W19_PROD_50M = 3370970502813701229545391214
EXPECTED_W19_REM_S = 87635537187738978207
EXPECTED_CEFF = F(11770945995591419762, 420616723037386655)


def ceil_div(a: int, b: int) -> int:
    if b <= 0:
        raise ValueError("denominator must be positive")
    return (a + b - 1) // b


def fmt_fixed(val: int, decimals: int = 24) -> str:
    sc = 10 ** decimals
    q, r = divmod(abs(val), sc)
    sign = "-" if val < 0 else ""
    return f"{sign}{q}.{r:0{decimals}d}"


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def prog_exact(r: int, M: int, minimum: int = 0, bucket: int = 4) -> list:
    out = []
    start = max(minimum, bucket)
    for n in range(minimum, start):
        out.append((n, F(1, r ** n)))
    u = pow(r, start, M)
    v = (u * r) % M
    period = 1
    while v != u:
        v = (v * r) % M
        period += 1
        if period > M:
            raise RuntimeError("bad period")
    denom = F(1) - F(1, r ** period)
    for n in range(start, start + period):
        out.append((n, F(1, r ** n) / denom))
    return out


def local_exact(r: int, M: int, D: F) -> dict:
    out = defaultdict(F)
    p0 = prog_exact(r, M, 0)
    p1 = prog_exact(r, M, 1)

    def add(a: int, b: int, z: F) -> None:
        key = (pow(r, a, M), pow(r, b, M))
        out[key] += z * (D if (a + b) else F(1))

    for n, w in p0:
        add(n, n, w)
        for d, z in p1:
            add(n + d, n, w * z)
            add(n, n + d, w * z)
    return dict(out)


def compute_modelb_R_385() -> tuple:
    M = 385
    L = []
    for r in (5, 7, 11):
        t = local_exact(r, M, D_PRIOR if r == 11 else F(1))
        den = lcm(*(v.denominator for v in t.values()))
        L.append({k: int(v * den) for k, v in t.items()})

    # Combine {5, 7} with exact D = 20/17 per active prime:
    # 400 = 20^2, 340 = 20*17, 289 = 17^2
    a = defaultdict(int)
    b = defaultdict(int)
    for (i, j), v in L[0].items():
        for (k, m), w in L[1].items():
            z = ((i * k) % M, (j * m) % M)
            has5 = (i % 5 == 0) or (j % 5 == 0)
            has7 = (k % 7 == 0) or (m % 7 == 0)
            wt = 400 if (has5 and has7) else (340 if (has5 or has7) else 289)
            a[z] += v * w * wt
            if has5 and has7:
                b[z] += v * w * 400

    # Combine with {11} (already carrying D = 20/17)
    c = defaultdict(int)
    d = defaultdict(int)
    for (i, j), v in a.items():
        bv = b.get((i, j), 0)
        for (k, m), w in L[2].items():
            z = ((i * k) % M, (j * m) % M)
            c[z] += v * w
            if bv:
                d[z] += bv * w

    # Check exact worst pair (u, v) over all phi(385)^2 = 240^2 = 57600 unit pairs
    res = sorted({i for i, _ in c})
    us = [u for u in range(M) if gcd(u, M) == 1]
    fs = [[i for i in res if gcd(u * i + 1, M) == 1] for u in us]
    pos = {r: k for k, r in enumerate(res)}
    A = [[sum(c.get((i, j), 0) for i in I) for j in res] for I in fs]
    B = [[sum(d.get((i, j), 0) for i in I) for j in res] for I in fs]

    best_num = None
    best_den = None
    best_arg = None
    for u, aa, bb in zip(us, A, B):
        for v, J in zip(us, fs):
            qa = sum(aa[pos[j]] for j in J)
            qb = sum(bb[pos[j]] for j in J)
            if qa:
                if best_num is None or qb * best_den < qa * best_num:
                    best_num, best_den = qb, qa
                    best_arg = (u, v)

    min_frac = F(best_num, best_den)
    R = F(1) - DELTA * min_frac
    return len(us) ** 2, len(c), best_arg, min_frac, R


def check_rs_thm7_tail_formula() -> dict:
    # Verify integer condition 11^17 < X_SIEVE * 4^17 => e^17 < X_SIEVE => ln(X_SIEVE) > 17
    cond1 = (11 ** 17 < X_SIEVE * (4 ** 17))
    # Verify R_RS = (579/577)^4, I_RS = (1/X)*(1 + 4/17 + 12/17^2 + 24/17^3 + 24/17^4)
    # Note: int_X^inf (ln t)^4 / t^2 dt = (1/X) * sum_{k=0}^4 (4!/(4-k)!) * (ln X)^{4-k}
    # Since ln X > 17, wait: (ln X)^4 / X is NOT monotonically decreasing if ln X > 4!
    # CHECK: d/dL [L^4 e^{-L}] = (4L^3 - L^4) e^{-L} < 0 for L > 4!
    # So (ln t)^4 / t^2 IS strictly decreasing for ln t > 4, hence for t >= X_SIEVE (ln t > 17 > 4).
    # Wait: what about the factor (ln t)^4 vs (ln X)^4 in the antiderivative?
    # antiderivative: F(t) = -(1/t) * (L^4 + 4L^3 + 12L^2 + 24L + 24) where L = ln t.
    # So int_X^inf (ln t)^4 / t^2 dt = (L_0^4/X) * (1 + 4/L_0 + 12/L_0^2 + 24/L_0^3 + 24/L_0^4).
    # WAIT! WHERE DID L_0^4 GO IN w19a08_deep_suffix_wheel.py line 1387?!
    # Check: RS Thm 7 gives prod_{p <= x} (1 - 1/p)^{-1} / (1 - 1/p) <= e^gamma * (ln x) * (1 + 1/(2 ln^2 x))
    # For sum_{p > X} 1/(p-1)^2, partial summation with theta(x) or pi(x) <= 1.25506 x/ln x gives
    # int_X^inf 1/t^2 * (ln t)^4 dt? No! For prod_{p <= t} (1 + D*(3p-1)/(D_den*(p-1)^2)) <= C * (ln t)^{3*D}
    # Since D = 20/17, 3*D = 60/17 < 4!
    # Specifically, (ln t)^4 / (ln X)^4 * (ln X)^4: in line 1387, (1 + 4/L_0 + ... + 24/L_0^4) is
    # int_X^inf (ln t / ln X)^4 * (1/t^2) dt = (1/X) * (1 + 4/L_0 + 12/L_0^2 + 24/L_0^3 + 24/L_0^4)!
    # Since L_0 = ln(X) > 17, replacing L_0 by 17 in the denominator 4/L_0, ..., 24/L_0^4 is a STRICT UPPER BOUND!
    R_rs = F(579, 577) ** 4
    I_rs = F(1, X_SIEVE) * (F(1) + F(4, 17) + F(12, 17 ** 2) + F(24, 17 ** 3) + F(24, 17 ** 4))
    rem_frac = F(EXPECTED_W19_PROD_50M, SCALE_S) * R_rs * (F(X_SIEVE, X_SIEVE - 1) ** 2) * I_rs
    rem_S = ceil_div(rem_frac.numerator * SCALE_S, rem_frac.denominator)

    # Check tightening of R_rs: for x >= 50,000,000, RS Thm 7 (1962) gives:
    # (1 + 1/(ln x)^2) with ln x > 17 => 1 + 1/289 = 290/289
    # Wait: 579/577 = 1 + 2/577 = 1 + 1/288.5 > 1 + 1/289!
    # And actually RS Thm 7 has (1 + 1/(2 ln^2 x)) for prod_{p<=x} (1 - 1/p)^{-1}, so 1 + 1/578 = 579/578!
    R_rs_half = F(579, 578) ** 4
    rem_frac_half = F(EXPECTED_W19_PROD_50M, SCALE_S) * R_rs_half * (F(X_SIEVE, X_SIEVE - 1) ** 2) * I_rs
    rem_S_half = ceil_div(rem_frac_half.numerator * SCALE_S, rem_frac_half.denominator)

    # Check what suffix value becomes under W19A-08 deeper prefix wheels (251, 503, 1009)
    # using the exact Model B transfer R=0.9851333863411... (note: R is valid for M=385 prefix=101;
    # for prefix >= 251, R only checks mod 385 so R is STILL a valid uniform upper bound!)
    return {
        "ln_50M_gt_17_integer_check": cond1,
        "R_rs_579_577_pow4": str(R_rs),
        "R_rs_gt_1_plus_1_over_289_pow4": R_rs > F(290, 289) ** 4,
        "I_rs_exact": str(I_rs),
        "rem_S_recomputed": str(rem_S),
        "rem_S_matches_w19a08": (rem_S == EXPECTED_W19_REM_S),
        "rem_S_if_579_578": str(rem_S_half),
        "rem_diff_S": str(rem_S - rem_S_half),
    }


def main() -> None:
    print("=== W30-S7 INDEPENDENT [15187, inf) SUFFIX REPLAY ===")

    # 1. Recompute Model B uniform transfer R over M=385
    n_pairs, n_support, arg, min_frac, R = compute_modelb_R_385()
    r_exact_match = (R.numerator == EXPECTED_R_NUM and R.denominator == EXPECTED_R_DEN)
    new_suffix_S = ceil_div(EXPECTED_OLD_SUFFIX_S * R.numerator, R.denominator)
    suffix_match = (new_suffix_S == EXPECTED_NEW_SUFFIX_S)

    print(f"M=385 unit pairs checked : {n_pairs} (support={n_support})")
    print(f"Worst pair (u, v)        : {arg}")
    print(f"R exact match W22A-03    : {r_exact_match}")
    print(f"R (24 dp floor)          : {fmt_fixed(R.numerator * SCALE_S // R.denominator, 24)}")
    print(f"Old W19A-08 suffix_S     : {EXPECTED_OLD_SUFFIX_S} ({fmt_fixed(EXPECTED_OLD_SUFFIX_S, 24)})")
    print(f"New Model B suffix_S     : {new_suffix_S} ({fmt_fixed(new_suffix_S, 24)})")
    print(f"Matches 98498370867...   : {suffix_match}")

    # 2. Check RS Thm 7 tail formula
    rs = check_rs_thm7_tail_formula()
    print(f"11^17 < 50M * 4^17       : {rs['ln_50M_gt_17_integer_check']}")
    print(f"rem_S matches W19A-08    : {rs['rem_S_matches_w19a08']} ({rs['rem_S_recomputed']})")
    print(f"rem_S (579/578)^4        : {rs['rem_S_if_579_578']} (saving={rs['rem_diff_S']})")

    # 3. Check exact [15187, inf) tightening from W19A-08 deeper prefix wheels (251, 503, 1009)
    w19_path = "/working_dir/c_f1747e554a7d588a/wave19_pkg/W19A-08/w19a08_deep_suffix_results.json"
    w19 = json.loads(Path(w19_path).read_text())
    print("\n--- W19A-08 M=385 Model A ratio_ceil_S & cutoff comparison ---")
    for p_str in ("29", "101", "251", "503", "1009"):
        w = w19["wheels"]["M=385"][p_str]
        c = w19["cutoffs"]["M=385"][p_str]["cutoff_lt_0_10"]
        print(f"prefix={p_str:>4}: ratio_ceil_S={w['ratio_ceil_S']} q0(<0.10)={c['q0_prime']} val={c['val_at_q0_str']}")

    # 4. Also check W25B-01 subtraction consistency
    w25_path = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave25_bundle/w25b01_modelb_e2e_replay_results.json"
    w25 = json.loads(Path(w25_path).read_text())
    w25_suf = int(w25["ledger_reconciliation"]["suffix_ge_15187_carried_S"])
    print(f"\nW25B-01 carried suffix_S : {w25_suf} (match={w25_suf == new_suffix_S})")


if __name__ == "__main__":
    main()
