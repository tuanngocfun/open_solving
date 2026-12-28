#!/usr/bin/env python3
"""Wave 67 Issue #4: Hardened Left-to-Right Strict ECPP Verifier.

Fixes the mixed-CRT-sign equal-x defect caught in ff87291 (derived-ecpp/README.md):
  - Enforces strict affine CRT checks on x2-x1, y1+y2, and 2*y1.
  - Uses strict left-to-right double-and-add scalar multiplication.
  - Enforces exact conservative Goldwasser-Kilian bound q > (ceil(N^(1/4)) + 1)^2.
  - Uses deterministic 7-base Miller-Rabin for terminal base prime < 2^64.
  - Runs 3 CRT/scalar regressions + 6 ff87291 certificate mutations automatically.

AST hygiene: 0 float literals, 0 bare asserts, 0 true-division operators.
"""

import copy
import json
import math
import re
import sys
import time
from pathlib import Path

INT_RE = re.compile(r"^(?:0|-?[1-9][0-9]*)$")
STEP_KEYS = {"type", "N", "t", "s", "a", "P"}
MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
ROW23_TARGET = (
    "4777879347800677754050204683504823077130270131939775872014173531210694788364"
    "6058230748370405945947271759064996758550008333829614524697010778904141971273"
    "846599758698683060939"
)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def unique_pairs_hook(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError(f"Duplicate JSON key: {k}")
        obj[k] = v
    return obj


def parse_canon_int(val, field):
    require(isinstance(val, str) and bool(INT_RE.match(val)), f"{field}: non-canonical int")
    return int(val)


def is_prime_det64(n):
    require(0 < n < (1 << 64), "Terminal base out of deterministic 2^64 range")
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in MR_BASES_64:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        comp = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                comp = False
                break
        if comp:
            return False
    return True


def ceil_fourth_root(n):
    r2 = math.isqrt(n)
    if r2 * r2 < n:
        r2 += 1
    r4 = math.isqrt(r2)
    if r4 * r4 < r2:
        r4 += 1
    while (r4 - 1) ** 4 >= n:
        r4 -= 1
    while r4 ** 4 < n:
        r4 += 1
    return r4


def ec_add_strict(P, Q, a, N):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        ysum = (y1 + y2) % N
        if ysum == 0:
            return None
        g_sum = math.gcd(ysum, N)
        require(g_sum == 1, f"Mixed CRT sign detected at equal x: gcd(y1+y2, N)={g_sum}")
        require(y1 == y2, "Equal x with y1 != y2 and non-zero y1+y2")
        den = (2 * y1) % N
        g_den = math.gcd(den, N)
        require(g_den == 1, f"Non-unit doubling denominator mod N: gcd={g_den}")
        lam = ((3 * x1 * x1 + a) * pow(den, -1, N)) % N
    else:
        dx = (x2 - x1) % N
        g_dx = math.gcd(dx, N)
        require(g_dx == 1, f"Non-unit denominator mod N: gcd={g_dx}")
        lam = ((y2 - y1) * pow(dx, -1, N)) % N
    x3 = (lam * lam - x1 - x2) % N
    y3 = (lam * (x1 - x3) - y1) % N
    return (x3, y3)


def ec_mul_strict_ltr(k, P, a, N):
    require(k >= 0, "Negative scalar")
    if k == 0 or P is None:
        return None
    acc = None
    for bit in bin(k)[2:]:
        acc = ec_add_strict(acc, acc, a, N)
        if bit == "1":
            acc = ec_add_strict(acc, P, a, N)
    return acc


def verify_ecpp_cert(cert):
    t0 = time.monotonic()
    require(isinstance(cert, dict), "Cert root must be dict")
    require(cert.get("prime_decimal") == ROW23_TARGET, "prime_decimal does not match pinned Row 23 target")
    steps = cert.get("steps")
    require(isinstance(steps, list) and len(steps) > 0, "Missing steps")
    require(cert.get("step_count") == len(steps), "step_count mismatch")

    cur_N = int(ROW23_TARGET)
    min_gap = None
    for idx, st in enumerate(steps, 1):
        require(isinstance(st, dict) and set(st.keys()) == STEP_KEYS, f"Step {idx}: bad schema")
        require(st["type"] == "ecpp", f"Step {idx}: bad type")
        N = parse_canon_int(st["N"], f"Step {idx}.N")
        t = parse_canon_int(st["t"], f"Step {idx}.t")
        s = parse_canon_int(st["s"], f"Step {idx}.s")
        a = parse_canon_int(st["a"], f"Step {idx}.a")
        P_raw = st["P"]
        require(isinstance(P_raw, list) and len(P_raw) == 2, f"Step {idx}: bad P")
        px = parse_canon_int(P_raw[0], f"Step {idx}.P[0]")
        py = parse_canon_int(P_raw[1], f"Step {idx}.P[1]")

        require(N == cur_N, f"Step {idx}: N chain mismatch")
        require(N > 3 and math.gcd(N, 6) == 1, f"Step {idx}: gcd(N,6) != 1")
        require(0 <= a < N and 0 <= px < N and 0 <= py < N, f"Step {idx}: non-canonical representative")
        m = N + 1 - t
        require(s > 0 and m > 0 and m % s == 0, f"Step {idx}: s does not divide m = N + 1 - t")
        q = m // s
        bound = (ceil_fourth_root(N) + 1) ** 2
        gap = q - bound
        require(gap > 0, f"Step {idx}: Goldwasser-Kilian bound failed")
        if min_gap is None or gap < min_gap:
            min_gap = gap
        b = (py * py - px * px * px - a * px) % N
        disc = (4 * pow(a, 3, N) + 27 * b * b) % N
        require(math.gcd(disc, N) == 1, f"Step {idx}: singular curve mod N")

        P = (px, py)
        sP = ec_mul_strict_ltr(s, P, a, N)
        require(sP is not None, f"Step {idx}: s * P == O")
        qsP = ec_mul_strict_ltr(q, sP, a, N)
        require(qsP is None, f"Step {idx}: q * (s * P) != O")
        cur_N = q

    require(cur_N < (1 << 64), "Terminal base >= 2^64")
    require(is_prime_det64(cur_N), "Terminal base failed deterministic 7-base MR")
    dt_ms = int((time.monotonic() - t0) * 1000)
    return {"links": len(steps), "terminal": cur_N, "min_gap": min_gap, "elapsed_ms": dt_ms}


def run_all(cert_path):
    raw = Path(cert_path).read_text(encoding="utf-8")
    cert = json.loads(raw, object_pairs_hook=unique_pairs_hook)
    res = verify_ecpp_cert(cert)
    print(
        f"PASS strict {res['links']}-link ECPP; terminal={res['terminal']} (< 2^64); "
        f"min_conservative_hasse_gap={res['min_gap']}; elapsed_ms={res['elapsed_ms']}"
    )

    # 3 CRT / scalar regressions
    passed = 0
    try:
        ec_add_strict((0, 1), (0, 6), 1, 35)
    except ValueError as exc:
        print(f"PASS REG_mixed_crt_sign_equal_x_N35: {exc}")
        passed += 1
    else:
        raise RuntimeError("REG_mixed_crt_sign_equal_x_N35 failed")

    inv_res = ec_add_strict((0, 1), (0, 6), 1, 7)
    require(inv_res is None, "REG_mod7_inverse_is_O failed")
    print(f"PASS REG_mod7_inverse_is_O: {inv_res}")
    passed += 1

    try:
        ec_mul_strict_ltr(130, (1, 2), 0, 35)
    except ValueError as exc:
        print(f"PASS REG_reachable_scalar_mul_130_N35: {exc}")
        passed += 1
    else:
        raise RuntimeError("REG_reachable_scalar_mul_130_N35 failed")

    # 6 ff87291 certificate mutations
    muts = []
    c1 = copy.deepcopy(cert)
    c1["steps"][0]["a"] = str((int(c1["steps"][0]["a"]) + 1) % int(c1["steps"][0]["N"]))
    muts.append(("MUT_step0_corrupt_a", c1))

    c2 = copy.deepcopy(cert)
    c2["steps"][0]["t"] = str(int(c2["steps"][0]["t"]) + 1)
    muts.append(("MUT_step0_corrupt_t", c2))

    c3 = copy.deepcopy(cert)
    c3["steps"][0]["s"] = str(int(c3["steps"][0]["s"]) + 1)
    muts.append(("MUT_step0_corrupt_s", c3))

    c4 = copy.deepcopy(cert)
    c4["prime_decimal"] = "35"
    muts.append(("MUT_target_prime_35", c4))

    c5 = copy.deepcopy(cert)
    c5["steps"].pop()
    muts.append(("MUT_pop_last_step", c5))

    c6 = copy.deepcopy(cert)
    c6["steps"][0]["P"][0] = str((int(c6["steps"][0]["P"][0]) + 1) % int(c6["steps"][0]["N"]))
    muts.append(("MUT_step0_corrupt_P_x", c6))

    for name, mc in muts:
        try:
            verify_ecpp_cert(mc)
        except ValueError as exc:
            print(f"PASS {name}: {exc}")
            passed += 1
        else:
            raise RuntimeError(f"{name} unexpectedly passed!")

    print(f"SUMMARY: {passed}/9 checks passed (3 CRT/scalar regressions + 6 ff87291 mutations)")


if __name__ == "__main__":
    require(len(sys.argv) == 2, "Usage: verify_ecpp_strict_w67.py <p173_ecpp_cert.json>")
    run_all(sys.argv[1])
