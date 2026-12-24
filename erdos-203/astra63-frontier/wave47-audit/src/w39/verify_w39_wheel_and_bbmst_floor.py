import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def verify_wheel_bounds():
    # Exact upper bound on e from N=15 Taylor tail
    e_up = sum(Fraction(1, math.factorial(k)) for k in range(16)) + Fraction(1, math.factorial(15) * 15)
    # Check M=15 (r=8, q_min=1000, rb=1051/1000 => c <= 77/100)
    # Check M=105 (r=48, q_min=10000, rb=207/200 => c <= 13/20)
    # Check M=15015 (r=5760, q_min=1000000, rb=521/500 => c <= 11/20)
    cases = [
        (15, 8, 1000, Fraction(1051, 1000), Fraction(77, 100)),
        (105, 48, 10000, Fraction(207, 200), Fraction(13, 20)),
        (15015, 5760, 1000000, Fraction(521, 500), Fraction(11, 20)),
    ]
    for M, r, q_min, rb, target_c in cases:
        # Induction step: (q_min + 1) / (q_min + 1 - r) <= rb
        step = Fraction(q_min + 1, q_min + 1 - r)
        check(step <= rb, f"M={M}: step {step} > rb {rb}")
        # Base check: (M/r)^r * C(q_min, r) <= rb^{q_min}
        # Use exact C(q_min, r) for small r, and strict upper (e_up * q_min / r)^r for r=5760
        if r <= 100:
            lhs = (Fraction(M, r) ** r) * math.comb(q_min, r)
            check(lhs <= rb ** q_min, f"M={M}: base failed")
        else:
            # Log-free exact check via integer powers on (M*e_up*q_min / r^2)^r <= rb^{q_min}
            base_term = Fraction(M * q_min, r * r) * e_up
            # Check base_term^r <= rb^{q_min} using exact float-free log? No, check integer ratio via Fraction power?
            # 5760th power is fast in Python (~0.01s) if we bound base_term by a tiny Fraction!
            bt_up = Fraction(math.ceil(base_term * 1000), 1000)
            check(bt_up ** r <= rb ** q_min, f"M={M}: base upper failed")
        # Final constant c = (e_up * r / (2 * M)) * rb
        c_val = (e_up * Fraction(r, 2 * M)) * rb
        check(c_val <= target_c, f"M={M}: c_val={float(c_val):.6f} > {target_c}")
        print(f"Wheel M={M:5d} (r={r:4d}, q_min={q_min:7d}): c_exact={float(c_val):.6f} <= {target_c} (PASS)")


def verify_qr_mod24():
    # Sieve primes up to 50,000 and verify v_2(e_p) <= k forces mod-24 classes
    N = 50000
    is_p = bytearray(b"\x01") * (N + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : N + 1 : i] = b"\x00" * ((N - i * i) // i + 1)
    primes = [p for p in range(5, N + 1) if is_p[p]]

    allowed = {
        0: {1, 23},
        1: {1, 7, 11, 19, 23},
        2: {1, 5, 7, 11, 13, 19, 23},
    }
    counts = {0: 0, 1: 0, 2: 0}
    for p in primes:
        # Compute v_2(ord_p(2)) and v_2(ord_p(3))
        m = p - 1
        v2_pm1 = 0
        odd = m
        while odd % 2 == 0:
            v2_pm1 += 1
            odd //= 2
        v2_2 = 0
        x = pow(2, odd, p)
        while x != 1:
            x = (x * x) % p
            v2_2 += 1
        v2_3 = 0
        y = pow(3, odd, p)
        while y != 1:
            y = (y * y) % p
            v2_3 += 1
        v2_e = max(v2_2, v2_3)
        for k in (0, 1, 2):
            if v2_e <= k:
                counts[k] += 1
                check((p % 24) in allowed[k], f"Violation at p={p}, k={k}, mod24={p%24}")
    print(f"QR mod-24 check (5 <= p < 50,000): 0 violations across k=0 ({counts[0]}), k=1 ({counts[1]}), k=2 ({counts[2]}).")


def verify_bbmst_ledger_and_floor():
    S = 10 ** 24
    w33 = 2086083176469602706248969
    sched_debit = 13423265464021957947133
    q57_debit = 4803419529813617986858
    w38 = w33 - sched_debit - q57_debit
    check(w38 == 2067856491475767130314978, f"w38={w38}")

    c23 = 48276032915598039708568
    c29_97 = 200363537341756170926136
    c101_199 = 260959996374638380596470
    c_23_199 = c23 + c29_97 + c101_199
    check(c_23_199 == 509599566631992591231174, f"c_23_199={c_23_199}")

    # Unphysical D -> 1 oracle (15% debit)
    oracle_debit = (3 * c_23_199) // 20
    oracle_floor = w38 - oracle_debit
    check(oracle_floor == 1991416556480968241630302, f"oracle_floor={oracle_floor}")

    # q >= 211 exact decomposition
    tail_101 = 1112156574132267947779094
    q211_finite = 754572195533320446713981
    q211_suffix = 96624382224309120468643
    check(q211_finite + q211_suffix == tail_101 - c101_199, "q >= 211 split mismatch")
    print(f"W38 Global = {w38}/S ({w38/S:.9f}); C_[23,199] = {c_23_199}/S; Oracle floor = {oracle_floor/S:.6f}; q>=211 split exact.")


def main():
    verify_wheel_bounds()
    verify_qr_mod24()
    verify_bbmst_ledger_and_floor()
    print("PASS: verify_w39_wheel_and_bbmst_floor.py")


if __name__ == "__main__":
    main()
