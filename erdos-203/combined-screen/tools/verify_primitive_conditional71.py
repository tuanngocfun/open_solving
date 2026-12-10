"""Integer replay: exclude 71 as the single non-full-order row."""
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
import re
import subprocess
import sys

from verify_primitive_full_order_tail import (
    CENSUS_LAST_STAGE, LONG_CENSUS, N, S, SCHEDULE, SHORT_CENSUS,
    primes, require, suffix_bound, validated_schedule,
)
from verify_primitive_unit_shifts import (
    END, EXPECTED as BASELINE, exact_order, prime_divisors, single_exception_candidates,
)

# At scale S, from the exact integer replay.
EXPECTED = (9_383_737_875_504_987, 1_940_343_052_693_009_416,
            546_911_441_467_194, 2_508_053_997_212)


def check_exception():
    p, e = 71, 35
    require(p in tuple(primes(p)) and exact_order(e, p), "bad exceptional row")
    # Independent geometry check: the projected characters each have
    # exactly one line per attainable value, including arbitrary offsets.
    for r in (5, 7):
        a, b = (pow(g, e//r, p) for g in (2, 3))
        rows = {}
        for x in range(r):
            for y in range(r):
                h = pow(a, x, p)*pow(b, y, p) % p
                rows[h] = rows.get(h, 0)+1
        require(len(rows) == r and set(rows.values()) == {r}, "bad primary fibres")


def parse(log, table):
    prefix = re.search(r"^q 499 .* head \[(\d+),(\d+)\] raw (\d+) live (\d+) ", log, re.M)
    head = re.search(r"^total upper through (\d+) (\d+)/(\d+)$", log, re.M)
    orbit = re.search(r"^unit shift envelope (\d+) / (\d+) at (\d+) (\d+)$", log, re.M)
    stage7 = re.search(r"^q 7 .* head \[\d+,(\d+)\]", log, re.M)
    require(prefix and head and orbit and stage7, "incomplete conditional replay")
    require(int(stage7[1]) == 1_674_224_082_869_632, "conditional stage 7 gate mismatch")
    require((int(prefix[3]), int(prefix[4])) == (224805, 65338), "census mismatch")
    require(int(head[1]) == END and int(head[3]) == int(orbit[2]) == S,
            "wrong range or scale")
    h, envelope = int(head[2]), int(orbit[1])
    finite, infinite = suffix_bound(table, envelope, END)
    components = (h, envelope, finite, infinite)
    upper = h+finite+infinite
    print("conditional 71 integer components:", components)
    print(f"conditional 71 upper bound: {upper}/{S}; reserve: {S-upper}/{S}")
    require(components == EXPECTED, "conditional replay regression mismatch")
    require(upper < S, "no strict conditional 71 certificate")
    return upper


def eligible_two_exception_rows(schedule, limit, minimum_weight):
    # First screen orders by weight, then strip primes of proper order and
    # the possible full-order prime before trial-dividing the small residuals.
    eligible = {}
    for e in range(1, limit+1):
        fs = tuple(prime_divisors(e))
        w = Fraction(1, e)
        for r in fs:
            if r >= 5:
                w *= Fraction(100, 100-schedule.get(r, 30))
        if w >= minimum_weight:
            eligible[e] = w, fs
    require((len(eligible), max(eligible)) == (1264, 1925), "weight census mismatch")
    base = [0]+[gcd((1 << e)-1, 3**e-1) for e in range(1, max(eligible)+1)]
    rows = []
    live_orders = 0
    for e, (w, fs) in eligible.items():
        g = base[e]
        for removed in (e+1, *(base[e//r] for r in fs)):
            while (d := gcd(g, removed)) > 1:
                g //= d
        live_orders += g>1
        for p in prime_divisors(g):
            require(p-1 > e and (p-1)%e == 0 and exact_order(e, p),
                    "bad residual prime")
            rows.append((p,e,w))
    require((live_orders, len(rows), len({p for p, _, _ in rows}),
             max(e for _, e, _ in rows), max(p for p, _, _ in rows))
            == (141, 145, 145, 1595, 119191), "two-exception prime census mismatch")
    # Reconstruct the joint order independently, prime first, from the
    # top of the ambient group. The GCD residuals prove the global p cap.
    check = []
    for p in primes(119191):
        e = p-1
        for r in prime_divisors(p-1):
            while e%r == 0 and all(pow(g, e//r, p) == 1 for g in (2, 3)):
                e //= r
        if e < p-1 and e in eligible:
            check.append((p, e, eligible[e][0]))
    require(sorted(rows) == sorted(check), "independent prime-first census mismatch")
    return rows


def two_exception_gate(conditional_upper, schedule):
    # From the unit-shift verifier, with its single-line corrections.
    plain = BASELINE[0]+BASELINE[2]+BASELINE[3]
    line23, line47 = 9_971_685_603_074_600, 9_794_970_318_103_465
    cutoff = Fraction(7, 250)
    _, _, heavy = single_exception_candidates(cutoff, schedule)
    require([(p, e, j) for p, e, j, _ in heavy] ==
            [(23, 11, 2), (47, 23, 2), (71, 35, 2), (431, 43, 10)],
            "two-exception heavy-order census mismatch")
    other = max(cutoff, heavy[-1][3])
    worst = max(Fraction(plain, S)+other, Fraction(line23, S),
                Fraction(line47, S), Fraction(conditional_upper, S))
    gap = Fraction(69, 50_000)
    require(1-worst >= gap, "insufficient uniform single-exception reserve")
    require(10**4 <= 5*7**4, "invalid fourth-power cap")
    limit = 7993
    power = (Fraction(7, 6)/gap)**4
    require(limit**3 <= power < (limit+1)**3, "order cutoff mismatch")
    rows = eligible_two_exception_rows(schedule, limit, Fraction(6, 7)*gap)
    deleted = {23: (line23, 11), 47: (line47, 23), 71: (conditional_upper, 7)}

    def directional(first, second):
        p = first[0]
        _, e, v = second
        if p not in deleted:
            return True  # handled by the unmodified symmetric test
        bound, r = deleted[p]
        return Fraction(bound, S)+v*(Fraction(r, r-1) if e%r == 0 else 1) >= 1

    pairs = [(a, b) for a, b in combinations(rows, 2)
             if Fraction(plain, S)+a[2]+b[2] >= 1 and
             directional(a, b) and directional(b, a)]
    print(f"exactly two exceptions: both joint orders must be <= {limit}")
    print("GCD census: 145 eligible primes at 141 orders (max order 1595)")
    require(len(pairs) == 309, "two-exception pair census mismatch")
    print(f"candidate pairs after necessary mass tests: {len(pairs)}")
    return len(pairs)


def main(binary):
    check_exception()
    table = tuple(primes(N))
    require(len(table) == 1_077_869, "unexpected sieve census")
    schedule = validated_schedule(table)
    require(Fraction(100, 100-schedule[5])/5 == Fraction(20, 71),
            "wrong density bound for the trigger")
    args = [str(Path(binary).resolve()), str(LONG_CENSUS), str(END), "4",
            "29", "20", "5", str(SCHEDULE), str(CENSUS_LAST_STAGE),
            str(SHORT_CENSUS), "0", "30", "unit-shifts", "conditional71"]
    log = subprocess.run(args, check=True, text=True, stdout=subprocess.PIPE).stdout
    two_exception_gate(parse(log, table), schedule)


if __name__ == "__main__":
    require(len(sys.argv) == 2, "pass the compiled wheel executable")
    main(sys.argv[1])
