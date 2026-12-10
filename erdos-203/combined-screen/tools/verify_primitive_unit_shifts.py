"""Replay the sharper full-order certificate and its single-exception corollary."""
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import re
import subprocess
import sys

from verify_primitive_full_order_tail import (
    CENSUS_LAST_STAGE, LONG_CENSUS, N, Q, S, SCHEDULE, SHORT_CENSUS,
    primes, require, suffix_bound, validated_schedule,
)

END = 997
BASE_HI = 5_694_449_847_790_960
EXPECTED = (9_187_214_232_445_185, 1_832_097_997_297_291_055,
            516_401_136_014_071, 2_368_138_303_703)


def prime_divisors(n):
    for r in range(2, isqrt(n)+1):
        if r*r > n:
            break
        if n % r == 0:
            yield r
            while n % r == 0:
                n //= r
    if n > 1:
        yield n


def exact_order(e, p):
    return (all(pow(a, e, p) == 1 for a in (2, 3))
            and not any(all(pow(a, e//r, p) == 1 for a in (2, 3))
                        for r in prime_divisors(e)))


def single_exception_candidates(reserve, schedule):
    # lambda_r <= sqrt(r) for every r >= 5. Thus w(e) <= 1/sqrt(e).
    require(reserve > 0 and max(schedule.values()) <= 30, "invalid reserve/schedule")
    limit = (1/reserve**2).__floor__()
    heavy = {}
    for e in range(1, limit+1):
        weight = F(1, e)
        for r in prime_divisors(e):
            if r >= 5:
                weight *= F(100, 100-schedule.get(r, 30))
        if weight >= reserve:
            heavy[e] = weight
    candidates = []
    for e, weight in heavy.items():
        for p in prime_divisors(gcd(2**e-1, 3**e-1)):
            if p > 3 and p-1 > e and exact_order(e, p):
                require((p-1) % e == 0, "joint order does not divide p-1")
                candidates.append((p, e, (p-1)//e, weight))
    return limit, heavy, candidates


def line_deletion_bounds(log, cover_up):
    # Upward bounds for the current-stage and later *charged majorants*.
    stages = {int(q): (int(lo), int(hi)) for q, lo, hi in
              re.findall(r"^q (\d+) .* head \[(\d+),(\d+)\]", log, re.M)}
    bounds = {}
    for q, previous in [(11, 7), (23, 19)]:
        scale = F(q, q-1)
        current = stages[q][1]-stages[previous][0]
        later = cover_up-BASE_HI-stages[q][0]
        require(current >= 0 and later >= 0, "inconsistent stage intervals")
        bound = F(cover_up+(scale**2-1)*current+(scale-1)*later, S)
        bounds[q] = (bound*S).__ceil__()
    return bounds


def main(binary):
    table = tuple(primes(N))
    require(len(table) == 1_077_869, "unexpected sieve census")
    schedule = validated_schedule(table)
    args = [str(Path(binary).resolve()), str(LONG_CENSUS), str(END), "4",
            "29", "20", "5", str(SCHEDULE), str(CENSUS_LAST_STAGE),
            str(SHORT_CENSUS), "0", "30", "unit-shifts"]
    log = subprocess.run(args, check=True, text=True, stdout=subprocess.PIPE).stdout
    check_replay(log, table, schedule)


def check_replay(log, table, schedule):
    head = re.search(r"^q 499 .* head \[\d+,(\d+)\] raw (\d+) live (\d+) ", log, re.M)
    total = re.search(r"^total upper through (\d+) (\d+)/(\d+)$", log, re.M)
    envelope = re.search(r"^unit shift envelope (\d+) / (\d+) at (\d+) (\d+)$", log, re.M)
    require(head and total and envelope, "incomplete wheel replay")
    require((int(head[1])+BASE_HI, int(head[2]), int(head[3])) ==
            (8_943_889_004_910_840, 224805, 65338), "weighted head regression mismatch")
    require(int(total[1]) == END and int(total[3]) == int(envelope[2]) == S,
            "wrong scale or range")
    head_up = int(total[2])
    shift_up = int(envelope[1])
    finite, infinite = suffix_bound(table, shift_up, END)
    require((head_up, shift_up, finite, infinite) == EXPECTED, "shift replay regression mismatch")
    cover_up = head_up+finite+infinite
    reserve = F(S-cover_up, S)
    limit, heavy, candidates = single_exception_candidates(reserve, schedule)
    require((limit, len(heavy), max(heavy)) == (1156, 43, 55), "heavy-order census mismatch")
    require([(p, e, j) for p, e, j, _ in candidates] ==
            [(23, 11, 2), (47, 23, 2), (71, 35, 2)], "exception census mismatch")
    print(f"unit shift envelope: {shift_up}/{S} at {envelope[3]} {envelope[4]}")
    print(f"head: {head_up}; finite suffix: {finite}; infinite suffix: {infinite}")
    print(f"sharper full-order bound: {cover_up}/{S}; reserve: {reserve}")
    print(f"checked e <= {limit}; {len(heavy)} heavy orders, max {max(heavy)}")
    print(f"single non-full-order candidates before line deletion: {candidates}")
    bounds = line_deletion_bounds(log, cover_up)
    require(bounds == {11: 9_971_685_603_074_600, 23: 9_794_970_318_103_465}
            and all(up < S for up in bounds.values()), "line-deletion gate failed")
    print(f"line-deletion upper numerators at denominator {S}: {bounds}")
    print("sole possible non-full-order prime: p=71 (e=35, index 2)")


if __name__ == "__main__":
    require(len(sys.argv) == 2, "pass the compiled wheel executable")
    main(sys.argv[1])
