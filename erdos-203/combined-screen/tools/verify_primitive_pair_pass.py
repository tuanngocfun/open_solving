"""One bounded projection pass over the 309 surviving two-exception pairs."""
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re
import subprocess
import sys

from verify_primitive_full_order_tail import (
    CENSUS_LAST_STAGE, LONG_CENSUS, N, S, SCHEDULE, SHORT_CENSUS,
    primes, require, suffix_bound, validated_schedule,
)
from verify_primitive_unit_shifts import END, EXPECTED as BASELINE, exact_order, prime_divisors
from verify_primitive_conditional71 import (
    EXPECTED as COND71, eligible_two_exception_rows,
)

LINE23 = 9_971_685_603_074_600
LINE47 = 9_794_970_318_103_465
ONE71 = COND71[0]+COND71[2]+COND71[3]
BASE = BASELINE[0]+BASELINE[2]+BASELINE[3]
BASE_ONLY = 5_694_449_847_790_960
PROJECT43 = (9_191_472_809_020_063, 1_835_511_073_020_830_292,
             517_363_156_703_842, 2_372_549_986_575)
TRACE_SHA = {
    0: "4eb035dcfff739f598f3768d100fd43b655dda503521ff3908fe5b8ed82acdf7",
    43: "8664b34de6a73419e83b9ca26d42b6dcd4490f98096d4c0200ecd7fa465f5a4e",
}


@dataclass
class Replay:
    total: F
    stages: dict
    tail: F


def read_replay(log, table, projection):
    require(re.search(rf"^pair trace projection {projection}$", log, re.M),
            "wrong replay mode")
    trace = '\n'.join(re.findall(r"^q \d+ .*$", log, re.M))
    require(sha256(trace.encode()).hexdigest() == TRACE_SHA[projection],
            "stage trace regression mismatch")
    head = re.search(r"^total upper through 997 (\d+)/(\d+)$", log, re.M)
    envelope = re.search(r"^unit shift envelope (\d+) / (\d+)", log, re.M)
    require(head and envelope and int(head[2]) == int(envelope[2]) == S,
            "incomplete replay or wrong scale")
    data = [(int(q), int(lo), int(hi), int(raw), int(live)) for q, lo, hi, raw, live in
            re.findall(r"^q (\d+) .* head \[(\d+),(\d+)\] raw (\d+) live (\d+)", log, re.M)]
    require([row[0] for row in data] == [p for p in table if p <= END],
            "incomplete stage trace")
    require(data[-1][3:] == (224805, 65338) and
            BASE_ONLY+data[-1][2] == int(head[1]), "stage census or head mismatch")
    low_previous = 0
    stages = {}
    for q, lo, hi, _, _ in data:
        require(low_previous <= lo <= hi, "malformed charge interval")
        stages[q] = F(hi-low_previous, S)
        low_previous = lo
    finite, infinite = suffix_bound(table, int(envelope[1]), END)
    parts = (int(head[1]), int(envelope[1]), finite, infinite)
    require(parts == (PROJECT43 if projection else BASELINE), "replay regression mismatch")
    print(f"projection {projection} integer components: {parts}")
    return Replay(F(parts[0]+finite+infinite, S), stages, F(finite+infinite, S))


def surviving_pairs(schedule):
    rows = eligible_two_exception_rows(schedule, 7993, F(6, 7)*F(69, 50_000))
    deleted = {23: (LINE23, 11), 47: (LINE47, 23), 71: (ONE71, 7)}

    def not_excluded_by_prior(first, second):
        if first[0] not in deleted:
            return True
        upper, r = deleted[first[0]]
        return F(upper, S)+inflate(second, {r: 1}) >= 1

    pairs = [(a, b) for a, b in combinations(sorted(rows), 2)
             if F(BASE, S)+a[2]+b[2] >= 1 and
             not_excluded_by_prior(a, b) and not_excluded_by_prior(b, a)]
    require(len(pairs) == 309, "input pair census mismatch")
    return pairs


def deletion_caps(projections):
    return {r: F(r, r-n) for r, n in projections.items()}


def inflate(row, projections):
    e, w = row[1:]
    for r, c in deletion_caps(projections).items():
        if e % r == 0:
            w *= c
    return w


def extra_charge(replay, projections, after7_multiplier=F(1)):
    caps = deletion_caps(projections)
    increase = F(0)
    prefix_cap = F(1)
    for q, m in replay.stages.items():
        c = caps.get(q, F(1))
        increase += (prefix_cap*c*c-1)*m
        prefix_cap *= c
    # If a projection is beyond END, c^2 is safe for the entire suffix.
    # If every projection is in the head this uses exactly the final product.
    for r, c in caps.items():
        if r > END:
            prefix_cap *= c*c
    increase += (prefix_cap-1)*replay.tail
    return after7_multiplier*increase


def options(a, b, base, project43):
    f = [tuple(r for r in prime_divisors(row[1]) if r >= 5) for row in (a, b)]
    for r, s in product((0, *f[0]), (0, *f[1])):
        proj = {}
        for q in (r, s):
            if q:
                proj[q] = proj.get(q, 0)+1
        bound = base.total+extra_charge(base, proj)
        bound += (0 if r else inflate(a, proj))+(0 if s else inflate(b, proj))
        yield bound, f"uniform projections: {r},{s}"

    for i, (first, second) in enumerate(((a, b), (b, a))):
        if first[1]%43 == 0:
            yield project43.total+inflate(second, {43: 1}), f"project 43 for {first[0]}"
            for r in f[1-i]:
                if r != 43:
                    yield (project43.total+extra_charge(project43, {r: 1}),
                           f"project 43 for {first[0]}, project {r} for {second[0]}")
        if first[1]%35 == 0:
            yield F(ONE71, S)+inflate(second, {7: 1}), f"conditional 5-to-7 for {first[0]}"
            for r in f[1-i]:
                if r > 7:
                    yield (F(ONE71, S)+extra_charge(base, {r: 1}, F(7, 6)),
                           f"conditional 5-to-7 for {first[0]}, project {r} for {second[0]}")


def base_leaf_saving(p, e):
    if any(r >= 5 for r in prime_divisors(e)):
        return F(0)
    # All these small rows occur in the certified original base forest.
    anchors = [q for q in primes(65) if set(prime_divisors(q-1)) <= {2, 3}
               and exact_order(q-1, q)]
    require(anchors == [5, 7, 13, 17, 19, 37], "base anchor census mismatch")

    def direction(prime, order, r):
        a, b = (pow(g, order//r, prime) for g in (2, 3))
        return next(j for j in range(r) if pow(a, j, prime) == b) if a != 1 else r

    return max((F(1, e*(q-1)) for q in anchors if all(
        direction(p, e, r) != direction(q, q-1, r)
        for r in (2, 3) if e%r == 0 and (q-1)%r == 0)), default=F(0))


def screen(base, project43, schedule, report):
    data = []
    for a, b in surviving_pairs(schedule):
        best, method = min(options(a, b, base, project43))
        saving = base_leaf_saving(*a[:2])+base_leaf_saving(*b[:2])
        if saving:
            best -= saving
            method += " + base-forest leaves"
        data.append((a[0], b[0], a[1], b[1], best < 1, best, method))
    unresolved = [r for r in data if not r[4]]
    require(len(unresolved) == 64 and all(431 not in r[:2] for r in unresolved),
            "pair-pass regression mismatch")
    print(f"excluded {len(data)-len(unresolved)} / {len(data)}; unresolved {len(unresolved)}")
    if unresolved:
        near = min(unresolved, key=lambda row: row[5])
        far = max(unresolved, key=lambda row: row[5])
        print(f"unresolved best/worst bounds: {near[:2]} {near[5]}; {far[:2]} {far[5]}")
    with report.open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['p1','p2','e1','e2','excluded','exact_upper','method'])
        w.writerows(data)
    return data


def main(binary, report):
    table = tuple(primes(N))
    require(len(table) == 1_077_869, "unexpected prime census")
    schedule = validated_schedule(table)
    args = [str(Path(binary).resolve()), str(LONG_CENSUS), str(END), "4",
            "29", "20", "5", str(SCHEDULE), str(CENSUS_LAST_STAGE),
            str(SHORT_CENSUS), "0", "30", "unit-shifts", "pair-trace"]

    def replay(extra, projection):
        out = subprocess.run(args+extra, check=True, text=True, stdout=subprocess.PIPE)
        return read_replay(out.stdout, table, projection)

    return screen(replay([], 0), replay(["project43"], 43), schedule, Path(report))


if __name__ == "__main__":
    require(len(sys.argv) == 3, "pass the compiled wheel executable and a report CSV")
    main(*sys.argv[1:])
