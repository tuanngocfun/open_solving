"""Close the tail of the mod-840 full-order certificate using integer bounds.

Compile verify_primitive_residue_wheel.cpp, then pass the binary as argv[1].
The frozen schedule is validated independently and supplied to the binary.
"""
from fractions import Fraction as F
from pathlib import Path
import re
import subprocess
import sys

from verify_primitive_stage_gap import K, N, S, ceil, primes, require, tail_growth

HERE = Path(__file__).resolve().parent
SCHEDULE = HERE.parent / "data" / "primitive_weighted_schedule.tsv"
Q = 499
SHORT_CENSUS = 4_000_000
LONG_CENSUS = 16_000_000
CENSUS_LAST_STAGE = 499


def validated_schedule(table):
    pairs = [tuple(map(int, line.split())) for line in SCHEDULE.read_text().splitlines()]
    require([q for q, _ in pairs] == [q for q in table if q <= Q],
            "schedule must contain each prime stage through Q exactly once")
    require(all(1 <= d <= 50 for _, d in pairs), "invalid percentage threshold")
    return dict(pairs)


def suffix_bound(table, envelope, cutoff=Q):
    """Scaled bounds for cutoff < q <= N and q > N, starting at product 1.

    The envelope already contains the earlier-prime product through cutoff.
    """
    require(envelope > 0, "non-positive orbit envelope")
    product, finite = S, 0
    for q in table:
        if q <= cutoff:
            continue
        m = q-1
        # Chosen delta=3/10, charge multiplier 25/21.
        finite += ceil(25*envelope*product, 21*S*m*m)
        den = 7*m*m
        product = ceil(product*(den+10*(3*q-1)), den)
    g = tail_growth()
    k = F(25,21)*F(2,K*N)*g/(1-g/2)
    infinite = ceil(envelope*product*k.numerator, S*k.denominator)
    return finite, infinite


def read_head(log):
    envelope = re.search(r"^orbit envelope (\d+) / (\d+)$", log, re.M)
    head = re.search(r"^total upper through (\d+) (\d+)/(\d+)$", log, re.M)
    require(envelope is not None and head is not None, "incomplete wheel replay")
    require(int(envelope[2]) == int(head[3]) == S and int(head[1]) == Q,
            "wheel scale or stage range mismatch")
    return int(envelope[1]), int(head[2])


def main(binary):
    table = tuple(primes(N))
    require(len(table) == 1_077_869, "unexpected sieve census")
    validated_schedule(table)
    args = [str(Path(binary).resolve()), str(LONG_CENSUS), str(Q), "4",
            "29","20","5",str(SCHEDULE),str(CENSUS_LAST_STAGE),
            str(SHORT_CENSUS),"0","28"]
    log = subprocess.run(args, check=True, text=True, stdout=subprocess.PIPE).stdout
    envelope, head = read_head(log)
    census = re.search(r"^q 499 .* raw (\d+) live (\d+) ", log, re.M)
    require(census is not None and (int(census[1]), int(census[2])) == (224805, 65338),
            "finite wheel census mismatch")
    finite, infinite = suffix_bound(table, envelope)
    print(f"orbit envelope: {envelope} / {S}")
    print(f"through {Q}: {head}; finite suffix: {finite}; analytic suffix: {infinite}")
    print(f"full-order bound: {head+finite+infinite} / {S}")
    require((head, envelope, finite, infinite) ==
            (8943889004910840, 1449762354133843461,
             939170575763649, 2892699398841), "exact replay regression mismatch")
    require(head+finite+infinite < S, "no strict full-order certificate")


if __name__ == "__main__":
    require(len(sys.argv) == 2, "pass the compiled wheel executable")
    main(sys.argv[1])
