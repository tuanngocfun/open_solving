#!/usr/bin/env python3
"""Cross-check rounding by grouping hits by reciprocal denominator, using integer bounds."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hits", type=Path)
    parser.add_argument("summary", type=Path)
    args = parser.parse_args()
    source = json.loads(args.summary.read_text())["primes_q"]
    counts, oddcounts, slopes = defaultdict(Counter), defaultdict(Counter), defaultdict(dict)
    seen = set()
    for line in args.hits.read_text().splitlines():
        if not line.startswith("H "):
            continue
        _, q, p, e, slope = line.split()
        q, p, e, slope = map(int, (q, p, e, slope))
        if (q,p) in seen or e % (q*q) or (p-1)%e or not (0 <= slope < q*q) or slope%q not in (0,1):
            raise ValueError("invalid or duplicate hit")
        seen.add((q,p))
        den=e//(q*q)
        counts[q][den] += 1
        if e%2:
            oddcounts[q][den] += 1
        slopes[q][slope] = min(den, slopes[q].get(slope, den))
    # Grouped sums, using an independently chosen 10^27 grid.
    S, R = 10**27, 10**9
    def bracket(counter):
        lo = sum((S*n)//d for d,n in counter.items())
        hi = sum((S*n+d-1)//d for d,n in counter.items())
        return Fraction(lo, S), Fraction(hi, S)
    def ceil(f):
        return -((-f.numerator)//f.denominator)
    def floor(f):
        return f.numerator//f.denominator
    discrepancies = []
    for q in sorted(counts):
        a = source[str(q)]
        k1 = sum((Fraction(1,d) for d in slopes[q].values()), Fraction(0,1))
        klo,khi=bracket(counts[q]); olo,ohi=bracket(oddcounts[q])
        if len(slopes[q]) != 2*q or k1 != Fraction(int(a["k1_exact_num"]),int(a["k1_exact_den"])):
            raise ValueError("K1 mismatch")
        kceil=ceil(khi*R); ofloor=floor(olo*R); oceil=ceil(ohi*R)
        if kceil != ceil(klo*R) or ofloor != floor(ohi*R) or oceil != ceil(olo*R):
            raise ValueError("rounding ambiguous")
        if kceil != a["kinf_ceil_1e9"] or floor(klo*R)!=a["kinf_floor_1e9"] or ceil(k1*R)!=a["k1_ceil_1e9"]:
            raise ValueError("K1 or Kinf rounding mismatch")
        gap1=floor((1-k1/Fraction(q-1))*R)
        gapall=floor((Fraction(1)-khi/Fraction(q-1))*R)
        if gap1!=a["farkas_gap_floor_1e9"]:
            raise ValueError("gap K1 mismatch")
        if ofloor!=a["odd_floor_1e9"]:
            discrepancies.append((q,ofloor,a["odd_floor_1e9"]))
        print(q, sum(counts[q].values()), sum(oddcounts[q].values()), ceil(k1*R), kceil, ofloor, oceil, gap1, gapall)
    print("odd_floor_discrepancies", discrepancies)

if __name__=="__main__":
    main()
