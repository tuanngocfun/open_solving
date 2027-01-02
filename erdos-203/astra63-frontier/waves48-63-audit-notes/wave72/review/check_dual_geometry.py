#!/usr/bin/env python3
"""Independent finite geometric cross-check; no prime-census reconstruction."""
from fractions import Fraction
from pathlib import Path
import argparse
import json
from math import gcd, lcm

def need(condition, message):
    if not condition:
        raise RuntimeError(message)

def floors(f, scale=10**9):
    return (f.numerator*scale)//f.denominator

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("summary", type=Path)
    data=json.loads(ap.parse_args().summary.read_text())
    total=0
    for qs, rec in data["primes_q"].items():
        q=int(qs)
        E=[(u,v) for u in range(q) for v in range(q)
           if u and (u+v)%q]
        need(len(E)==(q-1)**2,"escape count")
        # Every projective affine line in the origin fiber, not merely G1/G2.
        all_max=0
        for a,b in [(1,b) for b in range(q)]+[(0,1)]:
            for c in range(q):
                hits=sum((a*u+b*v-c)%q==0 for u,v in E)
                need(hits<=q-1,"line bound")
                all_max=max(all_max,hits)
                total+=1
        need(all_max==q-1,"sharp max")
        # Representative e at each depth; enumerate exact compatible lifts.
        for e in [2, 3*q, 2*q*q]:
            Q=q*q
            d=gcd(Q,e)
            L=lcm(Q,e)
            for a,b in [(1,0),(1,1),(0,1),(q,1)]:
                for c in (0,1,q):
                    for x,y in [(q*u,q*v) for u,v in E[:3]]:
                        h=sum((a*(x+Q*i)+b*(y+Q*j)-c)%e==0
                              for i in range(L//Q) for j in range(L//Q))
                        expected=Fraction(d,e) if (a*x+b*y-c)%d==0 else Fraction(0)
                        need(Fraction(h,(L//Q)**2)==expected,"lift density")
        k=Fraction(int(rec["k1_exact_num"]),int(rec["k1_exact_den"]))
        exact_k1_gap=1-k*Fraction(1,q-1)
        allgap=1-Fraction(rec["kinf_ceil_1e9"],10**9*(q-1))
        need(floors(exact_k1_gap)==rec["farkas_gap_floor_1e9"],"K1 gap")
        need(allgap>0,"all-hits conditional gap")
        print(q, "escape_points", len(E), "line_max",all_max,
              "k1_gap_floor",floors(exact_k1_gap),
              "all_gap_conditional_floor",floors(allgap))
    print("PASS", total,"affine lines and 648 representative compatible lift cases")

if __name__=="__main__":
    main()
