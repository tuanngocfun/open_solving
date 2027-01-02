#!/usr/bin/env python3
"""Cross-check accepted Wave67 affine operations with independent reductions."""
import importlib.util
import json
import math
import sys
from itertools import product
from pathlib import Path

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def reduce(P, p):
    return None if P is None else tuple(x % p for x in P)

def add_prime(P,Q,a,p):
    if P is None:
        return Q
    if Q is None:
        return P
    x,y=P
    u,v=Q
    if x==u:
        if (y+v)%p==0:
            return None
        require(y==v, "inconsistent prime-field points")
        numerator, denominator=3*x*x+a,2*y
    else:
        numerator, denominator=v-y,u-x
    slope=numerator*pow(denominator,-1,p)%p
    z=(slope*slope-x-u)%p
    return z,(slope*(x-z)-y)%p

def mul_prime(k,P,a,p):
    Q=None
    for _ in range(k):
        Q=add_prime(Q,P,a,p)
    return Q

def main():
    require(len(sys.argv)==2,"Usage: check_ecpp_crt.py verify_ecpp_strict_w67.py")
    spec=importlib.util.spec_from_file_location("w67",Path(sys.argv[1]))
    w=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(w)
    counts=[0,0,0,0]
    for p,r in ((5,7),(5,11),(7,11)):
        N=p*r
        for a,b in ((0,3),(1,1),(2,3),(3,7),(5,7),(7,5),(11,13)):
            if math.gcd(4*a**3+27*b*b,N)!=1:
                continue
            pts=[None]+[(x,y) for x,y in product(range(N),repeat=2) if (y*y-x**3-a*x-b)%N==0]
            for P,Q in product(pts,repeat=2):
                try:
                    R=w.ec_add_strict(P,Q,a,N)
                except ValueError:
                    counts[1]+=1
                    continue
                require(all(reduce(R,l)==add_prime(reduce(P,l),reduce(Q,l),a,l) for l in (p,r)),f"reduction mismatch: {N=} {a=} {b=} {P=} {Q=}")
                counts[0]+=1
            for P in pts:
                for k in range(25):
                    try:
                        R=w.ec_mul_strict_ltr(k,P,a,N)
                    except ValueError:
                        counts[3]+=1
                        continue
                    require(all(reduce(R,l)==mul_prime(k,reduce(P,l),a,l) for l in (p,r)),f"scalar mismatch: {N=} {a=} {b=} {P=} {k=}")
                    counts[2]+=1
    print("Affine pair operations: accepted",counts[0],"rejected nonuniform",counts[1])
    print("Scalar operations: accepted",counts[2],"rejected nonuniform",counts[3])
    print("PASS: every accepted operation reduces exactly to independent prime-field arithmetic")
    # Noncanonical strings (Python's regex $ matches just before a terminal newline).
    require(w.parse_canon_int("123\n","demo")==123,"expected schema counterexample")
    print("Minor canonical-text issue: parse_canon_int accepts terminal newline; use fullmatch. No primality implication.")

if __name__=="__main__":
    main()
