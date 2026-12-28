"""Exact finite order certificate; no external dependencies; run with python3 -B -O."""
from fractions import Fraction as F
from math import gcd, isqrt
import json
from pathlib import Path

CONFIG = [(5,311), (7,879), (11,2923), (13,9933), (17,12026), (19,14772)]
def require(ok, why):
    if not ok:
        raise ValueError(why)

def prime(p):
    return (type(p) is int and p >= 2 and
            all(p % k for k in range(2,isqrt(p)+1)))

def factors(e):
    return [r for r in range(2,e+1) if e%r == 0 and prime(r)]

def ceil(f):
    return (f.numerator+f.denominator-1)//f.denominator

cert = json.loads(Path(__file__).with_name("low_order_certificate.json").read_text())
require([(r["q"],r["cutoff"]) for r in cert]==CONFIG,"config")
count = 0
for row in cert:
    q,X = row["q"], row["cutoff"]
    Q = q*q
    require([e for e,_ in row["orders"]] == list(range(Q,X,Q)), "order range")
    primes = {}
    for e, fac in row["orders"]:
        count += 1
        g = gcd(pow(2,e)-1,pow(3,e)-1)
        computed = 1
        require(len({p for p,_ in fac})==len(fac),"duplicate factor")
        for p,a in fac:
            require(2 <= p <= 50000000 and prime(p), "prime")
            require(type(a) is int and a>=1,"multiplicity")
            computed *= p**a
            order=e
            for r in factors(e):
                while order%r==0 and pow(2,order//r,p)==1 and pow(3,order//r,p)==1:
                    order//=r
            if order%Q:
                continue
            first, second = pow(2,order//Q,p),pow(3,order//Q,p)
            slope = None
            if pow(first,q,p)!=1:
                hits=[s for s in range(Q) if pow(first,s,p)==second]
                require(len(hits)==1,"slope")
                slope=hits[0]
            item=(order,slope)
            require(p not in primes or primes[p]==item,"order consistency")
            primes[p]=item
        require(computed==g,"factor product")
    t=(X+Q-1)//Q
    good = sorted([(p,e,s) for p,(e,s) in primes.items() if s is not None and s%q in (0,1)])
    require(all(e//Q<t for e,_ in primes.values()),"threshold")
    for name, arr in [("G1+G2",[e//Q for _,e,_ in good]),("ANY_DEPTH2",[e//Q for e,_ in primes.values()])]:
        arr.sort()
        C = sum((F(1,k) for k in arr), F(0))
        B = sum((F(1,k) for k in arr[:2*q]), F(0)) + max(0,2*q-len(arr))*F(1,t)
        require(C < q-1, "dual count premise")
        dual_min = len(arr)+ceil((q-1-C)*t)
        require(B < q-1,"dual obstruction at 2q")
        if name=="G1+G2":
            require(B < 1,"union obstruction at 2q")
        print(f"q={q} {name} low={arr} B_at_2q={B} K_min_dual={dual_min}")
    print(f"q={q} G1+G2 prime/order/slope tuples={good}; omitted orders >= {Q*t}")
print(f"PASS all {count} exact gcd factorizations")
