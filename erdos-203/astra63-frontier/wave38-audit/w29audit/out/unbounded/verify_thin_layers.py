#!/usr/bin/env python3
"""Pure integer/Fraction local certificates; no bare asserts, floats, or network."""
from fractions import Fraction as F
from math import factorial, isqrt
from collections import defaultdict
from pathlib import Path
import json,sys

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def log_unit_interval(x,N=30):
    need(1<=x<=2, "series range")
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/ (2*j+1) for j in range(N)), F(0))
    hi=lo+2*z**(2*N+1)/((2*N+1)*(1-z*z))
    return lo,hi

def log_int_interval(n,N=30):
    need(type(n) is int and n>=1,"positive integer")
    k=n.bit_length()-1
    l2,u2=log_unit_interval(F(2),N)
    l,u=log_unit_interval(F(n,1<<k),N)
    return k*l2+l,k*u2+u

def thin_gate(q,B,V):
    h=sum((F(1,v) for v in range(1,V+1)),F(0))
    t=B*(B+1)//2
    lq,_=log_int_interval(q)
    _,u2=log_int_interval(2)
    return lq>=t*h*u2

def factors(n):
    r=2
    while r*r<=n:
        if n%r==0:
            v=0
            while n%r==0: n//=r;v+=1
            yield r,v
        r+=1
    if n>1: yield n,1

def primes(n):
    for p in range(2,n+1):
        if all(p%d for d in range(2,isqrt(p)+1)): yield p

def joint_order(p):
    n=p-1
    for r,v in factors(n):
        for _ in range(v):
            if n%r==0 and pow(2,n//r,p)==pow(3,n//r,p)==1:n//=r
            else:break
    return n

def layers(rows):
    a=defaultdict(list)
    for p,e in rows:
        for q,v in factors(e): a[q].append((p,e,v))
    return a

def audit(rows, label):
    need(len(rows)==len({p for p,e in rows}), "duplicate prime")
    need(all(e>=1 and p>e and p<6**isqrt(e) for p,e in rows), "height or order range")
    z=layers(rows); tests=0; analytic=0; exact=0
    for q, r in z.items():
        B=max(e//q**v for p,e,v in r)
        V=max(v for p,e,v in r)
        mass=sum((F(1,q**v) for p,e,v in r),F(0))
        gate=thin_gate(q,B,V);tests+=1
        if gate:
            analytic+=1
            need(mass<1, f"analytic/exact contradiction q={q}")
        exact+=int(mass<1)
    print(f"{label}: rows={len(rows)} q_layers={tests} analytical_peelable={analytic} exact_peelable={exact}")
    return tests

def main():
    exp_lower=sum((F(224,125)**k/F(factorial(k)) for k in range(15)),F(0))
    need(exp_lower>6,"log6 rational bound")
    rt2=F(1414214,1000000)
    need(rt2*rt2>2 and 3*F(224,125)*(4+4*rt2)<52,"diagonal constant")
    for q,B,V,ans in [(101,1,100,True),(29,1,100,False),(1009,2,4,True),(101,2,4,True),(101,3,4,False)]:
        # The q101,B2,V4 threshold is 6.25*log2 < log101; all examples exact.
        need(thin_gate(q,B,V)==ans, (q,B,V,ans))
    print("5 integer-certificate gates PASS; diagonal constant certified")
    r=[(p,joint_order(p)) for p in primes(20_000) if p>3]
    audit(r,"independently generated p<=20000")
    if len(sys.argv)>1:
        a=json.loads(Path(sys.argv[1]).read_text())["verified_primes_40k_225k"]
        audit([(int(p),int(e)) for p,e in a],"archived order 40k..225k (identity diagnostic)")
    print("PASS")

if __name__=="__main__": main()
