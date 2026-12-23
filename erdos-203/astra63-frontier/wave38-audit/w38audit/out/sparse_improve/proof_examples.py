"""Exact factor-free extension tests; no primality assumptions on wheel survivors."""
from math import gcd, isqrt, prod
from fractions import Fraction

def prime(n): return n>=2 and all(n%p for p in range(2,isqrt(n)+1))
def wheel_product(q, W=(3,5,7,11,13,17,19)):
    ps=[]; h=0
    while len(ps)<q:
        h+=1;p=1+2*q*h
        if all(p == ell or p%ell for ell in W): ps.append(p)
    return prod(ps), ps[-1]
def cert(L0,q):
    if not (prime(q) and q>2 and L0%q):raise ValueError("wrong q")
    P,last=wheel_product(q)
    A=(1<<(q*L0))-1
    Q=gcd(A,3**(q*L0)-1)
    base=gcd((1<<L0)-1,3**L0-1)
    while (d:=gcd(Q,base))>1: Q//=d
    return P>A,P>Q,Q.bit_length(),P.bit_length(),last
def main():
    # Wheel-only power quotient, and sharper actual gcd quotient comparison.
    for L0 in (6,12,18,24):
        q0=next(q for q in range(3,10000) if prime(q) and L0%q and q*q>=3*2**(L0-1))
        cand=[q for q in range(3,min(q0+1,3000)) if prime(q) and L0%q]
        rows=[]
        for q in cand:
            a,b,b1,b2,last=cert(L0,q)
            if a or b:rows.append((q,a,b,b1,b2,last))
        pmin=next((r for r in rows if r[1]),None)
        gmin=next((r for r in rows if r[2]),None)
        print("L0",L0,"old threshold first prime",q0,"min wheel-power",pmin,"min gcd-wheel",gmin)
        print("all scanned gcd successes",len(rows),"/",len(cand))
    # Exact integer base/induction for uniform M=15 bound, q>=1000.
    if 9**1000 < 8**1000 * (2000**8): raise AssertionError("induction base")
    # (1+1/q)^8 <= (1+1/1000)^8 < 9/8
    if 8*1001**8 >= 9*1000**8: raise AssertionError("induction step")
    print("uniform q>=1000: q^2 >= (33/40)*2^L0 suffices; checked power ratio")
if __name__=="__main__":main()
