#!/usr/bin/env python3
"""Exact direct checks of a half-slope local cover family, proof in README.

An infinite family can include composite odd moduli (an additive-ring cover).
These tests check every odd q through 101, not just primes.
"""


def check(cond,msg):
    if not cond:
        raise RuntimeError(msg)


def posneg(q,lo,hi):
    return {sign*x % q for sign in (1,-1) for x in range(lo,hi+1)}


def construct(q,t):
    check(q%2==1 and q>=5,"q must be odd and >=5")
    s=(q-1)//2
    check(1<=t<s,"t out of range")
    A=posneg(q,1,s-t+1)
    B={x%q for x in range(-t,t+1)}
    C={x%q for x in range(1-t,t)} | {s, q-s}
    D=posneg(q,t//2+1,s-(t+1)//2)
    return A,B,C,D


def verify(q,t):
    s=(q-1)//2
    A,B,C,D=construct(q,t)
    m=(q+1)//2
    check(tuple(map(len,(A,B,C,D)))==(2*(s-t+1),2*t+1,2*t+1,2*(s-t)),"bad size")
    needed={(x+m*y)%q for x in A for y in B if (x+y)%q not in C}
    check(needed==D,"uncovered or unnecessary D entry")
    check(all(sum(S)%q == 0 for S in (A,B,C,D)),"not normalized")
    check(2*q-len(A)-len(B)+len(C)+len(D)==2*q-2,"bad total line count")
    return len(A)*len(B)


def main():
    trials=0
    points=0
    for q in range(5,102,2):
        for t in range(1,(q-1)//2):
            points+=verify(q,t)
            trials+=1
    for q in (17,19):
        t=5
        A,B,C,D=construct(q,t)
        print(f"q={q} m={(q+1)//2} t={t} shape={tuple(map(len,(A,B,C,D)))} witness={tuple(tuple(sorted(S)) for S in (A,B,C,D))}")
        print(f"dual_shape={(q-len(C),q-len(D),q-len(A),q-len(B))}")
    print(f"{trials} parameter pairs over all odd q<=101, {points} grid incidences, PASS")


if __name__ == "__main__":
    main()
