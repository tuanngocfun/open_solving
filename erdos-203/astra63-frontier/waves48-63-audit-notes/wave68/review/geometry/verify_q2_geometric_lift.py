#!/usr/bin/env python3
"""Direct exact check of a sharp q² geometric lift, not an arithmetic prime realization."""
from math import isqrt


def prime(q):
    return q>=2 and all(q%d for d in range(2,isqrt(q)+1))


def check(cond,msg):
    if not cond:
        raise RuntimeError(msg)


def main():
    cases=points=escapes=0
    for q in range(5,32):
        if not prime(q):
            continue
        s=(q-1)//2;Q=q*q;m=(q+1)//2
        groups=[({(-q*b*y)%Q for b in range(q)}, {(-y-q*b*y)%Q for b in range(q)}) for y in range(Q)]
        for t in range(1,s):
            A={sg*x%q for sg in (1,-1) for x in range(1,s-t+2)}
            B={y%q for y in range(-t,t+1)}
            C={z%q for z in range(1-t,t)}|{s,q-s}
            D={sg*x%q for sg in (1,-1) for x in range(t//2+1,s-(t+1)//2+1)}
            F0=set(range(q))-A-{0};F1=set(range(q))-B;F2=C-{0};F3=D
            check(sum(map(len,(F0,F1,F2,F3)))==2*q-4,(q,t,'depth-one count'))
            escaped=0
            for y,(g1,g2) in enumerate(groups):
                y0=y%q
                for x in range(Q):
                    x0=x%q
                    hit=x0 in F0 or y0 in F1 or (x0+y0)%q in F2 or (x0+m*y0)%q in F3 or x in g1 or x in g2
                    if not hit:
                        check(x0==y0==0,(q,t,x,y,'nonorigin escape'))
                        check((x//q)%q!=0 and ((x+y)//q)%q!=0,(q,t,x,y,'wrong escape pattern'))
                        escaped+=1
            check(escaped==(q-1)**2,(q,t,'escape count',escaped))
            cases+=1;points+=Q*Q;escapes+=escaped
        print(f'prime={q}: cases={s-1} lines={4*q-4} origin-only escapes/case={(q-1)**2} PASS')
    print(f'EXACT_Q2_LIFT cases={cases} grid_points={points} escapes={escapes} PASS')

if __name__=='__main__':
    main()
