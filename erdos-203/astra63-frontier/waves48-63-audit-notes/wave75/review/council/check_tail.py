#!/usr/bin/env python3
"""Independent verification of the eight-order capacity bound, plus a sharper
distinct-congruence and parity capacity. Inputs: pinned low-order certificate."""
from fractions import Fraction
from math import gcd,isqrt,lcm,prod,ceil
from pathlib import Path
import sys,json

def require(x,m):
    if not x: raise ValueError(m)
def prime(p):
    return isinstance(p,int) and p>1 and all(p%d!=0 for d in range(2,isqrt(p)+1))
def divisors(e):
    return sorted({v for d in range(1,isqrt(e)+1) if e%d==0 for v in (d,e//d)})
def order(z,p,e):
    return next(d for d in divisors(e) if pow(z,d,p)==1)
def cap(e,g,tight):
    # In ascending order p_i = 1+j_i e; j_i at least i, or 2i when e odd.
    c=0; product=1
    while True:
        factor=1+e*((c+1)*(1+e%2) if tight else 1)
        if product*factor>g:return c
        product*=factor;c+=1
def verify(cert,width=8):
    rows=json.loads(Path(cert).read_text())
    require([(r['q'],r['cutoff']) for r in rows]==[(5,311),(7,879),(11,2923),(13,9933),(17,12026),(19,14772)],'configuration')
    total=0
    bounds=[]
    for row in rows:
        q,X=row['q'],row['cutoff']; Q=q*q; t=ceil(Fraction(X,Q))
        low={}
        expected=list(range(Q,X,Q))
        require([e for e,_ in row['orders']]==expected,'order coverage')
        for e,factors in row['orders']:
            total+=1
            require(len({p for p,_ in factors})==len(factors),'duplicate p')
            require(all(prime(p) and type(a) is int and a>0 for p,a in factors),'factor')
            require(prod(p**a for p,a in factors)==gcd(2**e-1,3**e-1),'gcd')
            for p,a in factors:
                J=lcm(order(2,p,e),order(3,p,e))
                if J%Q: continue
                k=J//Q
                A=pow(2,k,p);B=pow(3,k,p)
                if pow(A,q,p)==1:continue
                slopes=[s for s in range(Q) if pow(A,s,p)==B]
                require(len(slopes)==1,'slope')
                if slopes[0]%q not in (0,1): continue
                require(low.get(p,k)==k,'low conflict')
                low[p]=k
        both=[]
        for tight in (False,True):
            slots=list(low.values()); caps=[]
            for k in range(t,t+width):
                e=Q*k;G=gcd(2**e-1,3**e-1)
                c=cap(e,G,tight)
                caps.append(c);slots += [k]*c
            slots.sort()
            def mass(K):
                r=min(K,len(slots))
                return sum((Fraction(1,k) for k in slots[:r]),Fraction(0))+Fraction(K-r,t+width)
            K=next(K for K in range(1,(q-1)*(t+width)+1) if mass(K)>=q-1)
            require(mass(K-1)<q-1<=mass(K),'bound')
            both.append(K)
            print(f'width={width} q={q} tight={tight} low={sorted(low.items())} caps={caps} K>={K} margin={q-1-mass(K-1)}')
        bounds.append(both)
    require(total==192,'order count')
    if width==8: require([x[0] for x in bounds]==[82,153,329,770,795,882], 'claimed bound')
    # Corrected *relaxed* q13 witness, not a prime-distinct covering.
    W=[2]+[60]*5+[59]*674
    charge=sum((Fraction(1,k) for k in W),Fraction(0))
    require(len(W)==680 and charge>=12,'abstract witness')
    for r,v in [(2,2),(3,1),(5,1),(59,1)]:
        require(sum(k%(r**v)==0 for k in W)>=r,'abstract top-layer count')
    print('Abstract q13 top-layer count witness charge excess:',charge-12)
    print('PASS independent arithmetic 192 orders and both capacity variants')
if __name__=='__main__': verify(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 8)
