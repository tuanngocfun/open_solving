#!/usr/bin/env python3
"""Independent finite CRT-primary proof consumer (literal lift cosets, no grouped weights)."""
from pathlib import Path
import json
from fractions import Fraction
from math import gcd,lcm,isqrt
from itertools import product

def require(cond,msg):
    if not cond: raise ValueError(msg)
def prime(n):
    return type(n) is int and n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def order(p,b):
    x,bp=1,b%p
    for i in range(1,p):
        x=x*bp%p
        if x==1:return i
    raise ValueError('order')
def pp(e,q):
    h=1
    while e%q==0:h*=q;e//=q
    return h

def verify(ledger, receipt, Q=60):
    # Self-contained deterministic support completeness using support stripping and exact modular orders.
    cap=receipt['M']
    rows={p:e for p,e in ledger['support'] if e<=cap}
    require(len(rows)==receipt['initial'],'initial size')
    for p,e in rows.items():
        require(prime(p) and lcm(order(p,2),order(p,3))==e,'prime/order')
    for e in range(1,cap+1):
        g=gcd((1<<e)-1,3**e-1)
        for p,d in rows.items():
            if e%d==0:
                require(g%p==0,'missing factor')
                while g%p==0:g//=p
        require(g==1,'support incomplete')
    initial=len(rows)
    rem=rows.copy()
    for s in receipt['steps']:
        q=s['q']; require(prime(q),'primary nonprime')
        removed={p:e for p,e in rem.items() if e%q==0}
        require(removed=={int(p):e for p,e in s['removed'].items()} and removed,'affected family mismatch')
        mass=sum((Fraction(1,pp(e,q)) for e in removed.values()),Fraction())
        require(mass==Fraction(s['sum']) and mass<1,'not strict peel')
        for p in removed:del rem[p]
    require(rem=={int(p):e for p,e in receipt['remaining'].items()},'remaining mismatch')
    P=lcm(Q,*rem.values()); scale=Q*Q*P
    # Literal cosets of H=<2^Q,3^Q>: a quotient cell is assigned to its H-coset,
    # represented by its smallest integer member. No projection by powering.
    centers=[]; leaves=[]; full=(1<<(Q*Q))-1
    for p,e in sorted(rem.items()):
        d=gcd(Q,e)
        H={1}; todo=[1]; a,b=pow(2,Q,p),pow(3,Q,p)
        while todo:
            t=todo.pop()
            for y in (t*a%p,t*b%p):
                if y not in H:H.add(y);todo.append(y)
        require(len(H)==e//d,'lift image size')
        color={}; bits={}
        xs=[pow(2,i,p) for i in range(Q)]
        ys=[pow(3,j,p) for j in range(Q)]
        for i,x in enumerate(xs):
            for j,y in enumerate(ys):
                t=x*y%p
                if t not in color:
                    coset={t*h%p for h in H}
                    m=min(coset)
                    for z in coset:color[z]=m
                c=color[t]; bits[c]=bits.get(c,0)|(1<<(Q*i+j))
        require(len(bits)==d and sum(x.bit_count() for x in bits.values())==Q*Q,'quotient partition')
        masks=tuple(bits.values())
        if p in (5,7,11,13):
            require(e==d,'inexact center')
            centers.append((0,)+masks)
        else: leaves.append((d*(P//e),masks))
    require(len(centers)==4,'center missing')
    # Deliberately no grouping, to validate grouping-optimized implementation.
    maxscore=0; states=0
    for cs in product(*centers):
        U=0
        for c in cs:U|=c
        R=full^U
        v=U.bit_count()*P+sum(w*max((x&R).bit_count() for x in fs) for w,fs in leaves)
        maxscore=max(v,maxscore);states+=1
    bound=Fraction(maxscore,scale)
    require(bound==Fraction(receipt['projection']['bound']),'bound mismatch')
    return dict(cap=cap,initial=initial,complete_gcds=cap,steps=len(receipt['steps']),remaining=len(rem),period=P,states=states,unmerged_leaf_count=len(leaves),bound=str(bound),gap=str(1-bound),strict=bound<1)

if __name__=='__main__':
    base=Path(__file__).resolve().parent.parent
    ledger=json.loads((base/'k_order/exact_joint_order.json').read_text())
    receipt=json.loads((base/'overlap/quotient.json').read_text())[0]
    result=verify(ledger,receipt)
    print(json.dumps(result,sort_keys=True,indent=2))
