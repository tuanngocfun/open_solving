#!/usr/bin/env python3
"""Explicit genuine prime saturation in a fresh r-fibre, for r=11..47."""
from fractions import Fraction as F
from math import gcd,isqrt,comb
from itertools import count

def require(b,msg):
    if not b:
        raise RuntimeError(msg)

def factors(n):
    pp=set()
    d=2
    while d*d<=n:
        if n%d==0:
            pp.add(d)
            while n%d==0:
                n//=d
        d+=1 if d==2 else 2
    if n>1: pp.add(n)
    return pp

def prime(n):
    if n<2:return False
    if n%2==0:return n==2
    return all(n%d for d in range(3,isqrt(n)+1,2))

def order_ok(p,e):
    return (pow(2,e,p)==pow(3,e,p)==1 and
            all(pow(2,e//ell,p)!=1 or pow(3,e//ell,p)!=1 for ell in factors(e)))

def direction(p,e,r):
    require(e%r==0 and e%(r*r)!=0,'shallow')
    a,b=pow(2,e//r,p),pow(3,e//r,p)
    g=a if a!=1 else b
    require(g!=1 and pow(g,r,p)==1,'r-generator')
    lg={pow(g,j,p):j for j in range(r)}
    u,v=lg[a],lg[b]
    if u:
        scale=pow(u,-1,r)
    else:
        scale=pow(v,-1,r)
    return u*scale%r,v*scale%r,g,pow(scale,-1,r)

def rows(r,q=None):
    # r alone: e=r*d, all prime factors of d < r.
    # r,q later target: e=r*q*d, factors d < q; r,q not repeated.
    s=q or r; base=r*(q or 1)
    for d in range(1,12001):
        if d%r==0 or (q and d%q==0):continue
        if any(x>=s for x in factors(d)):continue
        e=base*d
        for i in (1,2):
            p=i*e+1
            if prime(p) and order_ok(p,e):
                yield p,e,i,direction(p,e,r)

def crt(rs):
    m=0; M=1
    for p,z in rs:
        m+=M*((z-m)*pow(M,-1,p)%p)
        M*=p
    return m,M

def main():
    delta=F(3,20)
    anchors=(5,7,13,17,19,37,73,97)
    allpr=[r for r in range(11,48) if prime(r)]
    for r in allpr:
        k=1
        while F(k*r-comb(k,2),r*r)<delta:k+=1
        chosen=[]; used=set(); usedp=set(anchors)
        for p,e,i,(u,v,g,denorm) in rows(r):
            if p in usedp:continue
            for c in range(1,r):
                if (u,v,c) not in used:
                    # normalized equation u*x+v*y=c; t lives purely in H[r].
                    raw_c=c*denorm%r
                    t=pow(g,raw_c*pow(e//r,-1,r)%r,p)
                    require(pow(t,r,p)==1 and pow(t,e//r,p)==pow(g,raw_c,p),'r target')
                    chosen.append((p,e,i,u,v,c,t)); used.add((u,v,c)); usedp.add(p)
                    break
            if len(chosen)==k:break
        require(len(chosen)==k,'saturation candidates exhausted')
        q=next(q for q in count(r+2,2) if prime(q))
        later=[]
        for p,e,i,(u,v,g,denorm) in rows(r,q):
            if p in usedp:continue
            if not later or (u*later[0][3]-v*later[0][2])%r:
                later.append((p,e,u,v))
                usedp.add(p)
            if len(later)==2:break
        require(len(later)==2,'later pair not found')
        # The r-part target point origin follows from later-pair transverse lines.
        A={(x,y) for x in range(r) for y in range(r)
           if all((u*x+v*y)%r==0 for p,e,u,v in later)}
        B={(x,y) for x in range(r) for y in range(r)
           if any((u*x+v*y-c)%r==0 for p,e,i,u,v,c,t in chosen)}
        require(A=={(0,0)} and not A&B,'saturation target')
        require(F(len(B),r*r)>=delta,'actual saturation')
        # CRT gives common m. Anchor target 2 avoids (0,0); all selected anchors
        # and bad primes have nonzero m mod p. Later target 1 enforces zero.
        targets=[(p,2) for p in anchors]+[(p,t) for p,e,i,u,v,c,t in chosen]+[(p,1) for p,e,u,v in later]
        m,M=crt([(p,(-pow(t,-1,p))%p) for p,t in targets])
        require(all((-pow(m,-1,p))%p==t for p,t in targets),'CRT target')
        # Verify chosen line equations directly by powers modulo p on CRT
        # fibre representatives: exponent x' = x mod r, x' = 0 mod e/r.
        for p,e,i,u,v,c,t in chosen:
            d=e//r
            lift=d*pow(d,-1,r)
            require(all((pow(2,lift*x,p)*pow(3,lift*y,p)%p==t)==((u*x+v*y)%r==c)
                        for x in range(r) for y in range(r)), 'direct power congruence')
        print('r',r,'k',k,'alpha',F(len(B),r*r),'D',F(20,17),'current',chosen,'later',later,'m',m,'M',M)
    print('PASS',len(allpr),'genuine, common-CRT local saturation witnesses (not global covers)')

if __name__=='__main__':main()
