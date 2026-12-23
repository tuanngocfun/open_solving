#!/usr/bin/env python3
"""
q=23 actual six-row core bound. State LP over five binary lower-coordinate
events, using inherited B0b anchor survivor floor and alpha-on-subgroup upper
bounds. Fully exact dual verification, optional numerical LP discovery.
"""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
from collections import Counter
from functools import lru_cache
from math import gcd,prod,isqrt
import json,sys,argparse
HERE=Path(__file__).resolve().parent
ROWS=((47,23),(139,138),(277,276),(829,828),(1657,828),(3313,1656))
ETA=F(2257,5184)
D=F(20,17)
S=10**24
DELTA=F(3,20)
THRESHOLD=F(7,10)*DELTA
def need(b,msg):
    if not b: raise ValueError(msg)
def prime(p):return p>=2 and not any(p%k==0 for k in range(2,isqrt(p)+1))
def primes(n):return [r for r in range(2,n+1) if prime(r)]
def grad(p,e,r,k):
    m=gcd(e,r**k)
    if m==1:return (1,0,0)
    a,b=pow(2,e//m,p),pow(3,e//m,p)
    if pow(a,m//r,p)!=1:return (m,1,next(j for j in range(m) if pow(a,j,p)==b))
    need(pow(b,m//r,p)!=1,'gradient')
    return (m,next(j for j in range(m) if pow(b,j,p)==a),1)
def gset(gs,m):
    return tuple((k,l) for k in range(m) for l in range(m) if all((u*k+v*l)%n==0 for n,u,v in gs))
ANCHORS=((5,4),(7,6),(13,12),(17,16),(19,18),(37,36),(73,36),(97,48))
def alpha_on_subgroup(h2,h3):
    # For any nonempty intersection, a translation identifies it with H.
    # Drop nonsurjective anchors. Retain all attainable cosets of the
    # current translation stabilizer for each successive anchor.
    n2,n3=len(h2),len(h3)
    points=tuple(product(h2,h3))
    N=len(points)
    maps=[]
    for p,e in ANCHORS:
        need(prime(p) and pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in (2,3) if e%r==0),'anchor orders')
        m,u,v=grad(p,e,2,4);n,U,V=grad(p,e,3,2)
        vals=tuple(((u*k+v*l)%m,(U*K+V*L)%n) for (k,l),(K,L) in points)
        if len(set(vals))==m*n:maps.append((m,n,vals))
    maps.sort(key=lambda t:t[0]*t[1])
    stable=list(range(N));all_masks=[]
    for m,n,vals in maps:
        subset={vals[i] for i in stable}
        remaining=set(product(range(m),range(n)))
        reps=[]
        while remaining:
            t=min(remaining);reps.append(t)
            remaining-={((t[0]+a)%m,(t[1]+b)%n) for a,b in subset}
        stable=[i for i in stable if vals[i]==(0,0)]
        all_masks.append(tuple(sum(1<<i for i,v in enumerate(vals) if v==t) for t in reps))
    minimum=N
    def rec(i,union):
        nonlocal minimum
        if union.bit_count()>=minimum:return
        if i==len(all_masks):
            minimum=union.bit_count();return
        for mk in all_masks[i]:rec(i+1,union|mk)
    rec(0,0)
    return F(N-minimum,N)
def occupancy(state,mask):
    return state&mask==mask
def build():
    for p,e in ROWS:
        need(prime(p) and (p-1)%e==0 and (p-1)//e<=2,'prime/order')
        need(pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in [2,3,23] if e%r==0),'joint order')
        need(e%23==0 and e%529!=0 and e//23==gcd(e//23,144),'base shape')
    gg=[[grad(p,e,r,k) for r,k in [(2,4),(3,2),(23,1)]] for p,e in ROWS]
    states=list(range(32))
    # objective maximum q-line union over all offset assignments for each mask.
    q=23
    lines=[]
    for n,u,v in [g[2] for g in gg]:
        need(n==q,'q shape')
        lines.append(tuple(sum(1<<(k*q+l) for k in range(q) for l in range(q) if (u*k+v*l)%q==c) for c in range(q)))
    alpha=[]
    for st in states:
        active=[0]+[j+1 for j in range(5) if st>>j&1]
        # Pick two transverse representatives whenever possible, set offsets=0 by translation.
        fixed={active[0]}
        for j in active[1:]:
            if (gg[j][2][1]*gg[0][2][2]-gg[j][2][2]*gg[0][2][1])%q:
                fixed.add(j);break
        best=0
        remaining=[j for j in active if j not in fixed]
        base=0
        for j in fixed:base|=lines[j][0]
        for cs in product(range(q),repeat=len(remaining)):
            union=base
            for j,c in zip(remaining,cs):union|=lines[j][c]
            best=max(best,union.bit_count())
        alpha.append(F(best,q*q))
    # u=eta*c,v=p-u. For each state, two variables live u and dead v.
    # Equality rows: total mass p 1, total live mass eta, individual event marginals exact.
    # Higher moments: unconditional upper<=kernel, lower=kernel if independent (surjective);
    # conditional survivor upper from inherited alpha computed on homogeneous subgroup.
    eq=[];ub=[]
    def row(kind,mask,sign,b):
        live=tuple(F(sign*int(occupancy(st,mask))) for st in states)
        dead=live if kind=='uncond' else (F(0),)*len(states)
        return dict(kind=kind,mask=mask,sign=sign,coeff=live+dead,rhs=b)
    eq.append(row('uncond',0,1,F(1)))
    eq.append(row('cond',0,1,ETA))
    details=[]
    for mask in range(1,32):
        inds=[j+1 for j in range(5) if mask>>j&1]
        h2=gset([gg[j][0] for j in inds],16);h3=gset([gg[j][1] for j in inds],9)
        un=F(len(h2)*len(h3),144**2)
        independent=un==prod(F(23,ROWS[j][1]) for j in inds)
        if independent:eq.append(row('uncond',mask,1,un))
        else:ub.append(row('uncond',mask,1,un))
        cap=alpha_on_subgroup(h2,h3)
        ub.append(row('cond',mask,1,un*cap))
        details.append(dict(mask=mask,indices=inds,kernel2=len(h2),kernel3=len(h3),uncond=str(un),independent=independent,alpha=str(cap)))
    costs=tuple(max(F(0),a-THRESHOLD)/(1-DELTA)/ETA for a in alpha)+(F(0),)*32
    return eq,ub,costs,alpha,details,gg
def objective(eq,ub,costs,y):
    rr=eq+ub
    need(len(y)==len(rr),'dual count')
    need(all(x>=0 for x in y[len(eq):]),'dual nonnegativity')
    slack=[sum(z*r['coeff'][j] for z,r in zip(y,rr))-costs[j] for j in range(64)]
    need(min(slack)>=0,'dual infeasible: '+str(min(slack)))
    return sum(z*r['rhs'] for z,r in zip(y,rr)),slack
def discover(eq,ub,costs):
    import numpy as np
    from scipy.optimize import linprog
    ar=lambda rr:np.array([[float(c) for c in r['coeff']] for r in rr])
    br=lambda rr:np.array([float(r['rhs']) for r in rr])
    res=linprog(-np.array(list(map(float,costs))),A_ub=ar(ub),b_ub=br(ub),A_eq=ar(eq),b_eq=br(eq),bounds=(0,None),method='highs')
    need(res.success,'LP failed')
    # round all inequalities up, preserving feasibility not necessarily equalities.
    M=10**12
    from math import ceil
    y=[F(ceil(-v*M),M) for v in res.eqlin.marginals]+[max(F(0),F(ceil(-v*M),M)) for v in res.ineqlin.marginals]
    rr=eq+ub
    # equality normalization row is +1 in each column: repair any rounding error.
    y[0]+=max(F(0),max(costs[j]-sum(z*r['coeff'][j] for z,r in zip(y,rr)) for j in range(64)))
    return y
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--solve',action='store_true');args=ap.parse_args()
    eq,ub,costs,alpha,details,gg=build()
    certpath=HERE/'certificate.json'
    if args.solve:
        y=discover(eq,ub,costs)
    else:y=list(map(F,json.loads(certpath.read_text())['dual']))
    val,slack=objective(eq,ub,costs,y)
    capS=-((-val.numerator*S)//val.denominator)
    residual=0
    total=capS+residual
    old=52950476108273832068330
    data=dict(q=23,threshold=str(THRESHOLD),rows=ROWS,gradients=gg,eta=str(ETA),delta=str(DELTA),eq_n=len(eq),ub_n=len(ub),objective_S=capS,objective_exact=str(val),residual_S=residual,total_S=total,old_S=old,saving_S=old-total,dual=list(map(str,y)),min_slack=str(min(slack)),alpha=list(map(str,alpha)),moments=details)
    if args.solve:certpath.write_text(json.dumps(data,indent=2))
    else:
        need(json.loads(json.dumps(data))==json.loads(certpath.read_text()),'rebuild data mismatch')
    print(json.dumps({k:v for k,v in data.items() if k not in ('dual','moments','alpha')},indent=2))
if __name__=='__main__':main()
