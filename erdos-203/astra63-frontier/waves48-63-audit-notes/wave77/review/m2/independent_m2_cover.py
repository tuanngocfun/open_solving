#!/usr/bin/env python3
"""Exact branch enumeration via independently generated split polynomial prefix tries.
Uses ordinary-form W67 remainder kernel for all weight equations; never interpolates
or discards projective directions. Includes entire weight-2 zero branch explicitly.
"""
from pathlib import Path
from itertools import combinations,product
from functools import lru_cache
from math import comb
import sys,json,runpy,time

def need(x,msg):
    if not x:raise ValueError(msg)

@lru_cache(None)
def prefixes(q,n):
    # For each fixed degree, monic polynomials split into distinct field roots,
    # and with zero x^(n-1) coefficient. Generate smaller complement if helpful.
    # All addends are exact and unique; each prefix map lists all attainable next coefficients.
    layers=[set() for _ in range(n+1)];count=0
    for S in combinations(range(q), min(n,q-n)):
        if sum(S)%q:continue
        if n>q-n:
            T=set(S);S=tuple(x for x in range(q) if x not in T)
        E=[1]
        for x in S:
            v=E+[0]
            for i,y in enumerate(E):v[i+1]=(v[i+1]-x*y)%q
            E=v
        need(len(E)==n+1 and E[1]==0, ('prefix',q,n,E))
        count+=1
        for i in range(n+1):layers[i].add(tuple(E[:i+1]))
    need(len(layers[n])==count and count*q==comb(q,n), ('translation count',q,n,count,comb(q,n)))
    return layers

def solve_mod_row(M,rhs,q):
    # Independent elimination: reverse-column pivot, complete row reduction.
    A=[list(map(lambda v:v%q,r))+[int(v)%q] for r,v in zip(M,rhs)];nc=len(M[0]);rank=0;piv=[]
    for j in range(nc-1,-1,-1):
        i=next((i for i in range(rank,len(A)) if A[i][j]),None)
        if i is None:continue
        A[rank],A[i]=A[i],A[rank]
        inv=pow(A[rank][j],-1,q);A[rank]=[v*inv%q for v in A[rank]]
        for k in range(len(A)):
            if k!=rank and A[k][j]:
                z=A[k][j];A[k]=[(u-z*v)%q for u,v in zip(A[k],A[rank])]
        piv.append(j);rank+=1
    if any(not any(r[:-1]) and r[-1] for r in A):return None,[]
    free=[j for j in range(nc) if j not in piv];part=[0]*nc
    for i,j in enumerate(piv):part[j]=A[i][-1]
    bs=[]
    for f in free:
        b=[0]*nc;b[f]=1
        for i,j in enumerate(piv):b[j]=-A[i][f]%q
        bs.append(b)
    return part,bs

def run_case(t,q,m,kernel):
    calc,get_M=kernel['calc'],kernel['get_M'];pfx=[prefixes(q,n) for n in t];M1,_=get_M(t,m,q,1)
    need(not any(calc(t,m,q,0,[[1]]*4)),('K0',t,q,m))
    need(solve_mod_row([r[2:4] for r in M1],[0]*len(M1),q)==([0,0],[]),('centering',t,q,m))
    mats={w:get_M(t,m,q,w) for w in range(2,max(t)+1)}
    E0=tuple((1,0) for _ in range(4));states={E0};counts=[];covers=[]
    for w,(M,act) in mats.items():
        nxt=set()
        for E in states:
            rr=calc(t,m,q,w,E);part,bs=solve_mod_row(M,[-v%q for v in rr],q)
            if part is None:continue
            for cs in product(range(q),repeat=len(bs)):
                V=[(p+sum(s*b[j] for s,b in zip(cs,bs)))%q for j,p in enumerate(part)]
                F=list(E)
                for i,v in zip(act,V):F[i]=F[i]+(v,)
                if any(F[i] not in pfx[i][min(t[i],w)] for i in range(4)):continue
                need(not any(calc(t,m,q,w,F)),('affine',t,q,m,w))
                nxt.add(tuple(F))
        states=nxt;counts.append(len(states))
        if not states:break
    for E in states:
        sets=[]
        for i,poly in enumerate(E):
            roots=[]
            for x in range(q):
                a=0
                for c in poly:a=(a*x+c)%q
                if not a:roots.append(x)
            need(len(roots)==t[i],('root count',t,q,m,E));sets.append(roots)
        A,B,C,D=sets;need(all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B),('cover',t,q,m,sets));covers.append(sets)
    return counts,sorted(covers)

def main(base,out):
    B=Path(base)/'erdos-203/astra63-frontier/waves48-63-audit-notes';ledger=json.loads((B/'wave76/review/rank/m2-support-ledger.json').read_text())
    kernel=runpy.run_path(str(B/'wave67/review/derived-h3/check_large_q_remainders.py'))
    allcovers=[];sums={};keys=[e for e in ledger['keys'] if e['status'] in {'LOCAL_COVER','HOLD_HIGHER_NULLITY','KNOWN_LOCAL_COVER_HIGHER_NULLITY'}]
    for e in keys:
        t,q,m=tuple(e['shape']),e['q'],e['m'];t0=time.monotonic();trace,covers=run_case(t,q,m,kernel);n=len(covers)
        print(t,q,m,e['status'],'states',trace,'covers',n,'ms',int(1000*(time.monotonic()-t0)),flush=True)
        if e['status']=='LOCAL_COVER':need(n==e['normalized_covers'],('count mismatch',e,n))
        sums[e['status']]=sums.get(e['status'],0)+n
        allcovers.append({'shape':list(t),'q':q,'m':m,'status':e['status'],'normalized_covers':n,'covers':covers})
    print('SUMS',sums,flush=True);Path(out).write_text(json.dumps(allcovers,separators=(',',':'))+'\n')
if __name__=='__main__':main(*sys.argv[1:])
