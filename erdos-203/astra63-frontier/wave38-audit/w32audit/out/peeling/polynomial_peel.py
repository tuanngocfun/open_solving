#!/usr/bin/env python3
"""Pure finite p cutoff, arbitrary offsets; all integer modular arithmetic."""
from collections import Counter
from math import isqrt
import argparse,json

def sieve(n):
    spf=list(range(n+1))
    for x in range(2,isqrt(n)+1):
        if spf[x]==x:
            for j in range(x*x,n+1,x):
                if spf[j]==j: spf[j]=x
    return spf

def factor(n,spf):
    d={}
    while n>1:
        p=spf[n]; d[p]=d.get(p,0)+1; n//=p
    return d

def generate(P,I):
    spf=sieve(P); rows={}
    for p in range(5,P+1):
        if spf[p]!=p:continue
        e=p-1
        for q in factor(e,spf):
            while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
        if (p-1)//e<=I:
            if not (pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in factor(e,spf))):raise ValueError("order")
            rows[p]=(e,factor(e,spf))
    return rows

def direction(p,e,q):
    a,b=pow(2,e//q,p),pow(3,e//q,p)
    if a==b==1:raise ValueError("trivial projection")
    if a==1:return q # Y
    u=1
    for s in range(q):
        if u==b:return s # X+sY
        u=u*a%p
    raise ValueError("bad log")

def poly(q,counts):
    """Return surviving top-degree coefficient [X^iY^(n-i)], or None."""
    n=sum(counts.values())
    if n>2*q-2:return None
    h=[1]
    for m,c in sorted(counts.items()):
        if m==q:continue
        for _ in range(c):
            nxt=[0]*(len(h)+1)
            for i,v in enumerate(h):
                nxt[i]=(nxt[i]+m*v)%q
                nxt[i+1]=(nxt[i+1]+v)%q
            h=nxt
    return next(((i,h[i]) for i in range(max(0,n-q+1),min(q-1,len(h)-1)+1) if h[i]),None)

def peel(rows,mode):
    rows=dict(rows); rounds=[]; logs=[]; cache={}
    while True:
        groups={};maxdepth={}
        for p,(e,fac) in rows.items():
            for q,v in fac.items():
                if q not in maxdepth or v>maxdepth[q]:maxdepth[q]=v;groups[q]=[p]
                elif v==maxdepth[q]:groups[q].append(p)
        delete=set(); ctr=Counter()
        for q,ps in groups.items():
            n=len(ps);reason=None;counts=None;witness=None
            if n<q:reason="count"
            elif mode!="count" and n<=2*q-2: # all rules here n<2q-1 except D=q => Jamison n<2q-1
                counts=Counter()
                for p in ps:
                    k=(p,q)
                    if k not in cache:cache[k]=direction(p,rows[p][0],q)
                    counts[cache[k]]+=1
                M=max(counts.values());D=len(counts)
                if M<q and n-M<q:reason="max_direction"
                elif mode in ("jamison","polynomial") and D<=q and n<q-1+D:reason="jamison"
                elif mode=="polynomial" and M<q:
                    witness=poly(q,counts)
                    if witness is not None:reason="polynomial"
            if reason:
                delete.update(ps);ctr[reason]+=1
                if reason=="polynomial":
                    logs.append(dict(round=len(rounds),q=q,depth=maxdepth[q],N=n,counts=counts,witness=witness,ps=ps))
        if not delete:break
        for p in delete:del rows[p]
        rounds.append(dict(removed=len(delete),reasons=dict(ctr)))
    return dict(remaining=len(rows),rounds=rounds,polynomial_logs=logs,remaining_ps=sorted(rows))

def main():
    p=argparse.ArgumentParser();p.add_argument("--pmax",type=int,default=1000000);p.add_argument("--index",type=int,default=2);a=p.parse_args()
    rows=generate(a.pmax,a.index)
    print(json.dumps(dict(scope="finite p cutoff, pure cover",pmax=a.pmax,index=a.index,total_rows=len(rows),**{mode:peel(rows,mode) for mode in ["count","direction","jamison","polynomial"]}),indent=2))
if __name__=="__main__":main()
