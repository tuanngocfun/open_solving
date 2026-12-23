#!/usr/bin/env python3
"""Finite pilot: compare ordinary count peeling with direction-aware peeling.
Exact p<=200000, index<=2; no extrapolation and no full-cover claim."""
from collections import defaultdict, Counter
from math import isqrt
import argparse,json
def check(cond,msg):
    if not cond: raise RuntimeError(msg)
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
def generate(P):
    spf=sieve(P); rows={}
    for p in range(5,P+1):
        if spf[p]!=p:continue
        e=p-1
        for q in factor(e,spf):
            while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1: e//=q
        if (p-1)//e<=2:
            check(pow(2,e,p)==pow(3,e,p)==1,"order identity")
            check(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in factor(e,spf)),"minimality")
            rows[p]=(e,factor(e,spf))
    return rows
def direction(p,e,q):
    a,b=pow(2,e//q,p),pow(3,e//q,p)
    check(a!=1 or b!=1,"trivial projection")
    if a==1: return ("y",0)
    u=1
    for s in range(q):
        if u==b: return ("x",s)
        u=u*a%p
    raise RuntimeError("no log")
def peel(rows,mode):
    rows=dict(rows); removed=0; rounds=[]; dir_only=[]
    while True:
        groups={};maxdepth={}
        for p,(e,fac) in rows.items():
            for q,v in fac.items():
                if q not in maxdepth or v>maxdepth[q]:maxdepth[q]=v;groups[q]=[p]
                elif v==maxdepth[q]:groups[q].append(p)
        delete=set(); count_cert=dir_cert=0
        for q,ps in groups.items():
            n=len(ps)
            if n<q: delete.update(ps);count_cert+=1
            elif mode=="direction":
                counts=Counter(direction(p,rows[p][0],q) for p in ps)
                m=max(counts.values())
                if m<q and n-m<q:
                    delete.update(ps);dir_cert+=1
                    dir_only.append(dict(stage=len(rounds),q=q,maxdepth=maxdepth[q],n=n,max_direction=m,counts={str(k):v for k,v in counts.items()},rows=ps))
        if not delete:break
        for p in delete: del rows[p]
        removed+=len(delete); rounds.append(dict(removed=len(delete),count_groups=count_cert,direction_groups=dir_cert))
    return dict(remaining=len(rows),removed=removed,rounds=rounds,direction_only=dir_only,remaining_ps=sorted(rows))
def main():
    p=argparse.ArgumentParser();p.add_argument("--pmax",type=int,default=200000);a=p.parse_args();rows=generate(a.pmax)
    print(json.dumps(dict(scope="finite p cutoff, index<=2",pmax=a.pmax,total_rows=len(rows),count=peel(rows,"count"),direction=peel(rows,"direction")),indent=2))
if __name__=="__main__":main()
