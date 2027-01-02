#!/usr/bin/env python3
"""Necessary lower bound on repeated C-fiber projections via relaxation.
Delete mandatory equations for all C residues permitted >1 representative.
No arbitrary replacement or D-projection enlargement permitted.
"""
import json
from pathlib import Path
from itertools import combinations,product
from collections import Counter
Q=17
def check(cond,msg):
    if not cond:raise ValueError(msg)

def matrix(s,m):
    A,B,C,D=s
    ix={ (j,x):i for i,(j,x) in enumerate((j,x) for j,S in enumerate(s[:3]) for x in S)}
    rr=[]
    for x,y in product(A,B):
        if (x+m*y)%Q in D:continue
        c=(x+y)%Q
        check(c in C,'not covered')
        rr.append((c,{ix[0,x]:1,ix[1,y]:1,ix[2,c]:Q-1},(-((x+y)//Q))%Q))
    return rr

def consistent(rows,dropped):
    basis={}
    for c,r,h in rows:
        if c in dropped:continue
        d=r.copy()
        while d:
            p=max(d)
            if p not in basis:
                inv=pow(d[p],-1,Q)
                basis[p]=({k:v*inv%Q for k,v in d.items()},h*inv%Q)
                break
            b,g=basis[p]
            z=d[p]
            h=(h-z*g)%Q
            for k,v in b.items():
                v=(d.get(k,0)-z*v)%Q
                if v:d[k]=v
                elif k in d:del d[k]
        else:
            if h:return False
    return True

def main():
    old=json.loads(Path(__file__).with_name('independent_q17.json').read_text())
    out=[]
    for point in old:
        m=point['m']; rr=[]
        for r in point['replacement_witnesses']:
            s=r['cover'];rows=matrix(s,m)
            levels=[]
            for k in range(5):
                count=0; positives=[]
                for drop in combinations(s[2],k):
                    if consistent(rows,drop):
                        count+=1
                        positives.append(drop)
                levels.append({'k':k,'total':len(list(combinations(s[2],k))),'consistent':count,'positive_examples':positives[:5]})
                if count:break
            bound=levels[-1]['k']+(not levels[-1]['consistent'])
            rr.append({'cover':s,'levels':levels,'necessary_extra_C':bound})
        out.append({'shape':point['shape'],'m':m,'orbit_count':len(rr),'lower_bound_hist':dict(Counter(x['necessary_extra_C'] for x in rr)),'orbits':rr})
    print(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main()
