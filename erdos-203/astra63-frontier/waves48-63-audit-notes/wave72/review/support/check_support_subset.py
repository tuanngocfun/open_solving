#!/usr/bin/env python3
"""Independent product and MR64 check for the recovered subset; historical root join."""
import argparse,json,math
from pathlib import Path
def need(ok,msg):
    if not ok:raise ValueError(msg)
def mr64(n):
    if not 2<=n<2**64:return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:return n==p
    d=n-1;s=0
    while d%2==0:s+=1;d//=2
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=pow(x,2,n)
            if x==n-1:break
        else:return False
    return True
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("rows",type=Path)
    ap.add_argument("cache",type=Path)
    a=ap.parse_args()
    rows=[json.loads(x) for x in a.rows.read_text().splitlines()]
    expected=json.loads(a.cache.read_text())["tested"]
    ids={r["row"] for r in rows}
    need(len(ids)==len(rows),"duplicate row")
    ref={(i,q,m) for i,t,q,m,*_ in expected if i in ids}
    out=set();ps=set();inc=absent=0
    for r in rows:
        supp=set(map(int,r["roots"])); labels=set()
        for label,N,V,C in r["factor_inputs"]:
            need(N>=1 and C>=1,"nonpositive")
            labels.update(map(int,V))
            need(all(e>=1 for e in V.values()),"bad valuation")
            need(all(C%int(q)!=0 for q in V),"nonmaximal valuation")
            need(math.prod(int(q)**e for q,e in V.items())*C==N,"bad product")
            if label!="R4_small_or_prime":need(C==1,"unexpected residual")
        need(labels==supp,"support join mismatch")
        for q,ms in r["roots"].items():
            q=int(q)
            need(len(ms)==len(set(ms)) and all(2<=m<q-1 for m in ms),"bad roots")
            out.update((r["row"],q,m) for m in ms)
            absent+=not ms
        ps|=supp;inc+=len(supp)
    need(out==ref,"historical cache join mismatch")
    need(all(mr64(q) for q in ps),"MR64 prime check")
    print(f"rows {len(rows)}: exact product/support checks PASS; {inc} incidences, {absent} zero-root incidences, {len(out)} root entries matching historical cache; MR64 primes {len(ps)}/{len(ps)}")
if __name__=="__main__":main()
