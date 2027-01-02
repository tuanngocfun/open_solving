"""Explore all circular cut patterns up to independent translations, rather
than the 25 candidates in W80. Search only; no unrestricted optimum claim."""
import json,sys
from itertools import product
from pathlib import Path
repo=Path(sys.argv[1]) if len(sys.argv)>1 else Path("/tmp/repo_w80")
src=Path(sys.argv[2]) if len(sys.argv)>2 else Path("/tmp/w80/source")
sys.path.insert(0,str(src))
import w80_t05_q17_20orbits_bounds_and_replacement as t
d=json.loads((repo/"erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/q17/exact_relaxation.json").read_text())
q=17;n=q*q
def lifts(A,u):
    inv=pow(u,-1,n); anchor=min(A)
    unique={}
    for c in range(q):
        aa={x:((((u*x-c)%q)+c)*inv)%n for x in A}
        sig=tuple((aa[x]-aa[anchor])%n for x in sorted(A))
        unique.setdefault(sig,tuple(sorted(aa.values())))
    return unique.values()
def check(A,B,m,mt,aa,bb,cc,dd):
    if (set(x%q for x in aa)!=set(A) or len(set(aa))!=len(A)
        or set(x%q for x in bb)!=set(B) or len(set(bb))!=len(B) or mt%q!=m
        or not all((x+y)%n in cc or (x+mt*y)%n in dd for x,y in product(aa,bb))):
        raise ValueError("bad witness")
out=[]
for si,oi in [(0,1),(0,3),(1,8)]:
    a=d[si]; A,B,C,D=map(tuple,a["orbits"][oi]["cover"]);m=a["m"]
    bestC,bestD,bestM=t.search_unrestricted_witnesses(A,B,m)
    old=bestM[0];best=bestM; cnt=0
    # Include full cut families rather than keeping only small sumsets.
    for u in range(1,q):
        for aa,bb in product(lifts(A,u),lifts(B,u)):
            for lift in range(q):
                mt=m+q*lift
                cc,dd=t.min_vertex_cover_bipartite(aa,bb,mt);cnt+=1
                if len(cc)+len(dd)<best[0]:
                    check(A,B,m,mt,aa,bb,set(cc),set(dd))
                    best=(len(cc)+len(dd),mt,aa,bb,cc,dd)
    check(A,B,m,best[1],best[2],best[3],set(best[4]),set(best[5]))
    out.append({"shape":a["shape"],"orbit":oi,"old":old,"new":best[0],"graphs":cnt,"witness":{"m":best[1],"A":best[2],"B":best[3],"C":best[4],"D":best[5]}})
    print(json.dumps(out[-1]),flush=True)
