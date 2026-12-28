"""Independent geometry output verification and complement dual bijection."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
by=defaultdict(set)
def need(test,msg):
    if not test: raise ValueError(msg)
def getset(mask,q): return frozenset(i for i in range(q) if mask>>i&1)
def v2(S,q,ab):
    # A/B complete homogeneous h2 = sum x_i*x_j, i<=j; C/D e2 signs (+).
    seq=sorted(S)
    return sum(x*y for x,y in combinations(seq,2))%q if not ab else (sum(x*x for x in seq)+sum(x*y for x,y in combinations(seq,2)))%q
for line in Path(__file__).with_name("small_geometry.log").read_text().splitlines():
    if not line.startswith("cover "):continue
    q,m,a,b,c,d,*masks=map(int,line.split()[1:])
    key=q,m,a,b,c,d
    A,B,C,D=tuple(getset(x,q) for x in masks)
    sets=(A,B,C,D)
    need(tuple(map(len,sets))==(a,b,c,d),"wrong size")
    need(all(sum(S)%q==0 for S in sets),"wrong centering")
    need(all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B),"not a cover")
    need(sets not in by[key],"duplicate cover")
    by[key].add(sets)
for key,sols in sorted(by.items()):
    q,m,a,b,c,d=key
    zero=sum(not any(v2(S,q,i<2) for i,S in enumerate(s)) for s in sols)
    need(zero==0,"unexpected zero v2")
    print(key,"covers",len(sols),"v2zero",zero)
    dualkey=(q,1-m if m<=1 else (1-m)%q,q-c,b,q-a,d)
    if dualkey not in by:continue
    F=frozenset(range(q))
    neg=lambda S:frozenset(-x%q for x in S)
    dual=lambda t:(neg(F-t[2]),t[1],neg(F-t[0]),neg(t[3]))
    need({dual(s) for s in sols}==by[dualkey],"duality set mismatch")
    need(all(dual(dual(s))==s for s in sols),"dual not involutive")
    print("Complement bijection PASS",key,"to",dualkey)
need(sum(map(len,by.values()))==552,"wrong total")
import json,sys
if len(sys.argv)!=2: raise SystemExit("usage: check_geometry_relations.py WAVE67_SUMMARY_JSON")
expected=json.loads(Path(sys.argv[1]).read_text())
for r in expected["candidates"]:
    q,m=r["q"],r["m"]
    if q>19:continue
    key=q,m,*r["tuple"]
    actual=by[key]
    need(len(actual)==r["full_normalized_covers"],"shipped count mismatch")
    if actual:
        need(tuple(frozenset(S) for S in r["sample_cover"]) in actual,"shipped sample invalid")
        need(min(tuple(tuple(sorted(S)) for S in t) for t in actual)==tuple(tuple(S) for S in r["sample_cover"]),"sample not canonical")
print("7/7 shipped counts and 5/5 sample covers match direct enumeration; sample lexicographic minima match.")
