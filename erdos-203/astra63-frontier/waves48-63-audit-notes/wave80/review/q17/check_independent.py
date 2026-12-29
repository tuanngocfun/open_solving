"""Independent direct check of pinned W79 modular contradiction certificates
and export the W80 strict mixed witness in an independently checked portable form."""
import json
from collections import Counter
from itertools import product
from pathlib import Path
import sys
q=17; n=q*q
repo=Path(sys.argv[1]) if len(sys.argv)>1 else Path("/tmp/repo_w80")
source=Path(sys.argv[2]) if len(sys.argv)>2 else Path("/tmp/w80/source")
directory=repo/"erdos-203/astra63-frontier/waves48-63-audit-notes/wave79/review/q17"
data=json.loads((directory/"independent_q17.json").read_text())
relax=json.loads((directory/"exact_relaxation.json").read_text())
def check(condition,message):
    if not condition: raise ValueError(message)
count=0
for row,er in zip(data,relax):
    m=row["m"]; sh=row["shape"]; seen=set()
    for entry in row["entries"]:
        A,B,C,D=map(set,entry["cover"])
        key=tuple(tuple(sorted(s)) for s in (A,B,C,D))
        check(key not in seen,"duplicate");seen.add(key)
        check([len(s) for s in (A,B,C,D)]==sh,"cardinality")
        check(all(sum(s)%q==0 for s in (A,B,C,D)),"noncentered")
        check(all((x+y)%q in C or (x+m*y)%q in D for x,y in product(A,B)),"not cover")
        cert=entry["certificate"]; coeff=Counter();rhs=0
        for x,y,z,c in cert["rows"]:
            check(x in A and y in B and z in C and z==(x+y)%q and (x+m*y)%q not in D,"not mandatory")
            coeff["A",x]+=c;coeff["B",y]+=c;coeff["C",z]-=c;rhs-=c*((x+y)//q)
        check(not any(v%q for v in coeff.values()),"coefficients not zero")
        check(rhs%q==cert["rhs_mod17"]!=0,"bad RHS")
        count+=1
    check(len(seen)==row["full"],"wrong full count")
# Independent witness check strictly separate from imported search routine.
sys.path.insert(0,str(source))
import w80_t05_q17_20orbits_bounds_and_replacement as t
A,B,C,D=map(tuple,relax[0]["orbits"][9]["cover"])
pc,pd,mixed=t.search_unrestricted_witnesses(A,B,12)
size,mt,AA,BB,CC,DD=mixed
check(len(set(AA))==len(A) and len(set(BB))==len(B),"duplicate input")
check(set(x%q for x in AA)==set(A) and set(y%q for y in BB)==set(B),"bad input projection")
check(mt%q==12,"wrong slope")
checks=sum((x+y)%n in set(CC) or (x+mt*y)%n in set(DD) for x,y in product(AA,BB))
check(checks==len(A)*len(B),"uncovered")
check(size==len(set(CC))+len(set(DD))==23 and mt==97,"unexpected size/slope")
check(pc[0]==pd[0]==24,"unexpected search sizes")
print(json.dumps({"checked_pinned_certificates":count,"mixed_witness":{"original_cover":[A,B,C,D],"m":12,"lift_m":mt,"A":AA,"B":BB,"C":CC,"D":DD,"checks":checks,"size":size},"searched_pure_C_size":pc[0],"searched_pure_D_size":pd[0]},sort_keys=True))
