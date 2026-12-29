"""Exact minimum number of doubled C-projections in strict-C deletion relaxation.
An inconsistent linear subsystem yields a certified conflict support of C residues;
any deletion set disjoint from that support also remains inconsistent.
"""
import json
from pathlib import Path
from itertools import combinations
from collections import Counter
from extra_c_bound import matrix,Q
def check(b,msg):
    if not b:raise ValueError(msg)
def solve(rr,drop):
    basis={}
    for i,(c,r,h) in enumerate(rr):
        if drop>>c&1:continue
        h0=h
        d=r.copy()
        u={i:1}
        while d:
            p=max(d)
            if p not in basis:
                inv=pow(d[p],-1,Q)
                basis[p]=({k:v*inv%Q for k,v in d.items()},h*inv%Q,{j:v*inv%Q for j,v in u.items()})
                break
            b,g,w=basis[p]
            z=d[p]
            h=(h-z*g)%Q
            for k,v in b.items():
                v=(d.get(k,0)-z*v)%Q
                if v:d[k]=v
                elif k in d:del d[k]
            for j,v in w.items():
                v=(u.get(j,0)-z*v)%Q
                if v:u[j]=v
                elif j in u:del u[j]
        else:
            if not h:continue
            co=Counter()
            rhs=0
            support=0
            for j,v in u.items():
                c,r,g=rr[j]
                support|=1<<c
                for k,z in r.items():co[k]+=v*z
                rhs+=v*g
            check(not any(v%Q for v in co.values()) and rhs%Q==h!=0,'invalid conflict')
            return False,support
    return True,0

def run():
    data=json.loads(Path(__file__).with_name('independent_q17.json').read_text())
    result=[]
    for pt in data:
        m=pt['m'];orbits=[]
        for r in pt['replacement_witnesses']:
            s=r['cover'];rr=matrix(s,m)
            conflicts=[]
            levels=[]
            best=None
            for k in range(len(s[2])+1):
                solved=pruned=0
                for drop in combinations(s[2],k):
                    dm=sum(1<<c for c in drop)
                    if any(not(dm&f) for f in conflicts):
                        pruned+=1
                        continue
                    solved+=1
                    ok,c=solve(rr,dm)
                    if ok:
                        best=drop
                        break
                    check(c and not(dm&c),'conflict support intersects drop')
                    # Only store minimal supports.
                    conflicts=[f for f in conflicts if f&c!=c]
                    conflicts.append(c)
                levels.append({'k':k,'actually_solved':solved,'certified_pruned':pruned,'first_consistent':best})
                if best is not None:break
            check(best is not None,'no deletion relaxation solution')
            orbits.append({'cover':s,'exact_relaxation_minimum':len(best),'levels':levels,'conflict_count':len(conflicts)})
        result.append({'shape':pt['shape'],'m':m,'minimum_hist':dict(Counter(x['exact_relaxation_minimum'] for x in orbits)),'orbits':orbits})
    print(json.dumps(result,separators=(',',':')))
if __name__=='__main__':run()
