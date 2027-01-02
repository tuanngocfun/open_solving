"""Independent AP branch solver: exact affine-in-t RHS, allowed t sets;
no imports from any submitted W82 checker. q<=19, singleton lifts.
"""
from itertools import product, combinations
from collections import Counter
import json, pathlib, time

def add(q, basis, allowed, eq):
    # Row is (dense coefficient vector, two RHS coefficients).
    v=list(eq[0]); a,b=eq[1:]
    for i in range(len(v)-1,-1,-1):
        if not v[i]:continue
        if i in basis:
            rr,aa,bb=basis[i]; c=v[i]
            v=[(x-c*y)%q for x,y in zip(v,rr)]
            a=(a-c*aa)%q; b=(b-c*bb)%q
        else:
            inv=pow(v[i],-1,q)
            r=tuple(x*inv%q for x in v)
            return dict(basis, **{})|{i:(r,a*inv%q,b*inv%q)}, allowed
    if b:
        t=-a*pow(b,-1,q)%q
        return basis,allowed&{t}
    return basis,allowed if not a else set()

def family(q,k,new):
    # All representatives use canonical residues 0..q-1, not signed lifts.
    AB=tuple(x%q for x in range(-5,6))
    C=tuple(sorted({x%q for x in range(k-9,10-k)} | {z for f,z in new if f=='C'}))
    D=tuple(sorted({x%q for x in range(-k,k+1)} | {z for f,z in new if f=='D'}))
    keys=[(f,x) for f,S in [('A',AB),('B',AB),('C',C),('D',D)] for x in S]
    pos={key:i for i,key in enumerate(keys)}
    rows=[]
    for a,b in product(AB,repeat=2):
        opts=[]
        for f,S,j in [('C',C,1),('D',D,-1)]:
            s=a+j*b; c=s%q
            if c not in S:continue
            v=[0]*len(keys)
            v[pos['A',a]]=1; v[pos['B',b]]=j%q; v[pos[f,c]]=q-1
            opts.append((tuple(v),(-(s-c)//q)%q,(-b)%q if f=='D' else 0))
        if not opts:raise ValueError('uncovered')
        rows.append(opts)
    return keys,rows

def solve(q,basis,allowed,rows):
    if not allowed:return set()
    while True:
        remaining=[]; changed=False
        for opts in rows:
            branches=[]
            covered=set()
            for o in opts:
                bb,tt=add(q,basis,allowed,o)
                if tt:
                    if bb is basis:covered|=tt
                    else:branches.append((bb,tt))
            if covered==allowed:continue
            # If a row is already implied for some t, keep an explicit no-new-row branch.
            if covered:branches.append((basis,covered))
            if not branches:return set()
            if len(branches)==1:
                basis,allowed=branches[0]; changed=True
            else:remaining.append((opts,branches))
        rows=[o for o,b in remaining]
        if not changed:break
        if not rows:return allowed
    if not remaining:return allowed
    remaining.sort(key=lambda x:len(x[1]))
    rest=[o for o,b in remaining[1:]]
    result=set()
    for bb,tt in remaining[0][1]:
        result|=solve(q,bb,tt-result,rest)
        if result==allowed:break
    return result

def run():
    start=time.monotonic_ns(); out=[]
    for q in (13,17,19):
        for k in range(1,5):
            if q<=max(11,19-2*k,2*k+1):continue
            base={'C':{x%q for x in range(k-9,10-k)},'D':{x%q for x in range(-k,k+1)}}
            new=[(f,z) for f in base for z in range(q) if z not in base[f]]
            for nr in (1,2):
                config=necessary=0;sats=[]
                for pair in combinations(new,nr):
                    _,rows=family(q,k,pair)
                    b,ts={},set(range(1,q))
                    config+=len(ts)
                    for opts in rows:
                        if len(opts)==1:
                            b,ts=add(q,b,ts,opts[0])
                            if not ts:break
                    if not ts:continue
                    necessary+=len(ts)
                    sat=solve(q,b,ts,[o for o in rows if len(o)>1])
                    sats.extend([[list(p) for p in pair]+[t] for t in sorted(sat)])
                row=dict(q=q,k=k,nr=nr,configs=config,necessary=necessary,covers=len(sats),sats=sats)
                print(json.dumps(row),flush=True);out.append(row)
    pathlib.Path(__file__).with_name('independent_symbolic.json').write_text(json.dumps(dict(rows=out,elapsed_ms=(time.monotonic_ns()-start)//1000000),indent=2)+'\n')
if __name__=='__main__':run()
