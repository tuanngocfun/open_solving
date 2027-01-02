#!/usr/bin/env python3
"""Independent punctured-torus equality classification. No imports from W75."""
from itertools import combinations
from math import isqrt

def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def pts(q, d, c):
    if d==q:
        return {(c,y) for y in range(1,q)} if c else set()
    return {(x,(d*x+c)%q) for x in range(1,q) if (d*x+c)%q}

def prime(q):
    return q>=2 and all(q%d for d in range(2,isqrt(q)+1))

def all_candidates(q,S):
    U=set(range(q))-S
    torus={(x,y) for x in range(1,q) for y in range(1,q)}
    # Candidate lines distinct from chosen slope class. Saturation requires one point per unused slope-1 line.
    masks={(d,c):pts(q,d,c) for d in range(q+1) if d!=1 for c in range(q)}
    valid={k:v for k,v in masks.items() if U <= {(y-x)%q for x,y in v}}
    pencils={(d,0) for d in range(2,q)}
    extra={(0,a) for a in S-{0}}|{(q,(-a)%q) for a in S-{0}}|{((a*pow(b,-1,q))%q,a) for a in S-{0} for b in S-{0,a}}
    require(set(valid)==pencils|extra,(q,S,set(valid)^pencils^extra))
    require(len(extra)==len(S)*(len(S)-1),(q,S,len(extra)))
    # Pairwise disjointness on the as-yet uncovered region.
    req={(x,y) for x,y in torus if (y-x)%q in U}
    for line in extra:
        compatible=sum(not(valid[line]&valid[p]&req) for p in pencils)
        require(compatible<=len(S)-2,(q,S,line,compatible))
    return req, valid, pencils, extra

def main():
    # Full exact selection at t=2 (after normalization both slope and nonzero intercept equal 1).
    for q in [5,7,11,13,17,19,23,31,43]:
        req,V,P,E=all_candidates(q,{0,1})
        found=[]
        for C in combinations(V,q-2):
            if set().union(*(V[k] for k in C))>=req:
                found.append(set(C))
        require(found==[P],(q,len(found)))
        print(f'q={q}: normalized t1=2 equality families={len(found)}, all full pencil+translate')
    n=0
    # Independently test necessary supports & pairwise collision bound for all normalized sets S up to t=5.
    for q in [5,7,11,13,17]:
        for t in range(2,min(5,q-2)+1):
            for J in combinations(range(2,q),t-2):
                all_candidates(q,{0,1,*J})
                n+=1
    print(f'pairwise support theorem checked for {n} normalized S, t<=5, q<=17')
    # Fiber theorem, all divisibility conditions, not only 16 prescribed cases.
    n=0
    for L in range(2,121):
        for Q in range(2,L+1):
            if L%Q: continue
            for r in range(2,L+1):
                if L%r: continue
                step=L//r
                preserved=all(len({(x+k*step)%Q for k in range(r)})==1 for x in range(step))
                membership=all(len({(x+k*step)%Q!=0 for k in range(r)})==1 for x in range(step))
                require(preserved==membership==(step%Q==0),(L,Q,r))
                n+=1
    print(f'fiber residue and escape membership iff tested {n} triples (2<=L<=120)')
    print('PASS')
if __name__=='__main__': main()
