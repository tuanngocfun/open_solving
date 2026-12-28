"""Explicit W67 ordinary remainder elimination of the 42 reported M2 points.
This tests this candidate set, not completeness of the all-characteristic census.
"""
import argparse, hashlib, re, runpy, ast
from pathlib import Path
from collections import Counter
import sympy as sp

def need(ok,msg):
    if not ok: raise ValueError(msg)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('log',type=Path);p.add_argument('checker',type=Path)
    args=p.parse_args()
    need(hashlib.sha256(args.checker.read_bytes()).hexdigest()=='1c8b65f90a4d9e4d245b70511b5634ba49aa803dd0ee01db0a8b6217536be9c7','pin')
    f=runpy.run_path(str(args.checker)); calc=f['calc'];extend=f['extend'];solve=f['solve'];get=f['get_M']
    candidates=set()
    for line in args.log.read_text().splitlines():
        mo=re.search(r'\[NEW>187\] M_2 (\([^)]*\)).* q=(\d+) roots=\[[^]]*\] K0_zero=(\[[^]]*\])',line)
        if mo:
            tup=ast.literal_eval(mo[1]);q=int(mo[2]);candidates.update((tup,q,m) for m in ast.literal_eval(mo[3]))
    need(len(candidates)==42 and len({q for t,q,m in candidates})==35,'candidate count')
    counts=Counter()
    x=sp.Symbol('x')
    for t,q,m in sorted(candidates):
        need(11<q<2**64 and sp.isprime(q) and max(t)<q,('prime/proper',t,q,m))
        need(not any(calc(t,m,q,0,[[1] for _ in t])),('K0',t,q,m))
        M1,_=get(t,m,q,1); need(solve([[r[2],r[3]] for r in M1],[0]*len(M1),q)==([0,0],[]),('center',t,q,m))
        E=[[1,0] for _ in t]
        mats={w:get(t,m,q,w) for w in range(2,max(t)+1)}
        bases={w:solve(M,[0]*len(M),q)[1] for w,(M,act) in mats.items()}
        need(len(bases[2])==2 and all(not v for w,v in bases.items() if w>=3),('nullities',t,q,m,{w:len(v) for w,v in bases.items()}))
        def state2(z,y):
            v=[0]*4
            for i,r,s in zip(mats[2][1],*bases[2]):v[i]=(z*r+y*s)%q
            return extend(E,2,v,t)
        def next_weight(state,w):
            M,act=mats[w];r=calc(t,m,q,w,state);part,basis=solve(M,[-z%q for z in r],q)
            if part is None:return None
            need(not basis,'nonunique');v=[0]*4
            for i,z in zip(act,part):v[i]=z
            z=extend(state,w,v,t);need(not any(calc(t,m,q,w,z)),'remainder nonzero');return z
        # Weight 3 homogeneous residual vanishes identically as there is no weight 1.
        def r4(z,y):
            state=next_weight(state2(z,y),3);need(state is not None,'w3 unexpectedly fails');return calc(t,m,q,4,state)
        L=mats[4][0];left=solve(list(zip(*L)),[0]*len(L[0]),q)[1]
        rr=[r4(1,0),r4(0,1),r4(1,1)]
        constraints=[]
        for l in left:
            A,C,T=[sum(u*v for u,v in zip(l,r))%q for r in rr];B=(T-A-C)%q
            if A or B or C:constraints.append((A,B,C))
        need(constraints,'no w4 projective restriction')
        A,B,C=constraints[0]
        # Normalize each nonzero (z,y) by y=1, or (1,0). Homogeneity makes this legitimate.
        fac=sp.factor_list(sp.Poly(A*x*x+B*x+C,x,modulus=q))[1]
        projective=[((-int(fa.eval(0))*pow(int(fa.LC())%q,-1,q))%q,1) for fa,k in fac if fa.degree()==1]
        if not A:projective.append((1,0))
        projective=[(z,y) for z,y in projective if all((a*z*z+b*z*y+c*y*y)%q==0 for a,b,c in constraints)]
        if not projective:counts[4]+=1
        fail=[]
        for z,y in projective:
            st=state2(z,y)
            for w in range(3,7):
                st=next_weight(st,w)
                if st is None:fail.append(w);break
            else:raise ValueError(('surviving projective point',t,q,m,z,y))
        if projective:
            need(all(w==6 for w in fail),('unexpected failure weight',t,q,m,fail));counts[6]+=1;counts['roots']+=len(projective)
        print(t,q,m,'constraints',constraints,'projective',projective,'fail',fail,'ELIMINATED')
    print('VERIFIED',dict(counts))
if __name__=='__main__':main()
