"""Independent exhaustive ordinary polynomial coefficient audit for the 10
proper K0=0 points in W73's *pinned finite ledger*, both v3 branches.

P_C(X+Y) P_D(X+mY) vanishes on A x B iff remainder modulo P_A(X),
P_B(Y) is zero when all root sets are distinct. Weight w corresponds to
terms of total XY-degree c+d-w, so later coefficients cannot alter prior
equations and each active coefficient at weight w enters linearly. All
solutions of that affine system are enumerated; a polynomial whose full
coefficient vector has been specified must already split into exactly
degree many distinct F_q roots. A state-count limit raises, never passes.
"""
import json,sys
from pathlib import Path
from itertools import product
from check_v2zero_ordinary import load,need

def roots_count(e,q):
    n=0
    for x in range(q):
        v=0
        for c in e:v=(v*x+c)%q
        n+=v==0
    return n

def main(base):
    mod=load(base/'wave67/review/derived-h3/check_large_q_remainders.py')
    calc,solve,get_M,extend=[mod[f] for f in ('calc','solve','get_M','extend')]
    led=base/'wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl'
    cases=[]
    for row in map(json.loads,led.read_text().splitlines()):
        t=tuple(row['tup'])
        for sq,roots in row['roots'].items():
            q=int(sq)
            if q<=max(t):continue
            for m in roots:
                if not any(calc(t,m,q,0,[[1] for _ in t])):
                    cases.append((t,q,m))
    need(len(cases)==len(set(cases))==10,'proper K0=0 point universe mismatch')
    survivors=0
    for t,q,m in cases:
        M1,_=get_M(t,m,q,1)
        sol,basis=solve([[r[2],r[3]] for r in M1],[0]*len(M1),q)
        need(sol==[0,0] and not basis,'centering determinant failure')
        mats={w:get_M(t,m,q,w) for w in range(3,max(t)+1)}
        E0=[[1,0,0] for _ in t]
        M3,a3=mats[3]; p,b=solve(M3,[0]*len(M3),q)
        need(p is not None and len(b)==1,'unexpected M3 kernel')
        for branch,scalars in (('v3=0',(0,)),('v3!=0',range(1,q))):
            states=[]
            for s in scalars:
                v=[0]*4
                for i,x in zip(a3,b[0]):v[i]=s*x%q
                state=extend(E0,3,v,t)
                need(not any(calc(t,m,q,3,state)),'M3 state mismatch')
                states.append(state)
            print(t,q,m,branch,'w3',len(states),flush=True)
            for w in range(4,max(t)+1):
                M,a=mats[w]
                nxt=[]
                for E in states:
                    residual=calc(t,m,q,w,E)
                    if not M:
                        p=[0]*len(a); bb=[[int(i==j) for i in range(len(a))] for j in range(len(a))]
                    else:p,bb=solve(M,[-r%q for r in residual],q)
                    if p is None:continue
                    need(q**len(bb)<=q*q,'too many free choices, do not claim complete')
                    for scales in product(range(q),repeat=len(bb)):
                        vv=[0]*4
                        for j,i in enumerate(a):
                            vv[i]=(p[j]+sum(s*v[j] for s,v in zip(scales,bb)))%q
                        Enew=extend(E,w,vv,t)
                        need(not any(calc(t,m,q,w,Enew)),'remainder mismatch')
                        # Every fully specified polynomial must have exactly its
                        # degree roots. This condition cannot change at later weights.
                        if any(len(e)==n+1 and roots_count(e,q)!=n for e,n in zip(Enew,t)):
                            continue
                        nxt.append(Enew)
                    need(len(nxt)<=100000,'state cap reached, do not claim complete')
                states=nxt
                print('  weight',w,'states',len(states),flush=True)
                if not states:break
            need(not states,'surviving polynomial cover branch')
            survivors+=1
    need(survivors==20,'branch count')
    print('PASS all 20 branches over 10 proper K0=0 points, both v3 classes with v2=0')
if __name__=='__main__':main(Path(sys.argv[1]))
