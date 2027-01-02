#!/usr/bin/env python3
"""Exact finite regression of the analytic private-witness lemma; no global claim."""
def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def families(q,t):
    s=(q-1)//2
    A={u%q for k in range(1,s-t+2) for u in (k,-k)}
    B={u%q for u in range(-t,t+1)}
    C={u%q for u in range(1-t,t)}|{s,-s%q}
    D={u%q for k in range(t//2+1,s-(t+1)//2+1) for u in (k,-k)}
    return A,B,C,D

def hits(q,m,sets,x,y):
    a,b,c,d=sets
    return (x%q not in a,y%q not in b,(x+y)%q in c,(x+m*y)%q in d)

n=0; dual=0; full=0
for q in range(5,102,2):
    m=(q+1)//2
    for t in range(1,(q-1)//2):
        a,b,c,d=sets=families(q,t)
        require(hits(q,m,sets,0,0)==(True,False,True,False),(q,t,'origin'))
        require(hits(q,m,sets,0,t)==(True,False,False,False),(q,t,'vertical'))
        require(hits(q,m,sets,1,-1)==(False,False,True,False),(q,t,'diagonal'))
        f=set(range(q)); ds=(f-c,{-y%q for y in b},f-a,d)
        require(hits(q,m,ds,0,0)==(True,False,True,False),(q,t,'dual-origin'))
        require(hits(q,m,ds,t,-t)==(False,False,True,False),(q,t,'dual-diagonal'))
        require(hits(q,m,ds,0,1)==(True,False,False,False),(q,t,'dual-vertical'))
        n+=1;dual+=1
        if q in (13,17,19,47,101):
            counts={sum(hits(q,m,sets,x,y)) for x in range(q) for y in range(q)}
            require(counts=={1,2,3,4},(q,t,counts));full+=1
print(f'PRIVATE_WITNESSES primal={n} dual={dual} odd-modulus parameters PASS; multiplicity spot sweeps={full} PASS')
for q in (289,323,361):
    t=5;m=(q+1)//2;sets=families(q,t)
    uncovered=sum(not any(hits(q,m,sets,x,y)) for x in range(q) for y in range(q))
    require(uncovered==0,(q,uncovered))
    print(f'NONPRODUCT_COMPOSITE q={q} t={t} full residue cover; uncovered={uncovered}')
