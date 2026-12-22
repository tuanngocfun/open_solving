#!/usr/bin/env python3
"""Recompute W2 cap with independent formula and check exact 5 masks."""
from pathlib import Path
import importlib.util, sys, math,json
from fractions import Fraction as F
P=Path
root=P(__file__).resolve().parents[3]
file=root/"w21audit/w18/Erdos203_Wave18_Council_Results/01_division1_repairs/path_i_repaired.py"
spec=importlib.util.spec_from_file_location("pathi_prod",file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
fb,sst,*_=m.load_env(root.parent/"wave12-audit")
A,used,fl,freed=m.build_path_f_lock_system(fb)
def factor(n):
    f={}
    d=2
    while d*d<=n:
        while n%d==0:
            f[d]=f.get(d,0)+1;n//=d
        d+=1
    if n>1:f[n]=1
    return f
def order(p):
    if not p>1 or factor(p)!={p:1}:raise ValueError("not prime")
    e=p-1
    for q in factor(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e
def need(t,msg):
    if not t:raise ValueError(msg)
out=[]
for p,e in m.W2_SPECS:
    need(order(p)==e and (p-1)//e==2 and math.gcd(e,144)==1 and p not in used,"order/set")
    cap=F(1)
    local=[]
    for q,j in factor(e).items():
        lines=A.get(q,[])
        k=len(lines)
        v=fb.norm(p,e,q)
        need(all(v != fb.norm(a,fb.rows[a],q) for a in lines),"parallel")
        if k:
            # line misses at least one surviving point if transverse to deleted line.
            kden=q-k+1 if k>1 else q
            u=F(1,kden*q**(j-1))
        else:
            # no selected anchor; default generic deletion density cap q²/(q²−1)
            u=F(q*q,q*q-1)/q**j
        cap*=u
        local.append([q,j,k,str(u)])
    need(cap.numerator==1,"nonreciprocal cap")
    out.append([p,e,cap.denominator,local])
need([x[2] for x in out]==[35,1210,4352,6348,6816],"bad condition denominator")
need(all(math.gcd(x[1],y[1])==1 for i,x in enumerate(out) for y in out[i+1:]),"not independent W2 support")
print(json.dumps({"anchors":len(A),"kept":sum(map(len,A.values())),"freed":len(freed),"caps":out},indent=2))
