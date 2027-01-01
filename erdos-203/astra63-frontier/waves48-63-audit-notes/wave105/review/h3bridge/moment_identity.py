#!/usr/bin/env python3
"""Check exact coefficient/cover identity without normalized proxy assumptions."""
from itertools import combinations
from math import comb
import json
from independent_bridge import h

def e_signed(S,q):
    v=[1]
    for x in S:
        v.append(0)
        for j in range(len(v)-1,0,-1):v[j]=(v[j]-x*v[j-1])%q
    return v
def pairs(a,b):
    return [(i,j) for i in a for j in b]
def cpow(c,d,x,y,m,p):
    if min(c,d,x,y)<0 or x+y!=c+d:return 0
    return sum(comb(c,y-j)*comb(d,j)*pow(m,j,p) for j in range(d+1) if 0<=y-j<=c)%p
def coefficient_system(A,B,C,D,m,q,wmax):
    a,b,c,d=map(len,(A,B,C,D))
    if c+d!=a+b-2:raise ValueError('wrong degree balance')
    Aseq,Bseq=h(A,q,wmax),h(B,q,wmax)
    Cseq,Dseq=e_signed(C,q),e_signed(D,q)
    checks=[]
    for w in range(wmax+1):
        vals=[]
        for t in range(w+1):
            i=a-1-w+t;j=b-1-t
            acc=0
            for dc,cv in enumerate(Cseq):
                if dc>w:break
                for dd,dv in enumerate(Dseq):
                    if dc+dd>w:break
                    for da in range(w-dc-dd+1):
                        db=w-dc-dd-da
                        acc+=Aseq[da]*Bseq[db]*cv*dv*cpow(c-dc,d-dd,i+da,j+db,m,q)
            vals.append(acc%q)
        checks.append(vals)
    return checks
def find_examples():
    out={}
    for q in (5,7):
        allS=[set(s) for k in range(1,q) for s in combinations(range(q),k)]
        S=[a for a in allS if len(a)>=2 and sum(a)%q==0]
        for A in S:
            for B in S:
                xy=pairs(A,B)
                for C in allS:
                    D={(x+2*y)%q for x,y in xy if (x+y)%q not in C}
                    if not D or sum(C)%q or sum(D)%q or len(C)+len(D)!=len(A)+len(B)-2:continue
                    if len(C)+len(D)>q:continue
                    v2=[h(A,q,2)[2],h(B,q,2)[2],e_signed(C,q)[2] if len(C)>1 else 0,e_signed(D,q)[2] if len(D)>1 else 0]
                    key='zero_first_coord_not_zero_vector' if v2[0]==0 and any(v2) else 'zero_vector' if not any(v2) else None
                    if key and key not in out:
                        out[key]={'q':q,'sets':[sorted(s) for s in (A,B,C,D)], 'v2':v2,'weights':coefficient_system(A,B,C,D,2,q,8)}
    return out
if __name__=='__main__':
    A=[1,2,11,12]; B=[x for x in range(13) if x not in [6,7]]
    C=[0,1,2,6,7,11,12];D=[4,5,6,7,8,9]
    c=coefficient_system(A,B,C,D,2,13,20)
    print(json.dumps({'control_residuals':c,'total_zero':sum(v==0 for row in c for v in row),'examples':find_examples()},indent=2))
