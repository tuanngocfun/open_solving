#!/usr/bin/env python3
""" independent arithmetic/finite-torus council peer, no external data. """
import argparse,json,math
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
DIRS=('0','inf','1','-1')
def need(b,msg):
    if not b:raise ValueError(msg)
def order(a,p):
    x=a%p;n=1
    while x!=1:x=x*a%p;n+=1
    return n
def joint(p):return math.lcm(order(2,p),order(3,p))
def geometry(q):
    A={x%q for x in range(-4,5) if x}; B={x%q for x in range(-5,6)}
    C={x%q for x in [0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8]}
    D={x%q for x in [-1,1,3,-3]}
    dirs=[set(range(q))-A,set(range(q))-B,C,D]
    incidence=defaultdict(int)
    lines={(j,t):{(x,y) for x in range(q) for y in range(q) if [x,y,(x+y)%q,(x-y)%q][j]==t} for j in range(4) for t in dirs[j]}
    for cells in lines.values():
        for c in cells:incidence[c]+=1
    need(len(incidence)==q*q,'cover')
    sole={r:sum(incidence[c]==1 for c in points) for r,points in lines.items()}
    need(all(sole.values()),'mandatory')
    return dict(zip(DIRS,map(len,dirs))),sum(sole.values())
def caps_test(tsv,report):
    rows=defaultdict(dict)
    n=0
    for ln in tsv.read_text().splitlines():
        q,k,*cs=map(int,ln.split())
        need(k not in rows[q] and len(cs)==4,(q,k));rows[q][k]=dict(zip(DIRS,cs));n+=1
    need(n==4000,'rows')
    out={}
    for q,ks in sorted(rows.items()):
        need(set(ks)==set(range(1,1001)),q)
        ref=report['by_q'][str(q)]
        lines,excl=geometry(q)
        need((lines,excl)==(ref['lines'],ref['exclusive']),'geometry')
        cs={m:[[k,ks[k][m]] for k in sorted(ks) if ks[k][m]] for m in DIRS}
        need(cs==ref['caps_nonzero'],(q,'all caps'))
        d={}
        for K in (500,1000):
            delta={m:sum((n*(F(1,k)-F(1,K+1)) for k,n in cs[m] if k<=K),F(0)) for m in DIRS}
            bounds={m:max(math.ceil((K+1)*(lines[m]-delta[m])),lines[m]*cs[m][0][0]) for m in DIRS}
            need(sum(bounds.values())==ref['cutoffs'][str(K)]['total'],(q,K))
            for m in DIRS:
                need(str(delta[m])==ref['cutoffs'][str(K)]['directions'][m]['delta'],(q,K,m))
                need(bounds[m]==ref['cutoffs'][str(K)]['directions'][m]['bound'],(q,K,m))
            d[str(K)]={'sum':sum(bounds.values()),'directions':bounds}
        mixed={}
        for U in (F(1,4),F(1,2),F(3,4),F(99,100)):
            bounds={m:max(0,math.ceil(1001*(lines[m]*(1-U)-F(ref['cutoffs']['1000']['directions'][m]['delta']))),math.ceil(lines[m]*(1-U)*cs[m][0][0])) for m in DIRS}
            need(bounds==ref['mixed_examples'][str(U)]['directions'],(q,U))
            mixed[str(U)]=sum(bounds.values())
        out[str(q)]={'K':d,'mixed':mixed}
    return out
def arbitrary_fibers():
    # Verify every target residue and every cell, across overlapping moduli
    # and prime powers; derive quotient support size from histograms.
    cases=0;fiber_rows=0;target_rows=0
    for p in (5,7,11,13,17,19,23,31):
        e=joint(p)
        for Q in (2,3,4,5,6,8,9,10,12,15,16,25):
            L=math.lcm(Q,e);g=math.gcd(Q,e);sz=e//g;fib=(L//Q)**2
            P2=[pow(2,x,p) for x in range(L)]; P3=[pow(3,y,p) for y in range(L)]
            cells=[[Counter() for y in range(Q)] for x in range(Q)]
            H=set()
            for x in range(L):
                for y in range(L):
                    v=P2[x]*P3[y]%p;H.add(v);cells[x%Q][y%Q][v]+=1
            need(len(H)==e,(p,Q,'H'))
            support=Counter()
            for row in cells:
                for h in row:
                    need(len(h)==sz and sum(h.values())==fib and set(h.values())=={fib//sz},(p,Q,'fiber'))
                    support.update(h.keys());fiber_rows+=1
            need(set(support)==H and set(support.values())=={Q*Q//g},(p,Q,'support'))
            target_rows+=Q*Q*e;cases+=1
    return {'cases':cases,'cells':fiber_rows,'target_cell_pairs':target_rows}
def mixed_examples():
    results=[]
    for q,B,p in [(3,(23,),7),(3,(5,17),7),(5,(23,),31),(3,(5,17),601)]:
        e=joint(p);L0=math.lcm(*(joint(b) for b in B));L=math.lcm(e,L0,q); k=e//q
        need(e%q==0 and math.gcd(L0,q)==1,'assumptions')
        coprime=math.gcd(k,L0)==1
        # Background target 1; p target 1. Test uniform U and p-hit-on-uncovered
        # for every projected cell in supporting line, not only (0,0).
        P2={b:[pow(2,x,b) for x in range(L)] for b in (*B,p)}
        P3={b:[pow(3,y,b) for y in range(L)] for b in (*B,p)}
        counts=defaultdict(lambda:[0,0,0,0])
        for x in range(L):
            for y in range(L):
                z=counts[x%q,y%q];z[0]+=1
                background=any(P2[b][x]*P3[b][y]%b==1 for b in B)
                hit=P2[p][x]*P3[p][y]%p==1
                z[1]+=background;z[2]+=hit;z[3]+=hit and not background
        Us={F(a,b) for b,a,c,d in counts.values()};need(len(Us)==1,'background uniform');U=Us.pop()
        conditional={F(a,t-b) for t,b,c,a in counts.values() if c and t>b}
        if coprime:need(conditional=={F(1,k)},'coprime not independent')
        for t,b,c,a in counts.values():
            need(F(c,t) in (F(0),F(1,k)), 'not projected')
            if c and t>b:need(F(a,t-b)<=min(F(1),F(1,k)/(1-U)),'noncoprime bound')
        results.append({'q':q,'background':list(B),'prime':p,'L0':L0,'e':e,'U':str(U),'coprime':coprime,'conditional_mass':sorted(map(str,conditional))})
    return results
def main():
    p=argparse.ArgumentParser();p.add_argument('--caps',type=Path,required=True);p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    r={'status':'PASS','cap_rows':4000,'direction_caps':16000,'results':caps_test(a.caps,json.loads(a.input.read_text())),'arbitrary_Q':arbitrary_fibers(),'mixed_examples':mixed_examples()}
    a.out.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
