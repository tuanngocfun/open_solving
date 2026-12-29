#!/usr/bin/env python3
"""Alternative joint-order certificate: filter directions BEFORE full order tests."""
import math,json,argparse
from fractions import Fraction as F
from pathlib import Path
from itertools import product
def need(x,msg):
    if not x: raise ValueError(msg)
dirs=('0','inf','1','-1')
pairs=((13,17),(17,19),(17,23),(19,23))
def pf(e):
    r=[];i=2
    while i*i<=e:
        if e%i==0:r.append(i)
        while e%i==0:e//=i
        i+=1
    if e>1:r.append(e)
    return r
def filters(h):
    a,b=2**h,3**h
    return (b-1,a-1,b-a,a*b-1)
def primitive(g,e):
    # First restrict common order by modular reductions on jointly filtered support.
    g=math.gcd(g,pow(2,e,g)-1)
    g=math.gcd(g,pow(3,e,g)-1)
    for p in pf(e):
        d=e//p
        while g>1:
            bad=math.gcd(g,pow(2,d,g)-1,pow(3,d,g)-1)
            if bad==1:break
            g//=bad
    return g
def linecounts(q):
    A={i%q for i in range(-4,5) if i};B={i%q for i in range(-5,6)}
    C={i%q for i in (-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8)}
    D={i%q for i in (-3,-1,1,3)}
    lines={d:{z:set() for z in range(q) if ok(z)} for d,ok in zip(dirs,(lambda z:z not in A,lambda z:z not in B,lambda z:z in C,lambda z:z in D))}
    cell={}
    for x,y in product(range(q),repeat=2):
        hit=set()
        for d,z in zip(dirs,(x,y,(x+y)%q,(x-y)%q)):
            if z in lines[d]:hit.add((d,z));lines[d][z].add((x,y))
        need(hit,('not cover',q,x,y));cell[x,y]=hit
    exclusive={(d,z):sum(cell[c]=={(d,z)} for c in pts) for d in dirs for z,pts in lines[d].items()}
    need(all(exclusive.values()),'nonexclusive')
    return {d:len(lines[d]) for d in dirs},sum(exclusive.values())
def main():
    a=argparse.ArgumentParser();a.add_argument('--input',type=Path,required=True);a.add_argument('--bounds',type=Path,required=True);a.add_argument('--out',type=Path,required=True);t=a.parse_args()
    expected={}
    for ln in t.input.read_text().splitlines():
        q1,q2,k,m1,m2,g=ln.split();expected[int(q1),int(q2),int(k),m1,m2]=int(g)
    results={};allrows={}
    for q1,q2 in pairs:
        # Product prefilter checks all 16 directional combinations simultaneously.
        for k in range(1,501):
            e=q1*q2*k
            x=filters(q2*k);y=filters(q1*k)
            g=math.gcd(math.prod(x),math.prod(y))
            if g==1:continue
            g=primitive(g,e)
            if g==1:continue
            for i,j in product(range(4),repeat=2):
                v=math.gcd(g,x[i],y[j])
                if v>1:allrows[q1,q2,k,dirs[i],dirs[j]]=v
        if q1<17:continue
        n1,s1=linecounts(q1);n2,s2=linecounts(q2);total=0
        for m1,m2 in product(dirs,repeat=2):
            n=0;delta=F(0);minimum=501
            for k in range(1,501):
                g=allrows.get((q1,q2,k,m1,m2),1)
                cap=0;p=1;step=math.lcm(q1*q2*k,2)
                while p*(1+step*(cap+1))<=g:cap+=1;p*=1+step*cap
                if cap:minimum=min(minimum,k)
                delta+=cap*(F(1,k)-F(1,501))
            L=n1[m1]*n2[m2]
            total+=max(math.ceil((L-delta)*501),L*minimum)
        results[f'{q1},{q2}']={'line_pairs':sum(n1.values())*sum(n2.values()),'exclusive_cells':s1*s2,'bound':total}
    need(allrows==expected,('nontrivial bins',allrows,expected))
    bounds=json.loads(t.bounds.read_text())['two_moduli']
    for key,v in results.items():
        b=bounds[key];need((v['line_pairs'],v['exclusive_cells'],v['bound'])==(b['required_projected_line_pairs'],b['exclusive_cell_pairs'],b['restricted_prime_count_lower_bound']),key)
    t.out.write_text(json.dumps({'status':'PASS','orders_checked':2000,'nontrivial_bins':len(allrows),'results':results},indent=2)+'\n')
if __name__=='__main__':main()
