#!/usr/bin/env python3
"""Independently verify T01 finite-period certificates from direct GMP GCD inventory."""
import argparse, json, math
from pathlib import Path
from fractions import Fraction

def req(b,why):
    if not b: raise ValueError(why)
def fact(n):
    o={}
    d=2
    while d*d<=n:
        while n%d==0:
            o[d]=o.get(d,0)+1
            n//=d
        d=3 if d==2 else d+2
    if n>1:o[n]=o.get(n,0)+1
    return o

def joint_order(p,L):
    e=math.gcd(L,p-1)
    req(pow(2,e,p)==pow(3,e,p)==1,('not order modulus',p,L))
    for q in fact(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e

def block(ps,es):
    rank=[]
    for q in sorted(fact(math.lcm(*es))):
        v=[]
        for p,e in zip(ps,es):
            if e%q: continue
            a,b=pow(2,e//q,p),pow(3,e//q,p)
            g=a if a!=1 else b
            z=next(i for i in range(q) if pow(g,i,p)==a)
            w=next(i for i in range(q) if pow(g,i,p)==b)
            v.append((z,w))
        req(1<=len(v)<=2 and all(x or y for x,y in v),('rank size',ps,q,v))
        if len(v)==2:req((v[0][0]*v[1][1]-v[0][1]*v[1][0])%q!=0,('rank determinant',ps,q,v))
        rank.append([q,v])
    return rank

def fs(f):return str(f.numerator)+'/'+str(f.denominator)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',required=True);ap.add_argument('--inventory',required=True);ap.add_argument('--out',required=True)
    a=ap.parse_args()
    b=Path(a.repo)/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave85/review/live/w85_t02_live.json'
    flips={r['L']:r for r in json.loads(b.read_text())['checks']['part_b_disjoint_blocks']['flipped_targets']}
    raw={}
    for x in Path(a.inventory).read_text().splitlines():
        t,l,k,*z=x.split('\t'); l=int(l)
        if t=='G':
            req(l not in raw,('duplicate gcd',l));raw[l]={'G':int(k,16),'P':{}}
        elif t=='P':
            p=int(k);req(p not in raw[l]['P'],('duplicate p',p));raw[l]['P'][p]=int(z[0])
        elif t=='R':raw[l]['R']=int(k,16)
        else:raise ValueError(t)
    ids=[10071600,10940160,10741500,10884720,10064340,10441200,10082160,10684080,10553400,10187100,10177200,10414800]
    req(set(raw)==set(ids),'bad inventory IDs')
    out=[]
    for L in ids:
        r=raw[L];G=r['G'];known=r['P'];R=r['R']
        req(math.prod(p**v for p,v in known.items())*R==G,('product',L))
        residual=fact(R)
        req(math.prod(p**v for p,v in residual.items())==R and all(p>22000000 for p in residual),('residual product',L))
        es={p:joint_order(p,L) for p in known}
        for p,v in known.items():
            req(fact(p)=={p:1},('known nonprime',p))
            req(pow(2,L,p**v)==pow(3,L,p**v)==1,('valuation',p,v))
            req(not (pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),('understripped',p,v))
        req(all(math.gcd(p,R)==1 for p in known),('not coprime',L))
        used=set();saving=Fraction();ranks=[]
        for z in flips[L]['witness_blocks']:
            ps=z['primes'];e=z['orders']
            req(len(ps)==len(set(ps)) and not set(ps)&used and all(es[p]==d for p,d in zip(ps,e)),('bad block',L,ps))
            ranks.append(block(ps,e));used.update(ps)
            s=sum(Fraction(1,d) for d in e)-1+math.prod(Fraction(d-1,d) for d in e)
            req(s==Fraction(z['saving']),('saving',L,ps));saving+=s
        mass=sum(Fraction(1,e) for e in es.values());net=mass-saving
        req(net==Fraction(flips[L]['block_net']),('net',L))
        er={p:joint_order(p,L) for p in residual}
        bins={}
        for p,v in residual.items():
            e=er[p]; bins[e]=bins.get(e,1)*p**v
        cap=Fraction()
        binrows=[]
        for d,val in bins.items():
            step=math.lcm(2,d);first=1+(22000000-1+step)//step*step
            prod=1;count=0
            while prod*(first+count*step)<=val:
                prod*=first+count*step;count+=1
            req(sum(1 for p in residual if er[p]==d)<=count,('cap',L,d))
            cap+=Fraction(count,d);binrows.append([d,val,count])
        exact_tail=sum((Fraction(1,e) for e in er.values()),Fraction())
        req(exact_tail<=cap and net+cap<1,('strict',L))
        out.append({'L':L,'gcd_bits':G.bit_length(),'known_count':len(known),'residual':R,'residual_prime_orders':[[p,v,er[p]] for p,v in residual.items()],'rank_checks':ranks,'known_bound':fs(net),'cap':fs(cap),'exact_tail':fs(exact_tail),'total':fs(net+cap),'margin':fs(1-net-cap),'bins':binrows})
    Path(a.out).write_text(json.dumps({'status':'PASS','count':len(out),'rows':out},separators=(',',':'))+'\n')
    for r in out: print(r['L'],r['residual_prime_orders'],r['total'])
if __name__=='__main__':main()
