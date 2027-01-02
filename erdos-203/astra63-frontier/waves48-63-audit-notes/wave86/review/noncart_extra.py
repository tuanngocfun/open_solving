#!/usr/bin/env python3
"""Independent full GCD stripping and torus-image certificate for two W86 noncartesian flips."""
import argparse,json,math
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
P=22_000_000
LS={10568880,10901520}

def need(ok,*msg):
    if not ok: raise ValueError(msg)
def factors(n):
    out={}
    for d in range(2,math.isqrt(n)+1):
        if d*d>n:break
        while n%d==0:
            out[d]=out.get(d,0)+1;n//=d
    if n>1:out[n]=1
    return out
def divisors(n):
    ds=[1]
    for d,v in factors(n).items():
        ds=[a*d**i for a in ds for i in range(v+1)]
    return sorted(ds)
def order(p,L):
    e=math.gcd(p-1,L)
    need(pow(2,e,p)==pow(3,e,p)==1,p,L,e)
    for q in factors(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e
def strip(R,L):
    orig=R;bins=[];tail=F(0)
    for d in divisors(L):
        if R==1:break
        small=math.gcd(R,pow(2,d,R)-1,pow(3,d,R)-1)
        if small==1:continue
        binv=1
        while (g:=math.gcd(R,small))>1:
            R//=g;binv*=g
        step=math.lcm(d,2);first=1+((P-1)//step+1)*step;prod=1;c=0
        while prod*(first+c*step)<=binv:
            prod*=first+c*step;c+=1
        tail+=F(c,d);bins.append(dict(d=d,value=str(binv),nmax=c,step=step,first=first,product_min=prod,product_next=prod*(first+c*step)))
    need(R==1 and math.prod(int(b['value']) for b in bins)==orig,'residual bins',orig)
    return tail,bins

def block(z,es):
    ps=z['primes'];ds=z['orders']
    need(len(ps)==3 and len(set(ps))==3 and all(es[p]==e for p,e in zip(ps,ds)),'block')
    M=math.lcm(*ds)
    # Direct finite torus enumeration, no Smith normal form, no projective rank.
    xs=[tuple(pow(2,x,p) for p in ps) for x in range(M)]
    ys=[tuple(pow(3,y,p) for p in ps) for y in range(M)]
    image={tuple(a*b%p for a,b,p in zip(u,v,ps)) for u in xs for v in ys}
    n=len(image)
    pair=[]
    for i,j in combinations(range(3),2):
        size=len({(u[i],u[j]) for u in image})
        need(size==ds[i]*ds[j],'pair not full',z,i,j,size)
        pair.append(size)
    need(n==z['image_size_n'],'image size',z,n)
    # Pairwise intersections have mass 1/(e_i e_j); triple intersection is empty or 1/n.
    saving=sum((F(1,ds[i]*ds[j]) for i,j in combinations(range(3),2)),F(0))-F(1,n)
    need(saving==F(z['saving']),'saving',saving,z)
    return dict(primes=ps,orders=ds,torus=M,image_size=n,pair_sizes=pair,saving=str(saving))

def main():
    a=argparse.ArgumentParser()
    for n in ('direct','modular','t02','out'):a.add_argument('--'+n,type=Path,required=True)
    args=a.parse_args()
    raw={}
    for x in args.direct.read_text().splitlines():
        t,l,v,*w=x.split();l=int(l)
        if t=='G':
            need(l not in raw,'duplicate G',l);raw[l]={'G':int(v,16),'P':{}}
        elif t=='P':
            p=int(v);need(p not in raw[l]['P'],'duplicate p',l,p);raw[l]['P'][p]=int(w[0])
        elif t=='R':
            need('R' not in raw[l],'duplicate R',l);raw[l]['R']=int(v,16)
        else:raise ValueError(t)
    mod={int(l):int(g,16) for l,g in (x.split() for x in args.modular.read_text().splitlines())}
    need(set(raw)==set(mod)==LS,'ids')
    flips={r['L']:r for r in json.loads(args.t02.read_text())['checks']['enhanced_noncartesian_packing']['new_noncartesian_flips']}
    rows=[]
    for L in sorted(LS):
        r=raw[L];G=r['G'];R=r['R'];known=r['P']
        need(G==mod[L],'direct/mod mismatch',L)
        need(math.prod(p**v for p,v in known.items())*R==G,'product',L)
        es={}
        for p,v in known.items():
            need(5<=p<=P and factors(p)=={p:1},'nonprime known',p)
            need(v>0 and pow(2,L,p**v)==pow(3,L,p**v)==1 and not pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1,'valuation',p,v)
            need(math.gcd(p,R)==1,'incomplete stripping',p);es[p]=order(p,L)
        witness=flips[L];used=set();blockrows=[]
        for z in witness['witness_blocks']:
            need(not used.intersection(z['primes']),'blocks not disjoint',L)
            used.update(z['primes']);blockrows.append(block(z,es))
        mass=sum((F(1,d) for d in es.values()),F(0));saving=sum(F(z['saving']) for z in blockrows);net=mass-saving
        need((mass,saving,net)==tuple(F(witness[k]) for k in ['mass','saving','net']),'known bound',L)
        tail,bins=strip(R,L);total=net+tail
        rows.append(dict(L=L,gcd_bits=G.bit_length(),known_count=len(known),residual=str(R),known_mass=str(mass),saving=str(saving),known_bound=str(net),tail=str(tail),total=str(total),margin=str(1-total),excluded=total<1,blockrows=blockrows,residual_bins=bins))
    args.out.write_text(json.dumps(dict(status='PASS',rows=rows),separators=(',',':'))+'\n')
    for r in rows:print(r['L'],r['residual'],r['tail'],r['total'],r['excluded'])
if __name__=='__main__':main()
