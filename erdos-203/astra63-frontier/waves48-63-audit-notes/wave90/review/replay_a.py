#!/usr/bin/env python3
from pathlib import Path
from fractions import Fraction as F
from math import gcd,isqrt,lcm,prod
import json,hashlib
from collections import Counter
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source', type=Path, required=True)
parser.add_argument('--out-dir', type=Path, required=True)
args=parser.parse_args()
base=args.source
review=args.out_dir
review.mkdir(parents=True,exist_ok=True)
rows=json.loads((base/'w90_new45_certificates.json').read_text())['rows'][:15]
def require(x,desc):
    if not x: raise ValueError(desc)
def ff(n):
    require(n>0,'bad factor input')
    out=Counter();d=2
    while d*d<=n:
        while n%d==0:out[d]+=1;n//=d
        d=3 if d==2 else d+2
    if n>1:out[n]+=1
    return out
def exact_order(p,L):
    e=gcd(L,p-1)
    require(pow(2,e,p)==pow(3,e,p)==1,'base order')
    for q in ff(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e
def normal(p,e,g):
    if g==1:return (0,0)
    u=pow(2,e//g,p);v=pow(3,e//g,p)
    # independent primitive projection search: products of u,v necessarily generate cyclic g-group
    image={pow(u,i,p)*pow(v,j,p)%p for i in range(g) for j in range(g)}
    require(len(image)==g,'projective image order')
    gen=next(z for z in sorted(image) if all(pow(z,g//q,p)!=1 for q in ff(g)))
    logs={pow(gen,i,p):i for i in range(g)}
    return logs[u],logs[v]
def gcdfile(path):
    d={}
    for line in path.read_text().splitlines():
        L,*v=line.split();L=int(L);require(L not in d,'duplicate gcd L')
        d[L]=[int(x,16) for x in v]
    return d
d1=gcdfile(base/'w90_new45_direct.tsv');d2=gcdfile(base/'w90_new45_modular.tsv')
out=[]
for row in rows:
    L=row['L'];G=int(row['gcd_hex'],16);R=int(row['residual_hex'],16)
    require([G]==d1[L]==d2[L],'source route comparison')
    require(int(row['direct_gcd_hex'],16)==int(row['modular_gcd_hex'],16)==G,'inline route compare')
    require(hashlib.sha256(format(G,'x').encode()).hexdigest()==row['gcd_sha256'],'digest mismatch')
    pe={p:(exact_order(p,L),v) for p,e,v in row['known']}
    require(len(pe)==row['known_count'] and len(pe)==len(row['known']),'unique known list')
    for p,e,v in row['known']:
        require(p>=5 and p<=22000000 and ff(p)=={p:1},'prime')
        require(pe[p][0]==e,'known joint order')
        require(v>=1 and pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'valuation')
    require(G==prod(p**v for p,(e,v) in pe.items())*R,'reconstruct G')
    # Factor each small residual bin independently, rather than factor the full product naively.
    bins=row['bins']; bins_by_order={}; residual={}
    for b in bins:
        d=b['d'];z=int(b['bin_hex'],16);facts=ff(z)
        require(d not in bins_by_order,'repeat bin divisor')
        require(set(facts).isdisjoint(residual),'residual bin overlaps')
        for p,v in facts.items():
            require(p>22000000 and ff(p)=={p:1},'residual factor prime over cutoff')
            require(exact_order(p,L)==d,'residual factor has wrong exact order')
            require(pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'residual valuation')
            residual[p]=(d,v)
        step=lcm(d,2);first=((22000000-1)//step+1)*step+1
        require(first==b['first'] and step==b['step'],'AP params')
        c=b['c'];require(prod(first+j*step for j in range(c))<=z<prod(first+j*step for j in range(c+1)),'cap not maximal')
        require(c>=len(facts),'cap below prime count')
        bins_by_order[d]=c
    require(prod(p**v for p,(e,v) in residual.items())==R and set(residual).isdisjoint(pe),'residual reconstruction')
    qs=row['moduli']; ns=row['dirs'];ks=row['ks'];sel=row['selected']
    require(all(L%q==0 and gcd(*n,q)==1 and len(set(s))==len(s)==k and 0<k<q for q,n,k,s in zip(qs,ns,ks,sel)),'stripe requirements')
    require(all(gcd(q,r)==1 for i,q in enumerate(qs) for r in qs[:i]),'CRT coprime')
    def det(n,m):return n[0]*m[1]-n[1]*m[0]
    for q,n,k,s in zip(qs,ns,ks,sel):
        for p in s:
            e=pe[p][0]
            require(e%q==0 and det(n,normal(p,e,q))%q==0,'selected normal')
    selected=set().union(*map(set,sel))
    calc=F(0)
    for p,(e,v) in pe.items():
        if p in selected:continue
        calc+=F(1,e)*prod(min(F(q,q-k),gcd(gcd(e,q),det(n,normal(p,e,gcd(e,q))))) for q,n,k in zip(qs,ns,ks))
    tail=sum((F(c,d)*prod(min(F(q,q-k),gcd(q,d)) for q,k in zip(qs,ks)) for d,c in bins_by_order.items()),F(0))
    require(calc==F(row['known_bound']) and tail==F(row['tail']) and calc+tail==F(row['bound'])<1,'bound mismatch')
    out.append(dict(L=L,known_count=len(pe),known_bound=str(calc),tail=str(tail),total=str(calc+tail),residual_factors=[[p,d,v] for p,(d,v) in sorted(residual.items())],source_gcd_matches=True))
    print(L, 'PASS pending full GCD', str(calc+tail),flush=True)
(review/'replay_a_arithmetic.json').write_text(json.dumps({'rows':out},indent=2)+'\n')
