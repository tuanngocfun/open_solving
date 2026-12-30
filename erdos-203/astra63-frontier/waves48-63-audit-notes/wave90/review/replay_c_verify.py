#!/usr/bin/env python3
"""Independently validate last 15 of W90 certificate rows against fresh GMP routes and stripping."""
import argparse,json,math,hashlib,itertools
from fractions import Fraction
from collections import defaultdict
from pathlib import Path

def require(condition,message):
    if not condition: raise ValueError(message)
def factors(n):
    out=[]
    for p in range(2,math.isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        if p*p>n:break
    if n>1:out.append(n)
    return out
def divisors(n):
    return sorted(set(d for i in range(1,math.isqrt(n)+1) if n%i==0 for d in (i,n//i)))
def order(p,L):
    e=math.gcd(L,p-1)
    require(pow(2,e,p)==pow(3,e,p)==1,'order initial')
    for q in factors(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e
def primitive(p,e,g):
    if g==1:return (0,0)
    u,v=(pow(a,e//g,p) for a in (2,3))
    gen=next(t for t in (u,v) if pow(t,g,p)==1 and all(pow(t,g//f,p)!=1 for f in factors(g)))
    out=tuple(next(j for j in range(g) if pow(gen,j,p)==a) for a in (u,v))
    require(math.gcd(*out,g)==1,'primitive event')
    return out
def bins_rebuild(R,L):
    rem=R;out=[]
    for d in divisors(L):
        if rem==1: break
        z=math.gcd(rem,pow(2,d,rem)-1,pow(3,d,rem)-1)
        if z==1:continue
        h=z;rem//=z
        while (val:=math.gcd(z,rem))>1: h*=val;rem//=val
        step=math.lcm(d,2);first=1+((22000000-1)//step+1)*step
        c=0;prod=1
        while prod*(first+step*c)<=h:
            prod*=first+step*c;c+=1
        require(c>0 and prod<=h<prod*(first+c*step),'cap maximality')
        out.append(dict(d=d,c=c,bin_hex=hex(h),first=first,step=step))
    require(rem==1 and math.prod(int(b['bin_hex'],16) for b in out)==R,'residue partition')
    return out
parser=argparse.ArgumentParser()
for name in ('cert','gmp','out'): parser.add_argument('--'+name,type=Path,required=True)
args=parser.parse_args()
rows=sorted(json.load(args.cert.open())['rows'],key=lambda r:r['L'])[30:]
G={};R={};P=defaultdict(dict)
for line in args.gmp.open():
    kind,l,*data=line.split();L=int(l)
    if kind=='G':
        require(L not in G and data[0]==data[1],'direct/modular uniqueness and equality')
        G[L]=int(data[0],16)
    elif kind=='R':
        require(L not in R,'duplicate R');R[L]=int(data[0],16)
    else:
        p,v=map(int,data);require(p not in P[L],'duplicate P');P[L][p]=v
expected={r['L'] for r in rows}
require(set(R)<=set(G)<=expected and set(P)<=expected,'unexpected identity in direct replay')
result=[]
for r in rows:
    L=r['L'];
    if L not in R: continue
    require(G[L]==int(r['gcd_hex'],16)==int(r['direct_gcd_hex'],16)==int(r['modular_gcd_hex'],16),'G mismatch')
    require(G[L].bit_length()==r['gcd_bits'],'GCD bits')
    require(hashlib.sha256(format(G[L],'x').encode()).hexdigest()==r['gcd_sha256'],'GCD digest')
    require(R[L]==int(r['residual_hex'],16),'R mismatch')
    require(math.prod(p**v for p,v in P[L].items())*R[L]==G[L],'factor conservation')
    pe=[(p,order(p,L),v) for p,v in sorted(P[L].items())]
    require(pe==[tuple(t) for t in r['known']],'known mismatch')
    for p,e,v in pe:
        require(pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'valuation')
    B=bins_rebuild(R[L],L); require(B==r['bins'],'actual residual bins mismatch')
    Q=r['moduli'];D=r['dirs'];K=r['ks'];S=[set(x) for x in r['selected']]
    require(all(math.gcd(a,b)==1 for a,b in itertools.combinations(Q,2)),'noncoprime Q')
    require(all(L%q==0 and len(factors(q))==1 and 0<k<q and math.gcd(*n,q)==1 and len(s)==k for q,k,n,s in zip(Q,K,D,S)),'stripe law')
    byp={p:e for p,e,v in pe}
    for q,n,s in zip(Q,D,S):
        for p in s:
            e=byp[p];require(e%q==0,'selected order')
            m=primitive(p,e,q);require((n[0]*m[1]-n[1]*m[0])%q==0,'selected direction')
    known=Fraction();tail=Fraction();local_laws=0
    for p,e,v in pe:
        if any(p in s for s in S):continue
        mul=Fraction(1)
        for q,k,n in zip(Q,K,D):
            g=math.gcd(e,q);m=primitive(p,e,g);h=math.gcd(g,n[0]*m[1]-n[1]*m[0]);fac=min(Fraction(h),Fraction(q,q-k));mul*=fac
            # verify local relation directly by full torus occupancy; maximize retained event
            for a in range(g):
                counts=[0]*q
                for x,y in itertools.product(range(q),repeat=2):
                    if (m[0]*x+m[1]*y-a)%g==0:counts[(n[0]*x+n[1]*y)%q]+=1
                worst=sum(sorted(counts,reverse=True)[:q-k])
                require(sum(counts)==q*q//g and Fraction(worst*g,q*(q-k))<=fac,'torus law')
                local_laws+=1
        known+=mul/e
    for b in B:
        mul=math.prod(min(Fraction(math.gcd(q,b['d'])),Fraction(q,q-k)) for q,k in zip(Q,K))
        tail+=Fraction(b['c'],b['d'])*mul
    require(known==Fraction(r['known_bound']) and tail==Fraction(r['tail']) and known+tail==Fraction(r['bound'])<1 and 1-known-tail==Fraction(r['margin']),'exact bounds')
    result.append(dict(L=L,status='PASS',gcd_hex=hex(G[L]),gcd_sha256=hashlib.sha256(format(G[L],'x').encode()).hexdigest(),known_count=len(pe),known=pe,residual_hex=hex(R[L]),bins=B,moduli=Q,dirs=D,ks=K,selected=r['selected'],known_bound=str(known),tail=str(tail),bound=str(known+tail),local_torus_checks=local_laws))
    print(L,len(pe),len(B),known+tail,local_laws,flush=True)
args.out.write_text(json.dumps(dict(status='PASS' if len(result)==len(rows) else 'PARTIAL',direct_modular_equal=True,census_sieve_limit=22000000,count=len(result),rows=result),indent=2)+'\n')
